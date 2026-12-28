"""Build the Canon 450D master dark from the capped, verified 28 December series.

System dependencies: dcraw, exiftool, Python with NumPy and Astropy.
The primary image includes the black pedestal. Use the same dcraw output
geometry and sample representation for lights. Do not subtract bias twice.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

from astropy.io import fits
import numpy as np


BASE = Path(__file__).resolve().parent
RUN = BASE.parent / "IMAGES_CANON" / "captures" / "selfcal-20261228"
SHAPE = (2856, 4290)
PLANES = ("R", "G1", "G2", "B")
TAGS = ("Model", "SerialNumber", "ISO", "ExposureTime", "FNumber",
        "FocalLength", "LongExposureNoiseReduction", "HighISONoiseReduction",
        "CameraTemperature", "DateTimeOriginal")
MATCH = ("Model", "SerialNumber", "ISO", "ExposureTime",
         "LongExposureNoiseReduction", "HighISONoiseReduction")


def exif(paths):
    data = subprocess.check_output(
        ["exiftool", "-json", "-n", *["-" + tag for tag in TAGS], *paths]
    )
    return {Path(row["SourceFile"]): row for row in json.loads(data)}


def read_raw(path):
    # Keep every sample in detector coordinates, including portrait lights.
    data = subprocess.check_output(["dcraw", "-D", "-4", "-t", "0", "-c", path])
    magic, dims, maxval, buf = data.split(b"\n", 3)
    if (magic, dims.split(), maxval) != (b"P5", [b"4290", b"2856"], b"65535"):
        raise ValueError(f"Unexpected dcraw format for {path}")
    return np.frombuffer(buf, dtype=">u2").reshape(SHAPE)


def verified_frames(run, expected):
    folder = run / "darks"
    records = [json.loads(line) for line in (folder / "transfer.jsonl").read_text().splitlines()]
    names = [row["name"] for row in records]
    files = [folder / name for name in names]
    if (len(files) != expected or len(set(files)) != expected or
            set(files) != set(folder.glob("*.CR2")) or list(folder.glob("*.part"))):
        raise ValueError("Incomplete series or inconsistent transfer log")
    lights = sorted(run.glob("*.CR2"))
    if not lights:
        raise ValueError("No matching lights")
    metadata = exif(lights + files)
    reference = metadata[lights[0]]
    if (reference["Model"], reference["ISO"], reference["ExposureTime"]) != (
            "Canon EOS 450D", 1600, 0.008):
        raise ValueError("Expected 450D lights at ISO 1600 and 1/125 s")
    if (reference["LongExposureNoiseReduction"], reference["HighISONoiseReduction"]) != (1, 1):
        raise ValueError("Check the noise reduction settings against the reference sequence")
    for path in lights + files:
        for key in MATCH:
            if metadata[path][key] != reference[key]:
                raise ValueError(f"{path.name} differs from lights in {key}")
    stack = np.empty((expected, *SHAPE), dtype=np.uint16)
    rows = []
    for i, (path, record) in enumerate(zip(files, records)):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if path.stat().st_size != record["size"] or digest != record["sha256"]:
            raise ValueError(f"Transfer check failed: {path.name}")
        raw = read_raw(path)
        if (raw.min(), raw.max()) != (record["raw_min"], record["raw_max"]):
            raise ValueError(f"RAW range differs from transfer log: {path.name}")
        tiles = np.median(raw.reshape(6, 476, 10, 429), axis=(1, 3))
        if abs(np.median(tiles) - 1024) > 40 or np.ptp(tiles) > 20:
            raise ValueError(f"Inspect dark level or light leak: {path.name}")
        stack[i] = raw
        rows.append(dict(file=path.name, sha256=digest, bytes=record["size"],
                         **{k: metadata[path][k] for k in TAGS if k != "SerialNumber"},
                         tile_min=float(tiles.min()), tile_max=float(tiles.max()),
                         median=float(np.median(raw)), minimum=int(raw.min()),
                         maximum=int(raw.max())))
    light_temps = [metadata[f]["CameraTemperature"] for f in lights]
    return stack, rows, [min(light_temps), max(light_temps)]


def combine(stack):
    """Clip isolated transients, preserving persistent detector structure."""
    shape = stack.shape[1:]
    mean = np.empty(shape, np.float32)
    scatter = np.empty_like(mean)
    count = np.empty(shape, np.uint8)
    for start in range(0, shape[0], 96):
        sl = slice(start, start + 96)
        data = stack[:, sl].astype(np.float32)
        centre = np.median(data, axis=0)
        dev = np.abs(data - centre)
        sigma = 1.4826 * np.median(dev, axis=0)
        # A floor avoids excessive clipping where the sample MAD is small.
        keep = dev <= 5 * np.maximum(sigma, np.median(sigma))
        count[sl] = keep.sum(axis=0)
        if np.any(count[sl] < 2):
            raise ValueError("Insufficient valid samples")
        mean[sl] = np.mean(data, axis=0, where=keep)
        scatter[sl] = np.std(data, axis=0, where=keep, ddof=1)
    return mean, scatter, count


def planes():
    for index, name in enumerate(PLANES):
        yield name, (slice(index // 2, None, 2), slice(index % 2, None, 2))


def quality(stack, master, scatter, count):
    """Flag suspect pixels and check a chronological split independently."""
    n = len(stack)
    flags = np.zeros(master.shape, np.uint8)
    flags[count < 0.75 * n] |= 4
    stats = {}
    for name, sl in planes():
        mean, sd = master[sl], scatter[sl]
        pedestal = float(np.median(mean))
        noise = float(np.median(sd))
        if noise <= 0:
            raise ValueError(f"No temporal noise in {name}")
        # Conservative screening thresholds, in native sample units.
        flags[sl][np.abs(mean - pedestal) > 8 * noise] |= 1
        flags[sl][sd > 3 * noise] |= 2
        # Identical samples are unusual in a noisy dark stack.
        flags[sl][sd == 0] |= 8
        good = flags[sl] == 0
        data = stack[(slice(None), *sl)]
        first = combine(data[:n//2])[0]
        second = combine(data[n//2:])[0]
        delta = (second - first)[good]
        stats[name] = dict(
            median_master_ADU=pedestal,
            median_temporal_sd_ADU=noise,
            typical_standard_error_ADU=noise / np.sqrt(n),
            median_late_minus_early_ADU=float(np.median(delta)),
            split_rms_ADU=float(np.sqrt(np.mean(delta**2, dtype=np.float64))),
            split_expected_rms_ADU=float(np.sqrt(
                np.mean(sd[good]**2, dtype=np.float64) * (1/(n//2) + 1/(n-n//2)))),
            pixels_flagged=int(np.count_nonzero(~good)),
        )
    return flags, stats


def build(run, output, n):
    if n < 8 or n > 255:
        raise ValueError("Use 8 to 255 dark frames")
    data, rows, light_temps = verified_frames(run, n)
    master, sd, count = combine(data)
    flags, stats = quality(data, master, sd, count)
    temps = [row["CameraTemperature"] for row in rows]
    report = dict(frames=n, first=rows[0]["file"], last=rows[-1]["file"],
                  lights_temperature_C=light_temps,
                  darks_temperature_C=[min(temps), max(temps)],
                  min_tile_median_ADU=min(r["tile_min"] for r in rows),
                  max_tile_median_ADU=max(r["tile_max"] for r in rows),
                  clipped_samples=int(np.sum(n - count, dtype=np.int64)),
                  flagged_pixels=int(np.count_nonzero(flags)),
                  total_pixels=master.size, planes=stats)
    output.mkdir(parents=True, exist_ok=True)
    file = output / "master_dark_iso1600_1-125s.fits"
    if any((output / f).exists() for f in (file.name, "darks.csv", "quality.json")):
        raise FileExistsError("Use a fresh destination to avoid overwriting existing results")
    header = fits.Header()
    header["INSTRUME"] = rows[0]["Model"]
    header["IMAGETYP"] = "MASTER DARK"
    header["EXPTIME"] = (rows[0]["ExposureTime"], "s")
    header["ISOSPEED"] = rows[0]["ISO"]
    header["NCOMBINE"] = n
    header["BAYERPAT"] = ("RGGB", "dcraw first row RG, second GB")
    header["BIASINCL"] = (True, "Black pedestal included, subtract only once")
    header["BUNIT"] = "ADU"
    header["TMIN"] = (min(temps), "Minimum EXIF camera temperature in deg C")
    header["TMAX"] = (max(temps), "Maximum EXIF camera temperature in deg C")
    header["HISTORY"] = "Raw CFA from dcraw -D -4 -t 0 -c, native sensor orientation."
    header["HISTORY"] = "Mean after 5 sigma clipping about the temporal median."
    header["HISTORY"] = "Sigma = 1.4826 * MAD with 96-row strip median sigma floor."
    header["HISTORY"] = "Long-exposure NR Auto, high ISO NR On (EXIF)."
    for row in rows:
        header["HISTORY"] = row["file"]
    primary = fits.PrimaryHDU(master, header)
    scatter = fits.ImageHDU(sd, name="STDDEV")
    scatter.header["BUNIT"] = "ADU"
    mask = fits.ImageHDU(flags, name="MASK")
    mask.header["BIT0"] = "Absolute level excursion > 8x plane median temporal SD"
    mask.header["BIT1"] = "Temporal SD > 3x plane median temporal SD"
    mask.header["BIT2"] = "Fewer than 75 percent of samples retained"
    mask.header["BIT3"] = "Zero temporal SD"
    hdus = fits.HDUList([primary, scatter, fits.ImageHDU(count, name="NKEEP"), mask])
    hdus.writeto(file, checksum=True)
    with fits.open(file, checksum=True) as result:
        result.verify("exception")
        for hdu in result:
            if (hdu.data.shape != SHAPE or not np.isfinite(hdu.data).all() or
                    hdu.verify_checksum() != 1 or hdu.verify_datasum() != 1):
                raise ValueError(f"Bad FITS extension {hdu.name}")
    with (output / "darks.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    text = json.dumps(report, indent=2, allow_nan=False)
    (output / "quality.json").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, default=RUN)
    parser.add_argument("--output", type=Path, default=BASE / "calibration" / "20261228")
    parser.add_argument("--count", type=int, default=16)
    args = parser.parse_args()
    build(args.run.resolve(), args.output.resolve(), args.count)

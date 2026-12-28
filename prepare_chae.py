"""Verify the Canon data and decode in sensor coordinates. No camera access."""
import csv
import hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import cv2 as cv
import numpy as np
from astropy.io import fits
from make_master_dark import RUN, BASE, read_raw, planes

CACHE = BASE / "build" / "chae"
OUT = BASE / "results" / "20261228"
DARK = BASE / "calibration/20261228/master_dark_iso1600_1-125s.fits"
IDS = list(range(8097,8127))
cv.setNumThreads(1)


def decode():
    CACHE.mkdir(parents=True, exist_ok=True)
    with fits.open(DARK) as f:
        assert all(x.verify_checksum()==1 and x.verify_datasum()==1 for x in f)
        dark = f[0].data.astype('f')
        mask = f['MASK'].data != 0
    with (RUN / "frames.csv").open() as file:
        rows = list(csv.DictReader(file))
    assert [r["name"] for r in rows] == [f"IMG_{i}.CR2" for i in IDS]

    def process(row):
        src = RUN / row['name']
        if hashlib.sha256(src.read_bytes()).hexdigest() != row["sha256"]:
            raise ValueError(f"Hash mismatch for {src}")
        a = read_raw(src)
        good = (~mask) & (a < 15500)
        v = a.astype('f')-dark
        v[~good] = np.nan
        # The two green phases are combined only for geometric matching.
        g = (v[::2,1::2] + v[1::2,::2])/2
        image = cv.GaussianBlur(np.nan_to_num(g),(0,0),1.45)
        image /= np.maximum(cv.GaussianBlur(np.isfinite(g).astype('f'),(0,0),1.45),0.01)
        image = np.clip(np.arcsinh(image/100)*85,0,255).astype('uint8')
        cv.imwrite(str(CACHE / (src.stem+'.png')),image)
        np.save(CACHE / (src.stem+'.npy'),v)
        return (src.name,np.nanpercentile(v[::9,::9],[1,10,50,90,99]).round(1))
    with ThreadPoolExecutor(4) as pool:
        for info in pool.map(process,rows):
            print(*info,flush=True)


if __name__ == "__main__":
    decode()

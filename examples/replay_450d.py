"""Replay the photometric fit on the bundled, real, preprocessed 450D data.

This is not a RAW-decoding or registration test. Run from an installed CHAE
environment: python examples/replay_450d.py
"""
import argparse
import json
from pathlib import Path
import numpy as np
from chae.core import fit_plane

HERE = Path(__file__).resolve().parent

def replay(path):
    with np.load(path, allow_pickle=False) as d:
        signal, weights, transforms = d["signal"], d["weights"], d["transforms"]
        train, test = d["train"], d["holdout"]
        cell, iterations, penalty = int(d["cell"]), int(d["iterations"]), float(d["penalty"])
        phases = d["phases"]
        roll = float(d["roll_span_deg"])
    summaries = {}
    for k, (label, y, x) in enumerate(phases):
        r = fit_plane(signal[:, k], weights, transforms, (int(y), int(x)),
                      cell, train, test, iterations, penalty, repeat=True)
        scores = r["scores"]
        ok = np.isfinite(r["gain"])
        rr = r["repeatability"][np.isfinite(r["repeatability"])]
        def median(key):
            return float(np.median([q[key] for q in scores])) if scores else None
        a, b = median("unity_rms_pct"), median("flat_rms_pct")
        c, e = median("unity_median_abs_pct"), median("flat_median_abs_pct")
        passed = (len(scores) >= 3 and ok.mean() >= .8 and
                  b < .95*a and e <= c and
                  sum(q["flat_rms_pct"] < q["unity_rms_pct"] for q in scores) >= np.ceil(2*len(scores)/3) and
                  len(rr) >= .5*ok.sum() and np.median(rr) <= 2 and roll >= 25)
        summaries[str(label)] = dict(
            coverage=float(ok.mean()), validation_count=len(scores),
            unity_rms_pct=a, flat_rms_pct=b, unity_median_abs_pct=c,
            flat_median_abs_pct=e,
            median_split_half_difference_pct=float(np.median(rr)) if len(rr) else None,
            passes_internal_gate=bool(passed))
    return dict(train_count=len(train), holdout_count=len(test), cell=cell,
                roll_span_deg=roll, channels=summaries,
                status="provisionally_passed_internal_checks" if all(
                    s["passes_internal_gate"] for s in summaries.values()
                ) else "rejected_by_internal_checks")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=HERE / "canon450d_20261228.npz")
    p.add_argument("--expected", type=Path, default=HERE / "expected_450d.json")
    p.add_argument("--record", type=Path, help="Record a new reference instead of comparing")
    a = p.parse_args()
    result = replay(a.data)
    print(f"{result['train_count']} training, {result['holdout_count']} held-out frames; "
          f"{result['cell']} photosites per cell")
    print("CFA    unity RMS %   fitted RMS %   internal gate")
    for label, s in result["channels"].items():
        print(f"{label:3s}    {str(s['unity_rms_pct']):>11.6s}    "
              f"{str(s['flat_rms_pct']):>11.6s}    "
              f"{'pass' if s['passes_internal_gate'] else 'reject'}")
    print("Scientific result:", result["status"])
    if a.record:
        with a.record.open("x") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
        return
    expected = json.loads(a.expected.read_text())
    def compare(observed, target, key="result"):
        if isinstance(target, dict):
            if observed.keys() != target.keys():
                raise AssertionError(f"{key}: keys differ")
            for name in target:
                compare(observed[name], target[name], f"{key}.{name}")
        elif isinstance(target, float):
            if not np.isclose(observed, target, rtol=.005, atol=.03):
                raise AssertionError(f"{key}: {observed} != {target}")
        elif observed != target:
            raise AssertionError(f"{key}: {observed} != {target}")
    compare(result, expected)
    print("Replay matched the reference result (this is not scientific acceptance).")

if __name__ == "__main__":
    main()


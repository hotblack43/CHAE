"""Create the portable coarse grid from the archived 28 Dec 2026 legacy reduction."""
import argparse
from pathlib import Path
import numpy as np

def generate(cells_path, transforms_path, output):
    with np.load(cells_path, allow_pickle=False) as d:
        s, valid, w = d["signal"], d["valid"], d["weight"]
    # Original 12-photosite cells: only keep coarser 4x4 blocks with
    # at least 13 valid fine cells. The coarse footprint is 48 photosites.
    n, channels, h, width = s.shape
    assert (n, channels, h, width) == (30,4,238,357)
    H, W = h//4, width//4
    v = valid[:, :H*4, :W*4].reshape(n,H,4,W,4)
    count = v.sum(axis=(2,4))
    a = s[:, :, :H*4, :W*4].reshape(n,4,H,4,W,4)
    signal = np.where(v[:,None], a, 0).sum(axis=(3,5))/np.maximum(count[:,None],1)
    signal = np.where(count[:,None]>=13, signal, np.nan).astype("f")
    weight = np.where(v,w[:,:H*4,:W*4].reshape(n,H,4,W,4),0).sum(axis=(2,4))/np.maximum(count,1)
    weight = np.where(count>=13,weight,0).astype("f")
    # Convert the archived affine maps from full Bayer coordinates to the
    # original cropped detector coordinates. Crop is two photosites at left.
    old = np.load(transforms_path, allow_pickle=False)
    assert old.shape == (30,2,3)
    transform = np.repeat(np.eye(3)[None],n,axis=0)
    transform[:,:2] = old
    T = np.eye(3); T[0,2] = 1
    transform = np.linalg.inv(T) @ transform @ T
    holdout = np.array([2,3,9,10,22,23]) # original six withheld exposures
    train = np.setdiff1d(np.arange(n),holdout)
    angle = np.degrees(np.unwrap(np.arctan2(transform[train,1,0],transform[train,0,0])))
    np.savez_compressed(output,signal=signal,weights=weight,transforms=transform,
                        train=train,holdout=holdout,cell=48,iterations=200,penalty=2.,
                        phases=np.array([["R","0","0"],["G1","0","1"],["G2","1","0"],["B","1","1"]]),
                        roll_span_deg=float(np.ptp(angle)))

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cells",type=Path);p.add_argument("transforms",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();generate(a.cells,a.transforms,a.output)


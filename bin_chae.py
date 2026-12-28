"""Summarise native Bayer planes on a common 12 by 12 photosite grid."""
from concurrent.futures import ThreadPoolExecutor

import cv2 as cv
import numpy as np
from prepare_chae import IDS, CACHE, planes

H,W = 238,357
B = 6  # Same-colour photosites per side
# Sensor indices [0:2856, 2:4286]. No automatic orientation or demosaicing.


def block(i):
    raw = np.load(CACHE/f'IMG_{i}.npy',mmap_mode='r')
    means, valid = [], []
    for _, sl in planes():
        sample = raw[sl][:,1:-2].reshape(H,B,W,B)
        n = np.isfinite(sample).sum((1,3))
        means.append(np.nansum(sample,axis=(1,3))/np.maximum(n,1))
        valid.append(n >= 28)
    a = np.float32(means)
    green = (a[1]+a[2])/2
    # Use well-illuminated low-gradient patches to minimise interpolation,
    # motion blur and parallax at the edges of objects on the wall.
    smooth = cv.GaussianBlur(green,(5,5),.85)
    kernel = np.ones((5,5),np.uint8)
    span = cv.dilate(smooth,kernel)-cv.erode(smooth,kernel)
    good = np.all(valid,axis=0) & (span < .12*smooth) & (green > 160)
    good &= (a[0]>100) & (a[3]>45)
    return a,good


if __name__ == '__main__':
    with ThreadPoolExecutor(4) as pool:
        a, good = map(np.array,zip(*pool.map(block, IDS)))
    np.savez(CACHE/'cells.npz', signal=a, valid=good)
    print("Accepted fraction by frame:",np.round(good.mean((1,2)),3))
    print("Detector support (frames)",np.percentile(good.sum(0),[0,5,10,25,50,90,100]))

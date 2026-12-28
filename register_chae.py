"""Measure sensor-to-reference geometry on the combined green plane."""
from concurrent.futures import ThreadPoolExecutor
import csv
import numpy as np
import cv2 as cv
from prepare_chae import IDS, CACHE, OUT

REF = 8111
HELD = {8099, 8100, 8106, 8107, 8119, 8120}


def features(i):
    img = cv.imread(str(CACHE/f"IMG_{i}.png"),0)
    pts, d = cv.SIFT_create(nfeatures=2000, contrastThreshold=0.025).detectAndCompute(img,None)
    return np.float32([p.pt for p in pts]), np.sqrt(d/d.sum(1,keepdims=True))


def pairs(a,b):
    kp, f = a
    kq, g = b
    bf = cv.BFMatcher()
    rev = {m.queryIdx:m.trainIdx for m in bf.match(g,f)}
    good = [(m.queryIdx,m.trainIdx) for m,n in bf.knnMatch(f,g,k=2)
            if m.distance < .8*n.distance and rev[m.trainIdx]==m.queryIdx]
    i,j = np.array(good).T
    return kp[i],kq[j]


def register():
    OUT.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(5) as pool:
        feats = dict(zip(IDS,pool.map(features,IDS)))
    matrices = []
    rows = []
    for i in IDS:
        x,y = pairs(feats[i],feats[REF])
        m, ok = cv.estimateAffinePartial2D(x,y,ransacReprojThreshold=6,maxIters=5000)
        dist = np.linalg.norm(x@m[:,:2].T+m[:,2]-y,axis=1)
        centre = np.array([1072,713.5])
        dx,dy = m[:,:2]@centre+m[:,2]-centre
        info = dict(frame=i,held=int(i in HELD),matches=len(x),inliers=int(ok.sum()),
                    angle_deg=round(np.degrees(np.arctan2(m[1,0],m[0,0])),2),
                    scale=round(np.linalg.norm(m[0,:2]),5),
                    dx=round(dx,2),dy=round(dy,2),
                    median_px=round(np.median(dist[ok.ravel()>0]),2),
                    span_x=int(np.ptp(x[ok.ravel()>0,0])),span_y=int(np.ptp(x[ok.ravel()>0,1])))
        print(*info.values(),flush=True)
        rows.append(info)
        matrices.append(m)
    with (OUT/'registration.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    np.save(OUT/'transforms.npy',matrices)


if __name__ == '__main__':
    register()

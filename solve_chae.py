"""Chae (2004a) masked log-space iteration with externally measured geometry.

Generalises the shift operators to similarity transforms. The adjoint of the
bilinear sampler, normalised by total weight, accumulates the scene. The
detector and scalar updates use the same residual as gaincalib.pro.
"""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import argparse
import cv2 as cv

import numpy as np
from scipy.sparse import csr_matrix

from prepare_chae import IDS, CACHE, OUT, planes
from register_chae import HELD
from bin_chae import H, W, B


def projector(x, y, width, size):
    """Bilinear map from the reference scene to a list of detector cells."""
    ix = np.floor(x).astype('i')
    iy = np.floor(y).astype('i')
    if min(ix.min(),iy.min()) < 0 or ix.max()+1 >= width or iy.max()+1 >= size//width:
        raise ValueError('Insufficient scene bounds')
    dx,dy = x-ix,y-iy
    index = (iy*width+ix)[:,None]+np.int32([0,1,width,width+1])
    weight = np.column_stack(((1-dx)*(1-dy),dx*(1-dy),(1-dx)*dy,dx*dy))
    return csr_matrix((weight.astype('f').ravel(),index.ravel(),
                       np.arange(0,4*x.size+1,4,dtype='i')), shape=(x.size,size))


@dataclass
class Fit:
    scene: np.ndarray
    gain: np.ndarray
    level: np.ndarray
    changes: list
    information: np.ndarray


def solve(y, p, k, A, ndet, nframes, niter, free=True, unity=False,
          reliability=None, penalty=0.):
    """Weighted Chae updates. p indexes the detector, k the frame, A the scene."""
    gain = np.zeros(ndet,'f')
    level = np.zeros(nframes,'f')
    changes = []
    AT = A.T
    valid = np.bincount(p,minlength=ndet)>0
    if penalty and not unity:
        # Only measured neighbours contribute to the smoothness penalty.
        def blur(v):
            return cv.GaussianBlur(v.reshape(H,W),(7,7),1.25,
                                   borderType=cv.BORDER_CONSTANT).ravel()
        neighbours = blur(valid.astype('f'))
    for step in range(niter):
        if step == 0 or (reliability is not None and step in (20,60)):
            if step == 0:
                w = np.ones(len(y),'f') if reliability is None else reliability
            else:
                # Downweight misregistered structure after the broad gain emerges.
                w = reliability / (1 + (residual/.10)**2)
            den_s = (AT @ w).clip(1.e-10)
            den_p = np.bincount(p,w,minlength=ndet).astype('f')
            den_k = np.bincount(k,w,minlength=nframes)
            if np.min(den_k) <= 0:
                raise ValueError('Frame without valid observations')
        scene = (AT @ (w * (y - gain[p] - level[k]))) / den_s
        residual = y - (A @ scene) - level[k] - gain[p]
        weighted = w * residual
        if free:
            level += np.bincount(k,weighted,minlength=nframes)/den_k
            level -= level.mean()
        if not unity:
            num = np.bincount(p,weighted,minlength=ndet).astype('f')
            den = den_p
            if penalty:
                num += penalty * (blur(gain) - neighbours*gain)
                den = den_p + penalty*neighbours
            delta = num / np.maximum(den,1.e-10)
            gain[valid] += delta[valid]
            gain[valid] -= gain[valid].mean()
        if step in (0,4,9,19,39,59,99,159,niter-1):
            changes.append((step+1,float(np.sqrt(np.mean(residual**2))),
                            0. if unity else float(np.sqrt(np.mean(delta[valid]**2)))))
        if unity and not free:
            break
    scene = (AT @ (w * (y - gain[p] - level[k]))) / den_s
    return Fit(scene,gain,level,changes,den_p)


def geometry(transforms, shape, sl):
    # SIFT coordinates refer to the centre of each 2x2 Bayer unit.
    # Account for the location of each CFA phase relative to that centre.
    sy,sx = sl[0].start,sl[1].start
    origin = np.array([1+(B-1)/2+(sx-.5)/2, (B-1)/2+(sy-.5)/2])
    k,r,c = np.nonzero(shape)
    u = origin[0]+c*B
    v = origin[1]+r*B
    m = transforms
    x = (m[k,0,0]*u+m[k,0,1]*v+m[k,0,2]-origin[0])/B
    y = (m[k,1,0]*u+m[k,1,1]*v+m[k,1,2]-origin[1])/B
    return k, r*W+c, x, y


def injection(p, k, A, nframes, niter, support, reliability):
    # Independent truth in detector coordinates. Generate a smooth scene on
    # the reference grid and use exactly the measured sampling and masks.
    r,c = np.indices((H,W),dtype='f')
    u,v = (c-(W-1)/2)/W, (r-(H-1)/2)/W
    truth = (0.10*u-0.05*v-1.15*(u*u+v*v)+.02*np.sin(32*u)).ravel()
    true_level = np.float32(.02*np.cos(np.arange(nframes)*.6))
    scene = np.float32(.1*np.cos(np.arange(A.shape[1])*.001))
    y = A @ scene + truth[p] + true_level[k]
    fit = solve(y,p,k,A,H*W,nframes,niter,reliability=reliability,penalty=2.)
    error = (fit.gain-truth)[support]
    print('Synthetic recovery, log RMS percent',100*error.std(),flush=True)
    return 100*float(error.std())


def supported(a, det):
    occupancy = a.T @ np.ones(a.shape[0],'f')
    return np.bincount(det,minlength=H*W)>=4, occupancy


def original_test(x,y,p,train,wall,width,size,At):
    """Reconstruct the original experiment's support using training data alone."""
    sel = np.flatnonzero(train & wall)
    a = projector(x[sel],y[sel],width,size)
    sel = sel[(a @ (a.T @ np.ones(len(sel),'f'))) >= 2.5]
    a = projector(x[sel],y[sel],width,size)
    support, occupancy = supported(a,p[sel])
    return wall[~train] & support[p[~train]] & ((At @ (occupancy>=2).astype('f'))>.99)


def one_plane(index, name, sl, transforms, cells, valid, include, label, niter, modes,
              reliability, wall):
    k,p,x,y = geometry(transforms,valid,sl)
    raw = np.log(cells[k,index,p//W,p%W])
    rel = reliability[k,p//W,p%W]
    old = wall[k,p//W,p%W]
    del cells
    train = include[k]
    x -= np.floor(x.min())-1
    y -= np.floor(y.min())-1
    width = int(x.max())+3
    size = (int(y.max())+3)*width
    A = projector(x[train],y[train],width,size)
    # Reject isolated scene samples that cannot constrain gain.
    weights = A.T @ np.ones(A.shape[0],'f')
    keep = (A @ weights) >= 2.5
    use = np.flatnonzero(train)[keep]
    a = projector(x[use],y[use],width,size)
    del A
    weights = a.T @ np.ones(a.shape[0],'f')
    det = p[use]
    frame = np.searchsorted(np.flatnonzero(include),k[use])
    counts = np.bincount(det,minlength=H*W)
    support = counts >= 4
    if label=='all':
        # Exact G1 footprint including the old scene-overlap criterion.
        sel = np.flatnonzero(old)
        orig = projector(x[sel],y[sel],width,size)
        original_counts = np.bincount(p[sel[(orig @ (orig.T @ np.ones(len(sel),'f'))) >= 2.5]],minlength=H*W)
        del orig
    test = ~train
    out = {'coverage':counts.reshape(H,W).astype('u1')}
    if label=='all':
        out['previous'] = original_counts.reshape(H,W).astype('u1')
    if test.any():
        At = projector(x[test],y[test],width,size)
        pt,kt = p[test],k[test]
        broad = support[pt] & ((At @ (weights>=2).astype('f'))>.99)
        good = original_test(x,y,p,train,old,width,size,At)
        assert np.all(~good | broad)
        # Disjoint 8-cell square control patches for an optional scalar offset.
        control = ((pt//W//8+2*(pt%W//8))%5)==0
    for mode in modes:
        free = mode!='fixed'
        fit = solve(raw[use],det,frame,a,H*W,int(include.sum()),niter,
                    free=free,unity=mode=='unity',reliability=rel[use],penalty=2.)
        if mode=='chae':
            out['information'] = fit.information.reshape(H,W)
        out[mode] = np.where(support,np.exp(fit.gain),np.nan).reshape(H,W)
        out[mode+'_level'] = np.exp(fit.level)
        out[mode+'_history'] = np.array(fit.changes)
        if test.any():
            resid = raw[test]-fit.gain[pt]-(At @ fit.scene)
            scores = []
            expanded = []
            for j in np.flatnonzero(~include):
                valid_test = good & (kt==j)
                offset = float(np.mean(resid[valid_test & control]))
                score = valid_test & ~control
                err = resid[score]
                rms = lambda r: 100*np.sqrt(np.mean(np.expm1(r)**2,dtype='d'))
                radius = np.hypot((pt[score]%W-(W-1)/2)/W,
                                  (pt[score]//W-(H-1)/2)/W)
                scores.append([IDS[j],len(err),np.exp(offset),rms(err),rms(err-offset),
                               rms(err[radius<.25]-offset),rms(err[radius>=.4]-offset)])
                # Use the same control factor for the broader test.
                for region in (broad, broad & ~good, broad & (np.hypot(
                        pt%W-(W-1)/2,pt//W-(H-1)/2)<18)):
                    pick = region & (kt==j) & ~control
                    e = resid[pick]-offset
                    expanded.append([IDS[j],len(e),rms(e),100*np.median(np.abs(np.expm1(e)))])
            out[mode+'_scores'] = np.array(scores)
            out[mode+'_expanded'] = np.array(expanded)
        print(label,name,mode,'RMS log, last change',fit.changes[-1],
              'gain p5/50/95',np.nanpercentile(out[mode],[5,50,95]).round(4),flush=True)
    if label=='all' and name=='G1':
        out['injection_pct'] = injection(det,frame,a,int(include.sum()),niter,support,rel[use])
    np.savez(CACHE/f'{label}_{name}.npz',**out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--iterations',type=int,default=320)
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--sets',nargs='+',choices=['train','all','odd','even'],
                        default=['train','all','odd','even'])
    args=parser.parse_args()
    transforms = np.load(OUT/'transforms.npy')
    cells = np.load(CACHE/'cells.npz')
    data, valid = cells['signal'],cells['valid']
    reliability, wall = cells['weight'],cells['wall']
    for label in args.sets:
        include = np.array([i not in HELD if label=='train' else
                            i%2==1 if label=='odd' else i%2==0 if label=='even'
                            else True for i in IDS])
        modes = ['unity','fixed','chae'] if label=='train' else ['chae']
        with ThreadPoolExecutor(args.jobs) as pool:
            jobs=[pool.submit(one_plane,index,name,sl,transforms,data,valid,
                              include,label,args.iterations,modes,reliability,wall)
                  for index,(name,sl) in enumerate(planes())]
            for job in jobs:
                job.result()


if __name__ == '__main__':
    main()

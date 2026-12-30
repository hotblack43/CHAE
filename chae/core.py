"""Masked log-space Chae iteration, independent of camera or image dimensions."""
from dataclasses import dataclass
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.sparse import csr_matrix

@dataclass
class Fit:
    scene: np.ndarray
    gain: np.ndarray
    level: np.ndarray
    information: np.ndarray
    history: list

def projector(x, y, width, height):
    x,y=np.asarray(x),np.asarray(y)
    ix,iy=np.floor(x).astype('int32'),np.floor(y).astype('int32')
    if not len(x) or np.any(ix<0) or np.any(iy<0) or np.any(ix+1>=width) or np.any(iy+1>=height):
        raise ValueError("Invalid scene bounds")
    dx,dy=x-ix,y-iy
    index=(iy*width+ix)[:,None]+np.array([0,1,width,width+1],np.int32)
    weights=np.column_stack(((1-dx)*(1-dy),dx*(1-dy),(1-dx)*dy,dx*dy)).astype('f')
    return csr_matrix((weights.ravel(),index.ravel(),np.arange(0,4*x.size+1,4,dtype='int32')),shape=(x.size,width*height))

def solve(y,p,k,A,shape,nframes,niter=200,reliability=None,penalty=2.,unity=False):
    """Estimate scene, relative detector gain and relative frame illumination."""
    y=np.asarray(y,dtype='f'); ndet=int(np.prod(shape))
    gain=np.zeros(ndet,'f');level=np.zeros(nframes,'f')
    base=np.ones(len(y),'f') if reliability is None else np.asarray(reliability,'f')
    if not len(y) or np.any(~np.isfinite(y)) or np.any(~np.isfinite(base)) or np.any(base<=0):
        raise ValueError("Invalid log observations or weights")
    valid=np.bincount(p,minlength=ndet)>0
    AT=A.T
    def blur(a):
        return gaussian_filter(a.reshape(shape),1.25,mode='constant',truncate=2.4).ravel()
    neighbours=blur(valid.astype('f')) if penalty and not unity else 0
    history=[]
    for step in range(niter):
        if step==0 or step in (20,60):
            w=base.copy() if step==0 else base/(1+(residual/.10)**2)
            den_s=np.maximum(AT@w,1.e-10)
            den_p=np.bincount(p,w,minlength=ndet).astype('f')
            den_k=np.bincount(k,w,minlength=nframes)
            if np.any(den_k<=0): raise ValueError("Training frame lacks usable observations")
        scene=(AT@(w*(y-gain[p]-level[k])))/den_s
        residual=y-A@scene-level[k]-gain[p]
        weighted=w*residual
        level+=np.bincount(k,weighted,minlength=nframes)/den_k
        level-=level.mean()
        update=0.
        if not unity:
            num=np.bincount(p,weighted,minlength=ndet).astype('f')
            den=den_p
            if penalty:
                num+=penalty*(blur(gain)-neighbours*gain)
                den=den+penalty*neighbours
            delta=num/np.maximum(den,1.e-10)
            gain[valid]+=delta[valid]
            gain[valid]-=gain[valid].mean()
            update=float(np.sqrt(np.mean(delta[valid]**2)))
        if step in (0,4,9,19,39,59,99,159,niter-1):
            history.append([step+1,float(np.sqrt(np.mean(residual**2))),update])
    scene=(AT@(w*(y-gain[p]-level[k])))/den_s
    return Fit(scene,gain,level,den_p,history)

def mapped(H, x, y):
    p=H@np.stack([x,y,np.ones_like(x)])
    return p[0]/p[2],p[1]/p[2]

def observations(signal, weights, transforms, phase, cell):
    """Transforms map unbinned Bayer-unit coordinates to a common reference."""
    shape=signal.shape[-2:]; h,w=shape; B=cell/2
    k,r,c=np.nonzero(np.isfinite(signal)&(signal>0)&(weights>0))
    sy,sx=phase
    origin=np.array([(B-1)/2+(sx-.5)/2,(B-1)/2+(sy-.5)/2])
    u=origin[0]+c*B;v=origin[1]+r*B
    x=np.empty(len(k));y=x.copy()
    for i in np.unique(k):
        sel=k==i
        X,Y=mapped(transforms[i],u[sel],v[sel])
        x[sel]=(X-origin[0])/B;y[sel]=(Y-origin[1])/B
    good=np.isfinite(x)&np.isfinite(y)
    return k[good],(r*w+c)[good],x[good],y[good],np.log(signal[k[good],r[good],c[good]]).astype('f'),weights[k[good],r[good],c[good]].astype('f')

def fit_plane(signal,weights,transforms,phase,cell,train,test,iterations=200,penalty=2.,min_support=4,repeat=True):
    """Train and evaluate on disjoint exposures and identical test cells."""
    shape=signal.shape[-2:];h,w=shape;ndet=h*w
    k,p,x,y,log,rel=observations(signal,weights,transforms,phase,cell)
    used=np.isin(k,np.r_[train,test])
    k,p,x,y,log,rel=[a[used] for a in (k,p,x,y,log,rel)]
    if not len(k):raise ValueError("No valid observations")
    x-=np.floor(x.min())-1;y-=np.floor(y.min())-1
    width,height=int(x.max())+3,int(y.max())+3
    if width*height>12*ndet:raise ValueError("Implausible registration extent")
    def training(ids,unity=False):
        sel=np.flatnonzero(np.isin(k,ids))
        A=projector(x[sel],y[sel],width,height)
        occ=A.T@np.ones(len(sel),'f')
        sel=sel[(A@occ)>=2.5]
        A=projector(x[sel],y[sel],width,height)
        frame=np.searchsorted(ids,k[sel])
        counts=np.bincount(p[sel],minlength=ndet)
        fit=solve(log[sel],p[sel],frame,A,shape,len(ids),iterations,rel[sel],penalty,unity)
        return fit,counts,A.T@np.ones(len(sel),'f')
    train=np.sort(train);test=np.sort(test)
    fit,count,occ=training(train);null,ncount,nocc=training(train,True)
    support=(count>=min_support)&(fit.information>0)
    if not support.any():raise ValueError('No detector cells with sufficient support')
    gain=fit.gain.copy();gain-=gain[support].mean()
    # Compensate scene normalization so predictions remain unchanged.
    offset=float((fit.gain-gain)[0]);fit.scene+=offset;fit.gain=gain
    idx=np.flatnonzero(np.isin(k,test))
    A=projector(x[idx],y[idx],width,height)
    ok=support[p[idx]]&(ncount[p[idx]]>=min_support)&((A@(occ>=2).astype('f'))>.99)&((A@(nocc>=2).astype('f'))>.99)
    pred=log[idx]-fit.gain[p[idx]]-A@fit.scene
    base=log[idx]-A@null.scene
    # Fit scalar on a spatially separated fifth of eligible pixels.
    control=((p[idx]//w//8+2*(p[idx]%w//8))%5)==0
    scores=[]
    def metrics(errors):
        e=np.expm1(errors)
        return float(100*np.sqrt(np.mean(e**2,dtype='d'))),float(100*np.median(np.abs(e)))
    for i in test:
        cal=ok&(k[idx]==i)&control;ev=ok&(k[idx]==i)&~control
        if cal.sum()<20 or ev.sum()<50:continue
        a,b=metrics(base[ev]-np.median(base[cal]));c,d=metrics(pred[ev]-np.median(pred[cal]))
        scores.append(dict(index=int(i),cells=int(ev.sum()),coverage=float(ev.sum()/ndet),
                           unity_rms_pct=a,flat_rms_pct=c,unity_median_abs_pct=b,flat_median_abs_pct=d,
                           illumination=float(np.exp(np.median(pred[cal])))))
    rep=np.full(ndet,np.nan,'f')
    if repeat and len(train)>=12:
        try:
            a,ac,_=training(train[::2]);b,bc,_=training(train[1::2])
            common=(ac>=2)&(bc>=2)&support
            if common.any():
                delta=a.gain-b.gain;delta-=np.median(delta[common]);rep[common]=100*np.abs(delta[common])/2
        except ValueError:
            pass
    return dict(gain=np.where(support,np.exp(gain),np.nan).reshape(shape),count=count.reshape(shape),
                weights=fit.information.reshape(shape),repeatability=rep.reshape(shape),
                history=fit.history,scores=scores,levels=np.exp(fit.level).tolist())

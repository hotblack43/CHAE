"""Feature-graph registration with training-only global geometry."""
import heapq,itertools
import numpy as np
from scipy.optimize import least_squares
from scipy.sparse import lil_matrix

def register(images,scales,train,test,min_matches=20):
    import cv2 as cv
    cv.setNumThreads(2);cv.setRNGSeed(123)
    N=len(images);h,w=next(im.shape for im in images if im is not None)
    sift=cv.SIFT_create(nfeatures=6500,contrastThreshold=.006,edgeThreshold=18)
    feats=[sift.detectAndCompute(im,None) if im is not None else ([],None) for im in images]
    matcher=cv.FlannBasedMatcher(dict(algorithm=1,trees=5),dict(checks=64))
    g=[[] for _ in images];edges=[]
    corners=np.float32([[0,0],[w-1,0],[w-1,h-1],[0,h-1]])
    def proj(x,H):
        p=np.c_[x,np.ones(len(x))]@H.T;return p[:,:2]/p[:,2:]
    def valid(H):
        d=proj(corners,H).astype('f')
        if not np.isfinite(d).all() or not cv.isContourConvex(d) or np.abs(d).max()>4*max(h,w):return False
        area=abs(cv.contourArea(d))
        if not .25*h*w<area<3*h*w:return False
        overlap,_=cv.intersectConvexConvex(corners,d)
        return overlap>.12*h*w
    train=set(map(int,train));test=set(map(int,test))
    for i,j in itertools.combinations(range(N),2):
        if i in test and j in test:continue
        ka,a=feats[i];kb,b=feats[j]
        if a is None or b is None or min(len(a),len(b))<2:continue
        aa=matcher.knnMatch(a,b,k=2);bb=matcher.knnMatch(b,a,k=2)
        ma={m.queryIdx:m.trainIdx for pair in aa if len(pair)==2 for m,n in [pair] if m.distance<.82*n.distance}
        mb={m.queryIdx:m.trainIdx for pair in bb if len(pair)==2 for m,n in [pair] if m.distance<.82*n.distance}
        pairs=[(u,v) for u,v in ma.items() if mb.get(v)==u]
        if len(pairs)<min_matches:continue
        x=np.float32([ka[u].pt for u,v in pairs]);y=np.float32([kb[v].pt for u,v in pairs])
        # Guard against locally clustered and chance feature registrations.
        rng=np.random.default_rng(i*101+j);perm=rng.permutation(len(x));cut=int(.75*len(x))
        tr,te=perm[:cut],perm[cut:]
        H,_=cv.findHomography(x[tr],y[tr],cv.USAC_MAGSAC,3.0,maxIters=5000,confidence=.999)
        if H is None or not valid(H):continue
        err=np.linalg.norm(proj(x,H)-y,axis=1);ok=err<3.5
        if ok.sum()<min_matches or (err[te]<3.5).sum()<max(4,int(.2*len(te))):continue
        hull=float(cv.contourArea(cv.convexHull(x[ok]))/(w*h))
        if hull<.04:continue
        H,_=cv.findHomography(x[ok],y[ok],cv.USAC_MAGSAC,3.,maxIters=5000,confidence=.999)
        if H is None or not valid(H):continue
        err=np.linalg.norm(proj(x,H)-y,axis=1);ok=err<3.5
        if ok.sum()<min_matches:continue
        ids=np.flatnonzero(ok);ids=rng.choice(ids,min(len(ids),150),replace=False)
        cost=1+50/ok.sum()+.5/hull+float(np.median(err[ok]))
        edge=dict(i=i,j=j,H=H,cost=cost,x=x[ids],y=y[ids],inliers=int(ok.sum()),hull=hull,median=float(np.median(err[ok])),p90=float(np.percentile(err[ok],90)))
        edges.append(edge)
        g[i].append((j,H,cost,edge));g[j].append((i,np.linalg.inv(H),cost,edge))
    # Reference selection and global fit use training data alone; test photos never
    # affect the training photometric or geometric solution.
    scores={i:sum(1/c for j,_,c,_ in g[i] if j in train) for i in train}
    ref=max(scores,key=scores.get)
    if scores[ref]<=0:raise ValueError("No reliable overlapping training exposures")
    M={}
    for i in sorted(train):
        seq=itertools.count();q=[(0,next(seq),i,np.eye(3))];seen=set()
        while q:
            cost,_,j,H=heapq.heappop(q)
            if j in seen:continue
            seen.add(j)
            if j==ref:M[i]=H/H[2,2];break
            for k,R,c,_ in g[j]:
                if k in train and k not in seen:heapq.heappush(q,(cost+c,next(seq),k,R@H))
    active=[i for i in M if i!=ref];loc={i:k for k,i in enumerate(active)}
    if len(M)<10:raise ValueError(f"Only {len(M)} training frames registered; need at least ten")
    T=np.array([[w/2,0,(w-1)/2],[0,h/2,(h-1)/2],[0,0,1.]])
    Ti=np.linalg.inv(T)
    def pack(H):
        H=Ti@H@T;return (H/H[2,2]).ravel()[:8]
    def mats(v):
        return {ref:np.eye(3),**{i:np.r_[v[8*k:8*k+8],1.].reshape(3,3) for i,k in loc.items()}}
    ed=[e for e in edges if e['i'] in M and e['j'] in M]
    for e in ed:e['xn']=proj(e['x'],Ti);e['yn']=proj(e['y'],Ti)
    def residual(v):
        m=mats(v)
        return np.concatenate([((proj(e['xn'],m[e['i']])-proj(e['yn'],m[e['j']]))*[w/2,h/2]).ravel() for e in ed])
    pars=np.concatenate([pack(M[i]) for i in active])
    sp=lil_matrix((sum(2*len(e['x']) for e in ed),len(pars)),dtype=np.int8);pos=0
    for e in ed:
        end=pos+2*len(e['x'])
        for i in (e['i'],e['j']):
            if i in loc:sp[pos:end,8*loc[i]:8*loc[i]+8]=1
        pos=end
    before=residual(pars)
    res=least_squares(residual,pars,jac_sparsity=sp.tocsr(),loss='soft_l1',f_scale=1.5,max_nfev=80)
    after=residual(res.x)
    if np.isfinite(after).all() and np.median(abs(after))<=np.median(abs(before)):
        for i,H in mats(res.x).items():
            J=T@H@Ti
            if np.isfinite(J).all() and abs(J[2,2])>1e-10:M[i]=J/J[2,2]
    # Align test image directly to the training component, without reoptimizing it.
    for i in sorted(test):
        opts=[(c,M[j]@H,e) for j,H,c,e in g[i] if j in M and j in train]
        if opts:
            _,H,_=min(opts,key=lambda x:x[0]);M[i]=H/H[2,2]
    Hs=np.full((N,3,3),np.nan)
    records=[]
    for i in range(N):
        e=[e for _,_,_,e in g[i] if e['i'] in M and e['j'] in M]
        if i in M:Hs[i]=np.linalg.inv(scales[ref])@M[i]@scales[i]
        records.append(dict(index=i,registered=i in M,holdout=i in test,features=len(feats[i][0]),
                            links=len(e),best_inliers=max((q['inliers'] for q in e),default=0),
                            median_pair_error_px=min((q['median'] for q in e),default=None),
                            angle_deg=float(np.degrees(np.arctan2(Hs[i,1,0],Hs[i,0,0]))) if i in M else None))
    diag=dict(reference=ref,edges=len(edges),training_edges=len(ed),
              bundle_median_before=float(np.median(np.linalg.norm(before.reshape(-1,2),axis=1))),
              bundle_median_after=float(np.median(np.linalg.norm(after.reshape(-1,2),axis=1))),
              registration_scale="resized green guide pixels",frames=records)
    return Hs,diag

"""RAW ingestion in native, linear Bayer coordinates; no demosaicing."""
from pathlib import Path
import json,shutil,subprocess,tempfile
import numpy as np
from scipy.ndimage import gaussian_filter,maximum_filter,minimum_filter

EXTENSIONS={".cr2",".cr3",".nef",".nrw",".arw",".dng",".raf",".orf",".rw2",".pef",".srw"}
TAGS=("Model","SerialNumber","InternalSerialNumber","ISO","ExposureTime","FNumber",
      "FocalLength","LensModel","CameraTemperature","LongExposureNoiseReduction",
      "HighISONoiseReduction","DateTimeOriginal","SubSecTimeOriginal")

def files(folder):
    folder=Path(folder)
    if not folder.is_dir():raise ValueError(f"Not a directory: {folder}")
    return sorted(p for p in folder.iterdir() if p.is_file() and p.suffix.lower() in EXTENSIONS)

def metadata(paths):
    if not shutil.which("exiftool"):
        raise ValueError("Install ExifTool and make exiftool available on PATH")
    result=[]
    for i in range(0,len(paths),40):
        cmd=["exiftool","-json","-n",*["-"+t for t in TAGS],*map(str,paths[i:i+40])]
        result+=json.loads(subprocess.check_output(cmd))
    bypath={str(Path(m["SourceFile"]).resolve()):m for m in result}
    return [bypath[str(p.resolve())] for p in paths]

def check_metadata(lights,darks,flats=(),flat_darks=()):
    if not lights or not darks:raise ValueError("Both lights and capped darks are required")
    base=lights[0]
    for key in ("Model","ISO","ExposureTime","FNumber","FocalLength"):
        if base.get(key) is None:raise ValueError(f"Missing required light EXIF field: {key}")
    def same(a,b):
        if isinstance(a,(int,float)) and isinstance(b,(int,float)):
            return bool(np.isclose(a,b,rtol=.001,atol=1e-8))
        return a==b
    for kind,rows,keys in (
        ("light",lights,("Model","SerialNumber","InternalSerialNumber","ISO","ExposureTime","FNumber","FocalLength","LensModel","LongExposureNoiseReduction","HighISONoiseReduction")),
        ("dark",darks,("Model","SerialNumber","InternalSerialNumber","ISO","ExposureTime","LongExposureNoiseReduction","HighISONoiseReduction")),
        ("conventional flat",flats,("Model","SerialNumber","InternalSerialNumber","ISO","FNumber","FocalLength","LensModel","LongExposureNoiseReduction","HighISONoiseReduction")+(() if flat_darks else ("ExposureTime",)))):
        for row in rows:
            for key in keys:
                if not same(base.get(key),row.get(key)):
                    raise ValueError(f"{kind} {row.get('SourceFile','?')}: {key} mismatch ({row.get(key)} vs {base.get(key)}). Separate the datasets or acquire matched darks.")
    warnings=[]
    if not base.get("SerialNumber") and not base.get("InternalSerialNumber"):
        warnings.append("Body serial unavailable: confirm that every exposure came from the same camera.")
    for key in ("LongExposureNoiseReduction","HighISONoiseReduction"):
        if base.get(key) is None:warnings.append(key+" not reported; confirm in-camera processing is disabled.")
    temps=[r["CameraTemperature"] for r in list(lights)+list(darks) if isinstance(r.get("CameraTemperature"),(float,int))]
    if len(temps)<len(lights)+len(darks):warnings.append("Some camera temperatures unavailable.")
    if temps and max(temps)-min(temps)>5:warnings.append(f"Camera temperature range {min(temps)}–{max(temps)} °C; dark mismatch is possible.")
    if flat_darks:
        if not flats:raise ValueError("Flat darks require conventional flats")
        warnings.extend(check_metadata(flats,flat_darks))
    return warnings

def read_raw(path):
    try:import rawpy
    except ImportError as e:raise ValueError("Install rawpy to decode RAW files") from e
    with rawpy.imread(str(path)) as r:
        # Visible photosites in physical sensor order, regardless of EXIF rotation.
        a=r.raw_image_visible.copy()
        pat=r.raw_colors_visible[:2,:2].copy()
        desc=r.color_desc.decode('ascii')
        if a.ndim!=2 or r.raw_pattern is None or r.raw_pattern.shape!=(2,2):
            raise ValueError(f"{path}: only ordinary 2x2 Bayer RAW is supported")
        colors=r.raw_colors_visible
        for y in range(2):
            for x in range(2):
                if not np.all(colors[y::2,x::2]==pat[y,x]):
                    raise ValueError(f"{path}: non-periodic CFA")
        labels=[desc[int(v)] for v in pat.ravel()]
        if sorted(labels)!=["B","G","G","R"]:raise ValueError(f"{path}: not a supported RGB Bayer mosaic")
        ph=[];ng=0
        for y in range(2):
            for x in range(2):
                c=desc[int(pat[y,x])]
                if c=="G":ng+=1;c=f"G{ng}"
                ph.append((c,y,x))
        ph=sorted(ph,key=lambda v:("R","G1","G2","B").index(v[0]))
        channel_white=r.camera_white_level_per_channel
        white=[int(channel_white[int(pat[y,x])]) if channel_white is not None and channel_white[int(pat[y,x])]>0 else int(r.white_level) for _,y,x in ph]
        info=dict(shape=list(a.shape),pattern="".join(labels),phases=[list(q) for q in ph],white=white,
                  black=[int(r.black_level_per_channel[int(pat[y,x])]) for _,y,x in ph])
    return a,info

def check_sensor(a,b,path):
    for k in ("shape","pattern","phases"):
        if a[k]!=b[k]:raise ValueError(f"{path}: RAW {k} differs from first exposure")
    # LibRaw may report image-dependent white and black levels even for
    # matched exposures. Keep strict geometry and EXIF checks; do not
    # mistake small changes in saturation/pedestal metadata for a new camera.
    aw,ab,bw,bb=(np.asarray(q[k],dtype=float) for q,k in
                 ((a,"white"),(a,"black"),(b,"white"),(b,"black")))
    span=aw-ab
    if not all(v.shape==(4,) and np.isfinite(v).all() for v in (aw,ab,bw,bb)):
        raise ValueError(f"{path}: invalid RAW level metadata")
    if np.any(ab<0) or np.any(bb<0) or np.any(span<=0) or np.any(bw<=bb):
        raise ValueError(f"{path}: invalid RAW black/white levels")
    if np.any(np.abs(bb-ab)>np.maximum(8.,.001*span)):
        raise ValueError(f"{path}: large RAW black-level difference; verify matched settings")
    ratio=(bw-bb)/span
    if np.any((ratio<.8)|(ratio>1.25)):
        raise ValueError(f"{path}: large RAW dynamic-range difference; verify matched settings")

def make_dark(paths,info,workdir):
    """Median dark includes black pedestal; flag hot and unstable photosites."""
    n=len(paths);h,w=info["shape"]
    if n<5:raise ValueError("At least five capped darks are required (16 or more recommended)")
    if shutil.disk_usage(workdir).free < n*h*w*2+4*h*w*4:
        raise ValueError("Insufficient disk space for temporary dark stack and calibration output")
    stack=np.memmap(Path(workdir)/"dark_stack.dat",mode="w+",shape=(n,h,w),dtype=np.uint16)
    medians=[];raw_levels=[]
    for i,p in enumerate(paths):
        a,b=read_raw(p);check_sensor(info,b,p)
        raw_levels.append({k:b[k] for k in ("black","white")})
        # Reject grossly different/illuminated darks, not just wrong filenames.
        medians.append(float(np.median(a[::8,::8])))
        stack[i]=a
    phase_black=np.mean(info["black"])
    if max(medians)-min(medians)>max(25.,.025*(min(info["white"])-phase_black)):
        raise ValueError("Dark image median levels vary excessively; check lens cap and settings")
    master=np.empty((h,w),'f');noise=master.copy();mask=np.zeros((h,w),np.uint8)
    for y in range(0,h,64):
        slab=np.asarray(stack[:,y:y+64,:],dtype='f')
        m=np.median(slab,axis=0);master[y:y+64]=m
        noise[y:y+64]=1.4826*np.median(np.abs(slab-m),axis=0)
    del stack
    for k,(_,y,x) in enumerate(info["phases"]):
        v=master[y::2,x::2];s=noise[y::2,x::2];m=mask[y::2,x::2]
        bg=float(np.median(v));spread=max(1.,1.4826*float(np.median(np.abs(v-bg))))
        typical=max(1.,float(np.median(s)))
        if bg-info["black"][k]>.10*(info["white"][k]-info["black"][k]):
            raise ValueError("Dark pedestal implausibly bright; verify capped darks")
        m[(v>bg+max(8*spread,8*typical,20))|(v>=.95*info["white"][k])]|=1
        m[s>max(8*typical,20)]|=2
    return master,mask,noise,dict(n=n,median_adu=medians,raw_levels=raw_levels,masked_fraction=float((mask!=0).mean()))

def bin_frame(a,info,master,mask,cell,noise):
    h,w=a.shape;H,W=h//cell,w//cell;B=cell//2
    sig=[];valid=[]
    for k,(_,y,x) in enumerate(info["phases"]):
        raw=a[y:y+H*cell:2,x:x+W*cell:2]
        val=raw.astype('f')-master[y:y+H*cell:2,x:x+W*cell:2]
        good=(mask[y:y+H*cell:2,x:x+W*cell:2]==0)&(raw<.98*info["white"][k])
        val[~good]=np.nan
        v=val.reshape(H,B,W,B)
        n=np.isfinite(v).sum((1,3));mean=np.nansum(v,axis=(1,3))/np.maximum(n,1)
        # Positive signal conditional on adequate signal-to-noise, no clipping after dark subtraction.
        floor=max(3.,5*float(np.median(noise[y::2,x::2]))/B)
        sig.append(np.where((n>=.8*B*B)&(mean>floor),mean,np.nan))
        valid.append(n)
    signal=np.asarray(sig,'f')
    greens=signal[1:3];ng=np.isfinite(greens).sum(axis=0)
    green=np.divide(np.nansum(greens,axis=0),ng,out=np.full(ng.shape,np.nan,dtype="f"),where=ng>0)
    good=np.isfinite(green)
    sm=gaussian_filter(np.nan_to_num(green),.85)/np.maximum(gaussian_filter(good.astype('f'),.85),.01)
    contrast=(maximum_filter(sm,3)-minimum_filter(sm,3))/np.maximum(sm,1)
    scale=max(1.,float(np.nanmedian(green))) if good.any() else 1.
    weight=np.clip(sm/scale,.1,1)**1.5/(1+(contrast/.15)**2)
    weight[~good]=0
    return signal,weight.astype('f'),np.asarray(valid)

def guide_image(a,master,mask,info):
    import cv2
    greens=[]
    h,w=a.shape;h-=h%2;w-=w%2
    for label,y,x in info["phases"]:
        if label.startswith("G"):
            v=a[y:h:2,x:w:2].astype('f')-master[y:h:2,x:w:2]
            v[mask[y:h:2,x:w:2]!=0]=0
            greens.append(np.maximum(v,0))
    im=np.log1p((greens[0]+greens[1])/2)
    scale=min(1.,1100/max(im.shape))
    h0,w0=im.shape
    if scale<1:im=cv2.resize(im,(round(w0*scale),round(h0*scale)),interpolation=cv2.INTER_AREA)
    lo,hi=np.percentile(im,[1,99])
    if hi-lo<.01:raise ValueError("Image lacks measurable texture")
    u=np.uint8(np.clip((im-lo)/(hi-lo)*255,0,255))
    u=cv2.createCLAHE(clipLimit=2.,tileGridSize=(8,8)).apply(u)
    # Exact pixel-centre convention for OpenCV resize.
    sx,sy=im.shape[1]/w0,im.shape[0]/h0
    T=np.array([[sx,0,(sx-1)/2],[0,sy,(sy-1)/2],[0,0,1.]])
    return u,T

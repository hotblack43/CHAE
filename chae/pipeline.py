"""Portable calibration, validation and conventional-flat comparison."""
from pathlib import Path
import json,tempfile,csv
import numpy as np
from astropy.io import fits
from . import __version__
from .raw import files,metadata,check_metadata,read_raw,check_sensor,make_dark,bin_frame,guide_image
from .register import register
from .core import fit_plane

def jsonout(p,a):p.write_text(json.dumps(a,indent=2,allow_nan=False)+"\n")
def write_csv(p,rows):
    if not rows:return
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def conventional(paths,info,master,mask,noise,cell):
    cubes=[]
    for p in paths:
        raw,s=read_raw(p);check_sensor(info,s,p)
        a,_,_=bin_frame(raw,s,master,mask,cell,noise)
        for k in range(4):
            if np.isfinite(a[k]).mean()<.8:raise ValueError(f"Conventional flat is too dark, saturated or masked: {p.name}")
            a[k]/=np.nanmedian(a[k])
        cubes.append(a)
    out=np.nanmedian(np.stack(cubes),axis=0)
    return out/np.exp(np.nanmean(np.log(out),axis=(-2,-1),keepdims=True))

def run(args):
    lights,darks=files(args.lights),files(args.darks)
    flats=files(args.flats) if args.flats else []
    flat_darks=files(args.flat_darks) if args.flat_darks else []
    if args.flat_darks and len(flat_darks)<5:raise ValueError("Provide at least five capped darks at the conventional-flat exposure")
    if args.flats and len(flats)<3:raise ValueError("Provide at least three conventional flat exposures")
    if len(lights)<15:raise ValueError("Need at least 15 light frames; 25–40 recommended")
    if len(lights)>100:raise ValueError("Limit a calibration to 100 frames; choose a representative subset")
    if len(set(p.resolve() for p in lights+darks+flats+flat_darks))!=len(lights+darks+flats+flat_darks):
        raise ValueError("Light, dark and conventional-flat datasets must be disjoint")
    if args.cell<8 or args.cell%2:raise ValueError("--cell must be an even number of photosites >=8")
    if not 30<=args.iterations<=2000:raise ValueError("--iterations must be between 30 and 2000")
    if args.penalty<0:raise ValueError("--penalty must be nonnegative")
    out=Path(args.output)
    if out.exists() and any(out.iterdir()):raise ValueError("Output directory is not empty; choose a new directory")
    lm,dm,fm=metadata(lights),metadata(darks),metadata(flats) if flats else []
    fdm=metadata(flat_darks) if flat_darks else []
    warnings=check_metadata(lm,dm,fm,fdm)
    # Choose withheld exposures deterministically across the series, before using their intensities.
    lights,lm=zip(*sorted(zip(lights,lm),key=lambda q:(q[1].get("DateTimeOriginal",""),q[1].get("SubSecTimeOriginal",""),str(q[0]))))
    n=len(lights);nh=max(3,n//5);test=np.linspace(1,n-2,nh,dtype=int);train=np.array([i for i in range(n) if i not in test])
    first,info=read_raw(lights[0]);del first
    if (info["shape"][0]//args.cell)*(info["shape"][1]//args.cell)*n>6_000_000:raise ValueError("Grid too large; increase --cell to reduce memory use")
    out.mkdir(parents=True,exist_ok=True)
    stats=dict(version=__version__,sensor=info,metadata=dict(lights=list(lm),darks=dm,flats=fm,flat_darks=fdm),warnings=warnings,cell=args.cell,
               planned_train=train.tolist(),planned_holdout=test.tolist())
    jsonout(out/"input_manifest.json",stats)
    scratch=Path(getattr(args,"scratch",None) or out)
    if not scratch.is_dir():raise ValueError("Scratch directory must exist")
    with tempfile.TemporaryDirectory(prefix="chae-",dir=scratch) as work:
        master,mask,noise,darkstats=make_dark(darks,info,work)
        header=fits.Header();header["INSTRUME"]=lm[0]["Model"];header["ISOSPEED"]=lm[0]["ISO"];header["EXPTIME"]=lm[0]["ExposureTime"];header["BAYERPAT"]=info["pattern"];header["NDARK"]=len(darks);header["BIASINCL"]=True
        fits.HDUList([fits.PrimaryHDU(master,header),fits.ImageHDU(mask,name="MASK"),fits.ImageHDU(noise,name="DARKMAD")]).writeto(out/"master_dark.fits",checksum=True)
        guide=[];scales=[];S=[];W=[];quality=[]
        print("Reading",n,"RAW frames",flush=True)
        for i,p in enumerate(lights):
            a,q=read_raw(p);check_sensor(info,q,p)
            s,w,count=bin_frame(a,q,master,mask,args.cell,noise);S.append(s);W.append(w)
            try:im,T=guide_image(a,master,mask,info)
            except ValueError:im,T=None,np.eye(3)
            guide.append(im);scales.append(T)
            quality.append(dict(index=i,file=p.name,usable_fraction=float(np.isfinite(s).mean()),guide_ok=im is not None,raw_black=q["black"],raw_white=q["white"]))
        S=np.stack(S);W=np.stack(W);del a
        if S.shape[-2]*S.shape[-1]*n>6_000_000:raise ValueError("Grid too large; increase --cell to reduce memory use")
        print("Registering scene",flush=True)
        H,reg=register(guide,scales,train,test)
        del guide
        for v,q in zip(reg["frames"],quality):v.update(q)
        jsonout(out/"registration.json",reg);np.save(out/"transforms.npy",H)
        accepted=np.isfinite(H).all(axis=(1,2))&(np.isfinite(S).mean(axis=(1,2,3))>.2)
        train=train[accepted[train]];test=test[accepted[test]]
        if len(train)<10 or len(test)<3:raise ValueError("Insufficient independent registered frames; inspect registration.json and repeat acquisition")
        ref=reg["reference"]
        stats["actual_train"]=train.tolist();stats["actual_holdout"]=test.tolist()
        # At least some substantial roll diversity is important to break scene/flat degeneracies.
        angles=[reg["frames"][i]["angle_deg"] for i in train]
        roll=float(np.ptp(np.unwrap(np.radians(angles)))*180/np.pi)
        stats["roll_span_deg"]=roll
        if roll<25:warnings.append("Small training roll diversity; smooth flat gradients may be poorly identifiable.")
        # Normalization constraints fix only the overall scale; map uncertainties remain empirical.
        result=[];allscore=[]
        for k,(label,y,x) in enumerate(info["phases"]):
            print("Fitting",label,flush=True)
            data=S[:,k].copy();data[~accepted]=np.nan
            r=fit_plane(data,W,H,(y,x),args.cell,train,test,args.iterations,args.penalty,repeat=True)
            for q in r["scores"]:allscore.append(dict(channel=label,file=lights[q["index"]].name,**q))
            result.append(r)
        gain=np.stack([q["gain"] for q in result]).astype('f')
        count=np.stack([q["count"] for q in result]).astype('int32')
        weight=np.stack([q["weights"] for q in result]).astype('f')
        repeatability=np.stack([q["repeatability"] for q in result]).astype('f')
        summaries={};pass_all=True
        for k,(label,_,_) in enumerate(info["phases"]):
            scores=result[k]["scores"];ok=np.isfinite(gain[k])
            rms0=float(np.median([q["unity_rms_pct"] for q in scores])) if scores else None
            rms1=float(np.median([q["flat_rms_pct"] for q in scores])) if scores else None
            mad0=float(np.median([q["unity_median_abs_pct"] for q in scores])) if scores else None
            mad1=float(np.median([q["flat_median_abs_pct"] for q in scores])) if scores else None
            rr=repeatability[k][np.isfinite(repeatability[k])]
            # Explicit provisional acceptance gate, not a claim of absolute calibration.
            passes=(len(scores)>=3 and ok.mean()>=.8 and rms0 is not None and rms1<.95*rms0 and mad1<=mad0 and
                    sum(q["flat_rms_pct"]<q["unity_rms_pct"] for q in scores)>=np.ceil(2*len(scores)/3) and
                    len(rr)>=.5*ok.sum() and np.median(rr)<=2 and roll>=25)
            pass_all=pass_all and passes
            summaries[label]=dict(coverage=float(ok.mean()),gain_p05_p50_p95=np.percentile(gain[k][ok],[5,50,95]).tolist(),
                                  validation_count=len(scores),unity_rms_pct=rms0,flat_rms_pct=rms1,unity_median_abs_pct=mad0,
                                  flat_median_abs_pct=mad1,median_split_half_difference_pct=float(np.median(rr)) if len(rr) else None,
                                  passes_internal_gate=bool(passes))
        header=header.copy();del header["BIASINCL"];header["DARKSUB"]=True
        header["CELL"]=args.cell;header["NTRAIN"]=len(train);header["NHOLD"]=len(test);header["FNUMBER"]=lm[0]["FNumber"];header["FOCALLEN"]=lm[0]["FocalLength"]
        header["VALIDATE"]="PROVISIONAL" if pass_all else "REJECTED"
        header["COMMENT"]="Relative gain, not inverse correction. Divide dark-subtracted data by gain."
        header["COMMENT"]="Array order R G1 G2 B; grid origin is native visible RAW; cropped bottom/right."
        header["COMMENT"]="REPEAT is half absolute split-fit log difference (%), not statistical standard error."
        for k,(label,y,x) in enumerate(info["phases"]):header[f"CFA{k}"]=f"{label}:{y},{x}"
        hdus=[fits.PrimaryHDU(gain,header),fits.ImageHDU(count,name="NFRAMES"),fits.ImageHDU(weight,name="SUMW"),fits.ImageHDU(repeatability,name="REPEAT")]
        comparison={}
        if flats:
            if flat_darks:
                fmast,fmask,fnoise,_=make_dark(flat_darks,info,work)
            else:fmast,fmask,fnoise=master,mask,noise
            cf=conventional(flats,info,fmast,fmask,fnoise,args.cell)
            ratio=np.log(gain/cf);difference=np.full_like(gain,np.nan)
            for k,(label,_,_) in enumerate(info["phases"]):
                ok=np.isfinite(ratio[k])
                if ok.any():
                    r=ratio[k][ok];r-=np.median(r)
                    difference[k][ok]=100*r
                    comparison[label]=dict(coverage=float(ok.mean()),rms_log_difference_pct=float(100*np.sqrt(np.mean(r**2))),
                                           median_abs_difference_pct=float(100*np.median(np.abs(r))))
            hdus.extend([fits.ImageHDU(cf.astype('f'),name="CONVENTIONAL"),fits.ImageHDU(difference,name="LOGDIFF")])
        fits.HDUList(hdus).writeto(out/"candidate_flat.fits",checksum=True)
        write_csv(out/"validation.csv",allscore)
        illum=[dict(channel=label,file=lights[i].name,relative_level=float(v)) for (label,_,_),r in zip(info["phases"],result) for i,v in zip(train,r["levels"])]
        write_csv(out/"illumination.csv",illum)
        report=dict(status="provisionally_passed_internal_checks" if pass_all else "rejected_by_internal_checks",
                    model=lm[0]["Model"],settings={k:lm[0][k] for k in ("ISO","ExposureTime","FNumber","FocalLength")},
                    sensor=info,cell=args.cell,train_count=len(train),holdout_count=len(test),rejected_frames=[str(lights[i].name) for i in range(n) if not accepted[i]],
                    roll_span_deg=roll,dark=darkstats,channels=summaries,conventional_comparison=comparison,warnings=warnings,
                    caveat="Spatial illumination, scene changes and lens geometry can be degenerate with gain. Internal repeatability is not absolute accuracy.")
        jsonout(out/"input_manifest.json",stats)
        jsonout(out/"report.json",report)
        jsonout(out/"convergence.json",{label:r["history"] for (label,_,_),r in zip(info["phases"],result)})
        print(json.dumps(report,indent=2),flush=True)
    return report

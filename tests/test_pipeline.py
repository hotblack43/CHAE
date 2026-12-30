"""End-to-end integration of portable workflow with synthetic mosaic inputs.

Mocks RAW decoding/EXIF and feature registration only; actual matched-dark
construction, binning, fit, holdout, optional flat comparison and FITS output.
"""
import contextlib,io,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from astropy.io import fits
from chae.pipeline import run
from chae.core import mapped

class Pipeline(unittest.TestCase):
    def test_synthetic_camera(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);h,w=288,384;cell=12
            folders={s:root/s for s in ("lights","darks","flats","flatdarks")}
            for p in folders.values():p.mkdir()
            info=dict(shape=[h,w],pattern="BGGR",phases=[["R",1,1],["G1",0,1],["G2",1,0],["B",0,0]],white=[16383]*4,black=[1024]*4)
            Y,X=np.indices((h,w),dtype=float)
            gain=np.exp(-.32*((X-w/2)/(w/2))**2-.24*((Y-h/2)/(h/2))**2)
            centre=np.array([(w/2-1)/2,(h/2-1)/2])
            raw={};met={};trans=[];rng=np.random.default_rng(42)
            def add(kind,i,a):
                p=folders[kind]/f"{i:03}.CR2";p.touch();raw[p]=np.round(a).astype('uint16')
                met[p]=dict(SourceFile=str(p),Model="Synthetic Bayer",SerialNumber="one",ISO=400,ExposureTime=.02 if kind in ("flats","flatdarks") else .01,FNumber=5.6,FocalLength=35,LongExposureNoiseReduction=0,HighISONoiseReduction=0,DateTimeOriginal=f"2026:01:01 00:00:{i:02}")
            for i in range(24):
                t=np.deg2rad(i*15);R=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
                H=np.eye(3);H[:2,:2]=R;H[:2,2]=centre-R@centre+rng.uniform(-15,15,2);trans.append(H)
                U,V=mapped(H,(X/2-.25).ravel(),(Y/2-.25).ravel())
                scene=2500*np.exp(.1*np.sin(U/40)+.08*np.cos(V/30)+.07*np.cos((U+V)/20))
                add("lights",i,1024+gain*scene.reshape(h,w)*np.exp(.04*np.sin(i)))
            for i in range(6):
                add("darks",i,1024+rng.normal(0,3,(h,w)))
                add("flatdarks",i,1024+rng.normal(0,3,(h,w)))
            for i in range(3):add("flats",i,1024+4000*gain)
            def rd(p):return raw[p].copy(),info
            def reg(images,scales,train,test):
                return np.stack(trans),dict(reference=0,frames=[dict(index=i,registered=True,holdout=i in test,angle_deg=i*15.) for i in range(len(trans))])
            args=SimpleNamespace(lights=folders["lights"],darks=folders["darks"],flats=folders["flats"],flat_darks=folders["flatdarks"],output=root/"out",cell=cell,iterations=160,penalty=.2)
            with patch("chae.raw.read_raw",rd),patch("chae.pipeline.read_raw",rd),patch("chae.pipeline.metadata",lambda pp:[met[p] for p in pp]),patch("chae.pipeline.guide_image",lambda *a:(np.zeros((20,20),'u1'),np.eye(3))),patch("chae.pipeline.register",reg),contextlib.redirect_stdout(io.StringIO()):
                result=run(args)
            self.assertEqual(result["holdout_count"],4)
            self.assertEqual(result["train_count"],20)
            self.assertEqual(len(result["channels"]),4)
            self.assertTrue(result["conventional_comparison"])
            with fits.open(args.output/"candidate_flat.fits",checksum=True) as f:
                self.assertEqual(f[0].data.shape,(4,h//cell,w//cell))
                self.assertTrue(np.all(np.isfinite(f["CONVENTIONAL"].data)))
                self.assertEqual(f["REPEAT"].data.shape,f[0].data.shape)
            for k,v in result["channels"].items():
                self.assertLess(v["flat_rms_pct"],v["unity_rms_pct"])
                self.assertLess(result["conventional_comparison"][k]["rms_log_difference_pct"],5)
if __name__=="__main__":unittest.main()

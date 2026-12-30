import unittest
import numpy as np
from scipy.sparse import csr_matrix
from chae.core import projector,solve,fit_plane,mapped
from chae.raw import check_metadata,bin_frame,check_sensor

class Core(unittest.TestCase):
    def test_integer_dithers(self):
        n=11;p=np.tile(np.arange(n),n);k=np.repeat(np.arange(n),n)
        s=(p+k)%n
        A=csr_matrix((np.ones(n*n,'f'),(np.arange(n*n),s)),shape=(n*n,n))
        gain=np.linspace(-.2,.2,n);lev=np.linspace(.035,-.035,n);scene=5+.11*np.sin(np.arange(n))
        f=solve(gain[p]+lev[k]+scene[s],p,k,A,(1,n),n,10,penalty=0)
        np.testing.assert_allclose(f.gain,gain,atol=2e-6)
        np.testing.assert_allclose(f.level,lev,atol=2e-6)
        np.testing.assert_allclose(f.scene,scene,atol=2e-6)
    def test_projector(self):
        x=np.array([0,.25,2.8]);y=np.array([1.5,0,1.7]);r,c=np.indices((3,4))
        np.testing.assert_allclose(projector(x,y,4,3)@(7+2*c-3*r).ravel(),7+2*x-3*y)
        with self.assertRaises(ValueError):projector(x-1,y,4,3)
    def test_rotated_heldout(self):
        rng=np.random.default_rng(42);h,w=38,48;cell=12;B=cell/2
        y,x=np.indices((h,w),dtype=float)
        truth=np.exp(-.32*((x-(w-1)/2)/(w/2))**2-.25*((y-(h-1)/2)/(h/2))**2+.05*(x/w))
        truth/=np.exp(np.mean(np.log(truth)))
        u=(B-1)/2-.25+x*B;v=(B-1)/2-.25+y*B
        centre=np.array([u.mean(),v.mean()])
        T=[];a=[]
        for i in range(24):
            ang=np.deg2rad(i*15);R=np.array([[np.cos(ang),-np.sin(ang)],[np.sin(ang),np.cos(ang)]])
            shift=rng.uniform(-3*B,3*B,2)
            H=np.eye(3);H[:2,:2]=R;H[:2,2]=centre-R@centre+shift;T.append(H)
            U,V=mapped(H,u.ravel(),v.ravel());sc=2000*np.exp(.10*np.sin(U/40)+.08*np.cos(V/30)+.07*np.cos((U+V)/20))
            a.append(sc.reshape(h,w)*truth*np.exp(.05*np.sin(i)))
        a=np.array(a,'f');T=np.stack(T);hold=np.array([3,8,13,18]);train=np.array([i for i in range(len(a)) if i not in hold])
        f=fit_plane(a,np.ones_like(a),T,(0,0),cell,train,hold,320,.2)
        ok=np.isfinite(f["gain"])
        err=np.log(f["gain"][ok]/truth[ok]);err-=np.median(err)
        self.assertLess(float(np.sqrt(np.mean(err**2))),.035)
        self.assertEqual(len(f["scores"]),len(hold))
        self.assertLess(np.median([q["flat_rms_pct"] for q in f["scores"]]),.5*np.median([q["unity_rms_pct"] for q in f["scores"]]))
        # Held-out exposure corruption may worsen scores but must not change fitted gains.
        b=a.copy();b[hold]*=1.5
        g=fit_plane(b,np.ones_like(a),T,(0,0),cell,train,hold,320,.2,repeat=False)
        np.testing.assert_allclose(g["gain"],f["gain"],equal_nan=True,atol=1.e-6)
    def test_bayer_geometry(self):
        shape=(52,72);a=np.zeros(shape,np.uint16)+1024;m=np.full(shape,1024,'f');mask=np.zeros(shape,'u1');noise=np.full(shape,5,'f')
        phases=[["R",1,1],["G1",0,1],["G2",1,0],["B",0,0]]
        for k,(_,y,x) in enumerate(phases):a[y::2,x::2]+=100*(k+1)
        info=dict(shape=list(shape),pattern="BGGR",phases=phases,white=[4095]*4,black=[1024]*4)
        sig,w,_=bin_frame(a,info,m,mask,12,noise)
        self.assertEqual(sig.shape,(4,4,6))
        for k in range(4):np.testing.assert_allclose(sig[k],100*(k+1))
        other=info.copy();other["shape"]=[99,99]
        with self.assertRaises(ValueError):check_sensor(info,other,"another camera")
    def test_variable_raw_levels(self):
        phases=[["R",0,0],["G1",0,1],["G2",1,0],["B",1,1]]
        a=dict(shape=[48,48],pattern="RGGB",phases=phases,white=[16383]*4,black=[1024]*4)
        b=dict(a,white=[15319]*4,black=[1025,1024,1024,1024])
        check_sensor(a,b,"matched dark")
        for changed in (dict(b,white=[4095]*4),dict(b,black=[1200]*4),dict(b,white=[0]*4)):
            with self.assertRaises(ValueError):check_sensor(a,changed,"bad levels")
        raw=np.full((48,48),15500,np.uint16);master=np.full(raw.shape,1024,'f')
        mask=np.zeros(raw.shape,'u1');noise=np.ones(raw.shape,'f')
        signal,_,_=bin_frame(raw,b,master,mask,12,noise)
        self.assertTrue(np.isnan(signal).all())
    def test_metadata(self):
        base=dict(Model="Other camera",ISO=400,ExposureTime=.01,FNumber=5.6,FocalLength=35,SerialNumber="one")
        self.assertTrue(check_metadata([base],[base])) # missing optional metadata warning
        for key,val in [("ISO",800),("ExposureTime",.02),("Model","Other"),("SerialNumber","two")]:
            x=base.copy();x[key]=val
            with self.assertRaises(ValueError):check_metadata([base],[x])
        x=base.copy();x["FocalLength"]=50
        with self.assertRaises(ValueError):check_metadata([base,x],[base])

if __name__=="__main__":unittest.main()

"""Actual OpenCV registration test (skipped if OpenCV is not installed)."""
import unittest
import numpy as np
try:import cv2 as cv
except ImportError:cv=None
from chae.register import register
from chae.core import mapped

@unittest.skipIf(cv is None,"OpenCV not installed")
class Registration(unittest.TestCase):
    def test_rotated_shifted_scene(self):
        rng=np.random.default_rng(42);h,w=420,580
        image=np.zeros((h,w),'u1')+60
        for i in range(450):
            x=int(rng.integers(10,w-10));y=int(rng.integers(10,h-10))
            cv.circle(image,(x,y),int(rng.integers(2,10)),int(rng.integers(30,250)),-1)
        image=cv.add(image,np.uint8(rng.integers(0,20,(h,w))))
        T=[];ims=[]
        for i in range(15):
            R=cv.getRotationMatrix2D((w/2,h/2),i*12-70,1.0);R[:,2]+=rng.uniform(-20,20,2)
            H=np.vstack([R,[0,0,1.]]);T.append(H)
            ims.append(cv.warpPerspective(image,np.linalg.inv(H),(w,h),borderValue=60))
        tests=np.array([2,7,12]);train=np.array([i for i in range(15) if i not in tests])
        actual,d=register(ims,[np.eye(3)]*len(ims),train,tests)
        self.assertEqual(sum(f["registered"] for f in d["frames"]),15)
        x=np.array([w*.25,w*.5,w*.75]);y=np.array([h*.25,h*.5,h*.75])
        for i in range(len(ims)):
            expected=np.linalg.inv(T[d["reference"]])@T[i]
            a,b=mapped(actual[i],x,y);u,v=mapped(expected,x,y)
            self.assertLess(float(np.max(np.hypot(a-u,b-v))),3.5)
if __name__=="__main__":unittest.main()

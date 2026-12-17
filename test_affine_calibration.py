from affine_calibration import calibrate
from fractions import Fraction as F
import unittest
from itertools import product

class Tests(unittest.TestCase):
    def test_interior(self):
        self.assertEqual(calibrate([(0,), (1,), (2,)], [1]),(F(1,3),)*3)
    def test_exposed(self):
        self.assertEqual(calibrate([(0,), (1,), (2,)], [0]),(1,0,0))
    def test_outside(self):
        self.assertIsNone(calibrate([(0,), (1,), (2,)], [3]))
        self.assertIsNone(calibrate([(1,1),(1,1)],[1,2]))
    def test_redundancy(self):
        self.assertEqual(calibrate([(1,2),(1,2),(2,4)],[1,2]),(F(1,2),F(1,2),0))
        self.assertEqual(calibrate([(),(),()],(),[10,-2,0]),(1,0,0))
    def test_budget(self):
        with self.assertRaises(RuntimeError):
            calibrate([(0,), (1,), (2,)], [0],max_faces=1)
    def test_reject(self):
        with self.assertRaises(TypeError):
            calibrate([(1.0,)], [1])
        with self.assertRaises(ValueError):
            calibrate([(1,)], [1,2])
        with self.assertRaises(ValueError):
            calibrate([], [])
    def test_oracle(self):
        # For three scalar points 0,1,2 parameterize by t=w2.
        # Every feasible w=(1-y+t,y-2t,t), max(0,y-1)<=t<=y/2.
        for prior in product([-1,0,1],repeat=3):
            for k in range(13):
                y=F(k,6)
                t=(prior[0]-2*prior[1]+prior[2]-1+3*y)/6
                t=max(0,y-1,min(t,y/2))
                self.assertEqual(calibrate([(0,),(1,),(2,)], [y], prior),
                                 (1-y+t,y-2*t,t))

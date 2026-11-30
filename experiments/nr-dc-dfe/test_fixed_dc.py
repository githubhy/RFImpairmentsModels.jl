import unittest, math, random
from fixed_dc import Tracker,round_shift_even,sat

class TestTracker(unittest.TestCase):
    def test_round_signed_ties(self):
        self.assertEqual([round_shift_even(n,1) for n in [-5,-3,-1,1,3,5]],[-2,-2,0,0,2,2])
        for n in range(-100,100):
            for k in range(0,6): self.assertEqual(round_shift_even(n,k),round(n/(1<<k)))
    def test_rails_and_state_width(self):
        self.assertEqual(sat(5000,12),2047);self.assertEqual(sat(-5000,12),-2048)
        t=Tracker(bits=10,frac=8,shift=4); rng=random.Random(7)
        for _ in range(4000):
            v=rng.randrange(-512,512); prior=t.state;e=t.tick(v)
            self.assertEqual(e,(v<<8)-prior)
            self.assertEqual(t.state,sat(prior+round_shift_even(e,4),18))
            self.assertTrue(-(1<<18)<=e<(1<<18))
        with self.assertRaises(ValueError):t.tick(512)
    def test_freeze_and_causality(self):
        t=Tracker(12,8,4);self.assertEqual(t.tick(32),32<<8)
        old=t.state;self.assertEqual(t.tick(-45,False),(-45<<8)-old);self.assertEqual(t.state,old)
    def test_step_and_deadband(self):
        for sign in [-1,1]:
            t=Tracker();target=32*sign
            for _ in range(20*(1<<t.shift)):t.tick(target)
            self.assertLessEqual(abs(t.state/(1<<t.frac)-target),2**(t.shift-t.frac-1))
    def test_linearized_step(self):
        t=Tracker(12,24,8); a=2**-t.shift; d=48
        for n in range(1,2049):
            t.tick(d); self.assertLessEqual(abs(t.state/(1<<t.frac)-d*(1-(1-a)**n)),2**(t.shift-t.frac-1)+1e-9)
    def test_state_validation(self):
        for args in [(1,16,12),(12,10,12),(12,16,0)]:
            with self.assertRaises(ValueError):Tracker(*args)
        with self.assertRaises(ValueError):Tracker(state=1<<40)
if __name__=='__main__':unittest.main()

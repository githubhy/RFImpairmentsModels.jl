import unittest
import numpy as np
from scipy import signal
import simulate as s
class TestSimulation(unittest.TestCase):
    def test_cfo_sign_and_phase(self):
        x=np.ones(100,complex);z=s.cfo(x,10,1000,3);self.assertAlmostEqual(np.angle(z[0]),2*np.pi*.03);np.testing.assert_allclose(z[1:]/z[:-1],np.exp(2j*np.pi*.01));np.testing.assert_allclose(s.cfo(x,0,1000,3),x)
    def test_iq_gain_identity_and_phase(self):
        np.testing.assert_allclose(s.iq_matrix(-np.inf,0),np.eye(2));np.testing.assert_allclose(s.iq_matrix(0,0),np.diag([.5,1.5]));x=np.array([1,1j]);np.testing.assert_allclose(s.iq(x,s.iq_matrix(-np.inf,.2)),x*np.exp(-.1j));m=s.iq_matrix();np.testing.assert_allclose(s.iq(s.iq(x,m),np.linalg.inv(m)),x,atol=1e-14)
    def test_pn_rapp(self):
        x=np.array([.1+.2j,.5-.1j]);np.testing.assert_allclose(s.pn(x,np.random.default_rng(1),0),x);v=np.sqrt(s.power(x))*10**(12/20);np.testing.assert_allclose(s.rapp(x),x/(1+(abs(x)/v)**6)**(1/6));self.assertTrue(np.all(abs(s.rapp(x))<=abs(x)))
    def test_dc_psd(self):
        d=.5*s.REF_LSB*(1+1j);x=np.full(4096,d);self.assertAlmostEqual(s.db(s.power(x)),-69.236899,places=5);self.assertAlmostEqual(s.db(s.power(x)/(s.FS/4096)),-114.008111,places=5)
        f,p=s.psd(x,s.FS);self.assertAlmostEqual(max(p),s.db(abs(d)**2/(1.5*s.FS/4096)),places=9)
    def test_quantization(self):
        np.testing.assert_allclose(s.qr(np.array([-2,-1,-.25,.25,1,2]),3),[-1,-1,-.25,.25,.75,.75]);self.assertEqual(s.qr(.125,3),0);self.assertEqual(s.qr(.375,3),.5)
    def test_decimation(self):
        s.validate_bw(20,s.FS/4);self.assertRaises(ValueError,s.validate_bw,100,s.FS/4);f,h=signal.freqz(s.fir(0),worN=16384,fs=s.FS);self.assertGreater(min(abs(h[f<9.35e6])),.999);self.assertLess(max(abs(h[f>=15.36e6])),1e-4)
    def test_clean_ofdm(self):
        for bw in s.BWS:
            base,m,vals,k,starts,f,off=s.stimulus(bw,0,1,ideal=True);y,rt,st,*_=s.process(base,m,f,bw,0,'DICR',off=off);self.assertLess(np.sqrt(s.power(s.demod(y,st,k,starts)-vals)/s.power(vals)),.005)
    def test_order_rotates_dc(self):
        for ppm in [-48,0,48]:
            bw=100;base,m,vals,k,starts,f,off=s.stimulus(bw,ppm,1,ideal=True);d=.02+.03j;y=base+d
            for o in ['DICR','IDCR','ICTR']:
                x,rt,st,*_=s.process(y,m,f,bw,0,o,off=off);self.assertLess(s.power(x[2*s.GUARD+s.TRAIN:2*s.GUARD+s.TRAIN+s.VALID]),1e-25)
            x,rt,st,*_=s.process(y,m,f,bw,0,'ICDR',off=off);v=x[2*s.GUARD+s.TRAIN:2*s.GUARD+s.TRAIN+s.VALID];self.assertGreater(s.power(v),.9*abs(d)**2) if ppm else self.assertLess(s.power(v),1e-25)
    def test_matched_iq_dc_commute(self):
        m=s.iq_matrix(-10,.2);x=np.array([1+2j,-1j]);d=.01-.02j;mi=np.linalg.inv(m);np.testing.assert_allclose(s.iq(x-d,mi),s.iq(x,mi)-s.iq(np.array([d]),mi))
    def test_tone_fit(self):
        f=168000;n=8192;t=np.arange(n)/s.FS;x=.02+.01j+.04j*np.exp(-2j*np.pi*f*t)+.02*np.exp(2j*np.pi*f*t);a,_,p=s.fit(x,s.FS,f);np.testing.assert_allclose(a,[.02+.01j,.04j,.02],atol=1e-13);self.assertAlmostEqual(p,s.power(x),places=13)
    def test_near_coincident_tones(self):
        for f in [0.,.01,1.]:
            n=8192;t=np.arange(n)/s.FS;x=.01+.02j+.005*np.exp(-2j*np.pi*f*t)
            a,ff,p=s.fit(x,s.FS,f)
            self.assertTrue(np.all(np.isfinite(a)));self.assertAlmostEqual(p,s.power(x),places=10)
    def test_causal_fir_alignment(self):
        rng=np.random.default_rng(22);x=rng.normal(size=4096)+1j*rng.normal(size=4096)
        for bits in [0,12]:
            h=s.fir(bits);delay=(len(h)-1)//2;self.assertEqual(delay%4,0)
            causal=signal.lfilter(h,[1],x)[::4];offline=signal.resample_poly(x,1,4,window=h)
            np.testing.assert_allclose(offline[:-delay//4],causal[delay//4:],atol=1e-12)
            self.assertAlmostEqual(float(signal.lfilter(h,[1],np.ones(2048))[-1]),float(sum(h)),places=12)
    def test_determinism(self):
        a=s.stimulus(20,48,123)[0];b=s.stimulus(20,48,123)[0];np.testing.assert_array_equal(a,b)
if __name__=='__main__':unittest.main(verbosity=2)

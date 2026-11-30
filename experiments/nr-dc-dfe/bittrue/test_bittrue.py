import unittest,random,json,hashlib
from fractions import Fraction
import numpy as np
from scipy import signal
from bittrue import *
from oracle import expected
from vectors import cases,build,pack,unpack,tick,cfg
from campaign import causal_tracker,downstream,aligned
from upstream import simulate as s

class Arithmetic(unittest.TestCase):
    def test_pinned_sources(self):
        for name,sha in [('fixed_dc.py','700b037c54b02a9008b103f305b05a683219ca06'),('simulate.py','fe0b032f41f00b9156188a8d51b9f662fedbf0d5'),('stress.py','6e4a4c4dac68da494fc4d5e41d7e0ecea106e616')]:
            data=(ROOT/'upstream'/name).read_bytes();self.assertEqual(hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest(),sha)
    def test_rne_signed_exhaustive(self):
        x=np.arange(-4096,4097,dtype=np.int64)
        for sh in range(0,15):
            y=np.array([round(Fraction(int(a),2**sh)) for a in x]);np.testing.assert_array_equal(rne_arr(x,sh),y)
            self.assertEqual([round_shift_even(int(a),sh) for a in x],y.tolist())
    def test_non_power_of_two_divisor(self):
        for d in [1,2,3,5,17,16384,2**48+37]:
            for x in [-2**70,-100,-9,-5,-3,-1,0,1,3,5,9,100,2**70]:self.assertEqual(div_even(x,d),round(Fraction(x,d)))
    def test_sat_after_round(self):
        x=np.array([-258,-257,-256,-255,-254,253,254,255,256],dtype=np.int64);q,n=narrow_arr(x,1,8)
        self.assertEqual(q.tolist(),[-128,-128,-128,-128,-127,126,127,127,127]);self.assertEqual(n,3)
        self.assertEqual([narrow(int(a),1,8)[0] for a in x],q.tolist())
    def test_config_invalid(self):
        for f in [lambda:Format(11),lambda:Format(12,3),lambda:Format(12,0,10,10),lambda:Format(shifts=(0,0,0,-1,0)),lambda:Stream(dec=2),lambda:Stream().tick(2048,0),lambda:Stream().tick(gain=0)]:
            with self.assertRaises(ValueError):f()
    def test_width_bounds(self):
        # Worst-case signed operand endpoints; conservative MAC widths must contain all corners.
        for b in [10,12,14]:
            for guard in [0,2]:
                fmt=Format(b,guard);w=fmt.w;ws=fmt.widths;A=2**(w-1)
                for coef,key in [(18,'cfo_sum'),(19,'iq_sum')]:
                    m=A*2**(coef-1)*2;self.assertLessEqual(m,2**(ws[key]-1)-1)
                self.assertLessEqual(A*int(abs(fir_rom()).sum()),2**(ws['fir_sum']-1)-1)
                self.assertLessEqual(2*A*2**(18-1)*16384,2**(ws['cal_t_sum']-1)-1)
                # ADC/state difference fits widened error, state addition needs extra bit.
                self.assertEqual(ws['dc_error'],b+fmt.dc_frac+1)
    def test_nco_axes_phase_wrap_and_ties(self):
        for phase,c in [(0,(65536,0)),(2**30,(0,65536)),(2**31,(-65536,0)),(3*2**30,(0,-65536)),(2**32,(65536,0))]:self.assertEqual(nco_scalar(phase),c)
        self.assertEqual(nco_scalar(2**32-32768),nco_scalar(0));self.assertEqual(nco_scalar(32768),nco_scalar(0));self.assertEqual(nco_scalar(98304),tuple(rom()[2]))
        for f in [-168000,0,168000]:
            word=fcw(f);self.assertLessEqual(abs(-word*FS/2**32-f),FS/2**33)
            for origin,step in [(0,1),(-96,4)]:np.testing.assert_array_equal(nco_arr(word,400,origin,step),np.array([nco_scalar(word*(origin+n*step)) for n in range(400)]))
    def test_coefficients_and_mem(self):
        np.testing.assert_array_equal(fir_rom(),np.rint(s.fir(0)*2**17).astype(np.int64));self.assertEqual(int(fir_rom().sum()),131066)
        self.assertTrue(np.array_equal(fir_rom(),fir_rom()[::-1]))
        for file,arr,w in [('fir193',fir_rom(),18),('nco_rom',rom(),18)]:
            lines=(ROOT/'vectors'/(file+'.mem')).read_text().splitlines();self.assertEqual(len(lines),len(arr))
            for a,v in zip(arr,lines):
                if file=='nco_rom':self.assertEqual(unpack(v,[('a',18,True),('b',18,True)]),dict(a=int(a[0]),b=int(a[1])))
                else:self.assertEqual(unpack(v,[('a',18,True)])['a'],int(a))
    def test_tracker_gate_deadband(self):
        for target in [-2048,-9,0,9,2047]:
            t=Tracker(12,16,5);old=t.state
            self.assertEqual(t.tick(target,False),(target<<16)-old);self.assertEqual(t.state,old)
            for _ in range(1000):t.tick(target)
            self.assertLessEqual(abs((target<<16)-t.state),1<<(5-1));self.assertEqual(t.tick(target,False),(target<<16)-t.state)

class Streaming(unittest.TestCase):
    def test_all_vectors_against_independent_oracle(self):
        for name,c,stim in cases():
            with self.subTest(name=name):
                m=build(c);actual=[m.tick(**v) for v in stim];o,t=expected(c,stim);self.assertEqual(actual,list(zip(o,t)))
    def test_reset_kills_pending_and_valid_bubble(self):
        m=Stream(dec=1,blank=0);m.tick(8,7,gate=False,word=123);m.tick(valid=False,word=-123);self.assertEqual(m.phase,123);self.assertEqual(m.n,1);m.tick(reset=True)
        for _ in range(LATENCY+1):self.assertIsNone(m.tick(valid=False)[0])
        self.assertEqual(m.phase,0);self.assertEqual(m.n,0)
    def test_gain_bank_recall_and_reset(self):
        for p in ['recall','reset']:
            m=Stream(Format(12,0,8,2),1,bank_policy=p,blank=2)
            for _ in range(100):m.tick(32,-8,gain_id=0)
            a=m.banks[0][0].state
            for _ in range(100):m.tick(64,32,gain_id=1,gain=32768)
            _,t=m.tick(32,-8,gate=False,gain_id=0)
            self.assertEqual(t['state_pre_i'],a if p=='recall' else 0);self.assertEqual(t['train'],0);self.assertEqual(t['suspect'],1)
    def test_impulse_decimation_timing(self):
        m=Stream(dec=4,blank=0);out=[]
        for n in range(210+LATENCY):
            o,t=m.tick(1024 if n==0 else 0,0,gate=False,valid=n<210)
            if o:out.append(o)
        self.assertEqual([r['n'] for r in out],list(range(0,210,4)))
        self.assertEqual(max(out,key=lambda r:abs(r['i']))['n'],96)
        self.assertEqual([r['cycle'] for r in out],[r['n']+16 for r in out]);self.assertEqual([r['signal_n'] for r in out],[r['n']-96 for r in out])
        self.assertEqual([r['i'] for r in out],[round(Fraction(1024*16*int(fir_rom()[r['n']]),2**17)) if r['n']<193 else 0 for r in out])
    def test_stream_full_packet_vs_fast_tracker(self):
        # Full upstream quiet training + validation + payload, positive/negative CFO, both rates.
        for bw,ppm in [(20,48),(100,-48)]:
            base,m,vals,k,starts,f,off=s.stimulus(bw,ppm,2701);fmt=Format();a=coefficients(m);word=fcw(f);dec=s.BWS[bw][1];adc=adc_codes(base+8*s.REF_LSB*(1+1j),12)
            d,_,_=causal_tracker(adc,fmt,s.GUARD,s.TRAIN);v,_,_,_=downstream(d,fmt,dec,a,word);stream=Stream(fmt,dec,a,blank=0);outs=[]
            for n,(i,q) in enumerate(adc):
                o,_=stream.tick(int(i),int(q),gate=s.GUARD<=n<s.GUARD+s.TRAIN,word=word)
                if o:outs.append((o['i'],o['q']))
            for _ in range(LATENCY):
                o,_=stream.tick(valid=False)
                if o:outs.append((o['i'],o['q']))
            np.testing.assert_array_equal(outs,v)
    def test_batch_fir_causal_alignment(self):
        rng=np.random.default_rng(17);adc=rng.integers(-256,256,(4096,2),dtype=np.int64);a=np.eye(2,dtype=np.int64)*65536
        out,delay,step,_,_=batch(adc,Format(),4,a,0,'NONE',0,16)
        # Centered reference only on aligned interior, input codes upscaled by 16.
        ref=signal.resample_poly(adc.astype(float)*16,1,4,axis=0,window=fir_rom()/2**17)
        np.testing.assert_array_equal(out[24:][24:-24],np.rint(ref[:len(out)-24][24:-24]).astype(np.int64));self.assertEqual(delay,96);self.assertEqual(step,4)
    def test_integer_tone_projection(self):
        n=32768;word=fcw(168000);a=np.eye(2,dtype=np.int64)*65536;adc=np.tile([32,-16],(n,1)).astype(np.int64)
        x,_,_,_,_=batch(adc,Format(),1,a,word,'ICTR',1024,16384)
        self.assertLessEqual(np.max(abs(x)),1)

if __name__=='__main__':unittest.main()

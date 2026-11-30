"""Gain ID transitions, stale-bank risk, and scaling/rail stress (synthetic)."""
import csv,json
import numpy as np
from bittrue import *
from upstream import simulate as s
from campaign import write

def transition():
    rows=[];summ=[];length=65000
    for dec in (1,4):
      for policy in ('recall','reset'):
        for drift in (0,4):
            m=Stream(Format(),dec,bank_policy=policy,blank=32);post=[];settled=[];max_wait=0
            for n in range(length):
                gid=int(20000<=n<40000);g=32768 if gid else 65536
                i,q=(96,48) if gid else (32+(drift if n>=40000 else 0),-16)
                gate=n<40000 or n>=45000
                o,t=m.tick(i,q,gain_id=gid,gain=g,gate=gate)
                if 41000<=n<45000:post.append(abs(complex(t['gain_i'],t['gain_q']))/16)
                if n>=64000:settled.append(abs(complex(t['gain_i'],t['gain_q']))/16)
                if n%100==0 or n in (19999,20001,20031,20032,39999,40001,40031,40032,44999,45001,64999):
                    rows.append(dict(dec=dec,policy=policy,drift=drift,n=n,us=n/FS*1e6,gain_id=gid,gate=int(gate),suspect=t['suspect'],state_i=t['state_pre_i']/65536,state_q=t['state_pre_q']/65536,resid_i=t['gain_i']/16,resid_q=t['gain_q']/16,output_valid=int(o is not None),output_suspect='' if not o else o['suspect']))
            summ.append(dict(dec=dec,policy=policy,drift=drift,frozen_return_rms_codes=float(np.sqrt(np.mean(np.array(post)**2))),retrained_rms_codes=float(np.sqrt(np.mean(np.array(settled)**2))),sat_components=sum(m.counts.values())))
    write(ROOT/'results'/'gain.csv',rows);write(ROOT/'results'/'gain_summary.csv',summ);return summ

def scale():
    rows=[];m0=s.iq_matrix();a=coefficients(m0);rng=np.random.default_rng(291126)
    # Same analog test samples per format, exact ADC rail accounting (RNE then saturation).
    z=(rng.normal(size=8192)+1j*rng.normal(size=8192))/np.sqrt(2)
    for rms in (.22,.65):
        analog=z*rms;raw=np.rint(np.column_stack((analog.real,analog.imag))*2048);adc=adc_codes(analog,12);adc_sat=int(np.count_nonzero(raw!=adc));qa=complex_float(adc,11)
        for gain in (65536,229376): # 1x and 3.5x
          for dec in (1,4):
            for name,fmt in [('baseline',Format()),('guard2',Format(guard=2)),('gain_shift2',Format(shifts=(0,2,0,0,0)))]:
                m=Stream(fmt,dec,a,blank=0);out=[]
                for i,q in adc:
                    o,_=m.tick(int(i),int(q),gate=False,gain=gain,word=fcw(168000));
                    if o:out.append((o['i'],o['q']))
                for _ in range(LATENCY):
                    o,_=m.tick(valid=False)
                    if o:out.append((o['i'],o['q']))
                v=complex_float(np.array(out,dtype=np.int64),fmt.f)
                ref=s.iq(qa*(gain/65536)/(2**sum(fmt.shifts)),np.linalg.inv(m0))*np.exp(-2j*np.pi*168000*np.arange(len(qa))/FS)
                if dec==4:ref=np.convolve(ref,s.fir(0))[:len(ref):4]
                rel=100*np.sqrt(s.power(v-ref)/s.power(ref))
                rows.append(dict(rms=rms,gain=gain/65536,dec=dec,format=name,word_bits=fmt.w,frac_bits=fmt.f,shift_db=-20*np.log10(2)*sum(fmt.shifts),adc_sat=adc_sat,sat_d=m.counts['D'],sat_g=m.counts['G'],sat_i=m.counts['I'],sat_c=m.counts['C'],sat_r=m.counts['R'],total_dfe_sat=sum(m.counts.values()),relative_error_pct=rel))
    write(ROOT/'results'/'scaling.csv',rows);return rows
if __name__=='__main__':
    a=transition();b=scale();print(json.dumps({'gain':a,'scaling':b},indent=2))

"""Pinned scenario replay; float metrics outside integer datapath."""
import argparse,csv,itertools,json,platform,time
import numpy as np
from scipy import signal
import scipy
from upstream import simulate as s
from upstream.fixed_dc import Tracker
from bittrue import *

def aligned(x,d,step,f):return complex_float(x[d//step:],f)
def summary(x,step,vals,k,starts,f):return s.metrics(x,s.FS/step,step,vals,k,starts,f)[0]
def errors(a,b,step,fmt):
    n=min(len(a),len(b));j=193//step+1;d=a[j:n-j]-b[j:n-j]
    rms=float(np.sqrt(np.mean(abs(d)**2)));peak=float(np.max(abs(d)));lsb=2.**-fmt.f
    return rms,peak,int(rms<=2*lsb+.00015 and peak<=6*lsb+.0005)
def downstream(x,fmt,dec,iqcoef,word):
    a,c=narrow_arr(x@iqcoef.T,CF,fmt.w);z,d=narrow_arr(rot_arr(a,nco_arr(word,len(a))),CF,fmt.w)
    if dec==4:
        y=np.column_stack([np.convolve(z[:,k],fir_rom())[:len(z):4] for k in (0,1)])
        y,e=narrow_arr(y,HF,fmt.w);return y,DELAY,4,c+d+e
    return z,0,1,c+d

def causal_tracker(adc,fmt,start,length):
    end=start+length;x=np.empty_like(adc);x[:start]=adc[:start]<<fmt.dc_frac;states=[]
    for k in (0,1):
        t=Tracker(fmt.bits,fmt.dc_frac,fmt.dc_shift)
        x[start:end,k]=[t.tick(int(v)) for v in adc[start:end,k]]
        x[end:,k]=(adc[end:,k]<<fmt.dc_frac)-t.state;states.append(t.state)
    d,clips=narrow_arr(x,fmt.dc_frac-4,fmt.w)
    return d,clips,states

def causal_float(adc,fmt,start,length,m,f,dec):
    x=complex_float(adc,fmt.bits-1);end=start+length;alpha=2.**-fmt.dc_shift
    est=signal.lfilter([alpha],[1,-(1-alpha)],x[start:end]);y=x.copy();y[start:end]-=np.r_[0j,est[:-1]];y[end:]-=est[-1]
    y=s.iq(y,np.linalg.inv(m))*np.exp(-2j*np.pi*f*np.arange(len(y))/s.FS)
    if dec==4:y=signal.lfilter(s.fir(0),[1.],y)[::4][24:]
    return y

def write(path,rows):
    with path.open('w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def run(quick=False):
    out=ROOT/'results';out.mkdir(exist_ok=True);rows=[];tracking=[];loaded=[];t=time.time()
    seeds=s.SEEDS[:1] if quick else s.SEEDS;ppms=[-48,0,48] if quick else [-48,-5,0,5,48]
    for bw,ppm,seed in itertools.product(s.BWS,ppms,seeds):
        base,m,vals,k,starts,f,off=s.stimulus(bw,ppm,seed);dec=s.BWS[bw][1];a=coefficients(m);word=fcw(f)
        orders=[o for o in s.ORDERS if bw==20 or o not in ('RDIC','DRIC','ICRD','ICRT')]
        for bits in [10,12,14]:
            fmt=Format(bits);adc0=adc_codes(base,bits);refs={}
            for o in orders:
                z,zd,zs,_,_=batch(adc0,fmt,dec,a,word,o,s.GUARD,s.TRAIN);refs[o]=aligned(z,zd,zs,fmt.f)
            for lev in [.5,8,32]:
                analog=s.add_dc(base,lev*s.REF_LSB*(1+1j));adc=adc_codes(analog,bits);qa=complex_float(adc,bits-1)
                for o in orders:
                    x,delay,step,counts,est=batch(adc,fmt,dec,a,word,o,s.GUARD,s.TRAIN)
                    y=aligned(x,delay,step,fmt.f);legacy,_,_,_,_=s.process(qa,m,f,bw,bits,o,off=off)
                    rms,peak,ok=errors(y,legacy,step,fmt);met=summary(y,step,vals,k,starts,f);lm=summary(legacy,step,vals,k,starts,f)
                    floating,_,_,_,_=s.process(analog,m,f,bw,0,o,off=off);fm=summary(floating,step,vals,k,starts,f)
                    z=refs[o];delta=s.demod(y,step,k,starts)-s.demod(z,step,k,starts);near=abs(k)<=8;v=(2*s.GUARD+s.TRAIN)//step
                    rows.append(dict(bw=bw,ppm=ppm,seed=seed,dc_lsb=lev,bits=bits,order=o,delay=delay,fcw=word,estimate_i=est[0],estimate_q=est[1],sat_components=sum(counts.values()),sat_d=counts.get('D',0),sat_i=counts.get('I',0),sat_c=counts.get('C',0),sat_r=counts.get('R',0),legacy_rms_diff=rms,legacy_peak_diff=peak,legacy_budget_pass=ok,legacy_cpe_evm_pct=lm['cpe_evm_pct'],float_cpe_evm_pct=fm['cpe_evm_pct'],float_tone_dbfs=fm['tone_dbfs'],incremental_evm_pct=100*np.sqrt(s.power(delta)/s.power(vals)),incremental_near_evm_pct=100*np.sqrt(s.power(delta[:,near])/s.power(vals[:,near])),paired_quiet_dbfs=s.db(s.power((y[:len(z)]-z)[v:v+s.VALID//step])),**met))
                d,cl,states=causal_tracker(adc,fmt,s.GUARD,s.TRAIN);x,delay,step,other=downstream(d,fmt,dec,a,word);y=aligned(x,delay,step,fmt.f)
                ideal=causal_float(adc,fmt,s.GUARD,s.TRAIN,m,f,dec);rms,peak,ok=errors(y,ideal,step,fmt)
                met=summary(y,step,vals,k,starts,f);fm=summary(ideal,step,vals,k,starts,f)
                tracking.append(dict(bw=bw,ppm=ppm,seed=seed,dc_lsb=lev,bits=bits,order='DGICR',sat_components=cl+other,state_i=states[0],state_q=states[1],float_rms_diff=rms,float_peak_diff=peak,float_budget_pass=ok,float_cpe_evm_pct=fm['cpe_evm_pct'],float_tone_dbfs=fm['tone_dbfs'],**met))
        print(f'{bw} MHz {ppm:+} ppm seed {seed}: {len(rows)} batch, {len(tracking)} tracking ({time.time()-t:.1f}s)',flush=True)
        # checkpoint completed groups for recovery
        write(out/'batch.csv',rows);write(out/'tracking.csv',tracking)
    for bw,ppm,load,seed in itertools.product(s.BWS,[-48,0,48],[False,True],seeds):
        base,m,vals,k,starts,f,off=s.stimulus(bw,ppm,seed,load);fmt=Format(12);adc=adc_codes(s.add_dc(base,8*s.REF_LSB*(1+1j)),12);dec=s.BWS[bw][1]
        for o in ['DICR','ICDR','ICTR']:
            x,delay,step,counts,est=batch(adc,fmt,dec,coefficients(m),fcw(f),o,off,s.TRAIN);y=aligned(x,delay,step,fmt.f);legacy,_,_,_,_=s.process(complex_float(adc,11),m,f,bw,12,o,'loaded',off)
            rms,peak,ok=errors(y,legacy,step,fmt);met=summary(y,step,vals,k,starts,f);lm=summary(legacy,step,vals,k,starts,f)
            loaded.append(dict(bw=bw,ppm=ppm,seed=seed,dc_loaded=int(load),order=o,bits=12,sat_components=sum(counts.values()),legacy_rms_diff=rms,legacy_peak_diff=peak,legacy_budget_pass=ok,legacy_cpe_evm_pct=lm['cpe_evm_pct'],**met))
    write(out/'loaded.csv',loaded)
    res=dict(batch_rows=len(rows),tracker_rows=len(tracking),loaded_rows=len(loaded),batch_budget_fail=sum(not r['legacy_budget_pass'] for r in rows),loaded_budget_fail=sum(not r['legacy_budget_pass'] for r in loaded),tracker_budget_fail=sum(not r['float_budget_pass'] for r in tracking),max_batch_rms=max(r['legacy_rms_diff'] for r in rows),max_batch_peak=max(r['legacy_peak_diff'] for r in rows),max_tracker_rms=max(r['float_rms_diff'] for r in tracking),max_tracker_peak=max(r['float_peak_diff'] for r in tracking),batch_sat=sum(r['sat_components'] for r in rows),tracking_sat=sum(r['sat_components'] for r in tracking),loaded_sat=sum(r['sat_components'] for r in loaded),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,quick=quick,elapsed_s=time.time()-t)
    (out/'summary.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--quick',action='store_true');run(p.parse_args().quick)

"""Reproducible receiver impairment experiment; all generated samples synthetic."""
import csv,json,itertools,argparse,time,platform
from pathlib import Path
from functools import lru_cache
import numpy as np
import scipy
from scipy import signal,fft
FS=122880000.; FC=3.5e9; N=4096; SCS=30000.; REF_LSB=2**-11
TRAIN=16384; VALID=8192; GUARD=1024; NS=7; RMS=.22; SNR=35.; G=-25.; PHI=np.deg2rad(3); LW=10.; BO=12.; P=3.
BWS={20:(51,4),100:(273,1)}; SEEDS=(2701,2702,2703)
ORDERS=['DICR','IDCR','ICDR','CDIR','CIDR','DCIR','RDIC','DRIC','ICRD','ICTR','ICRT','NONE']
def power(x): return float(np.mean(abs(x)**2))
def db(x): return float(10*np.log10(max(x,1e-30)))
def cfo(x,f,fs=FS,phi_samples=0): return x*np.exp(2j*np.pi*f/fs*(np.arange(len(x))+phi_samples))
def iq_matrix(g=G,phi=PHI):
    gl=0 if g==-np.inf else 10**(g/10); a,b=1-gl/2,1+gl/2; c,s=np.cos(phi/2),np.sin(phi/2)
    return np.array([[a*c,a*s],[-b*s,b*c]])
def iq(x,m): return m[0,0]*x.real+m[0,1]*x.imag+1j*(m[1,0]*x.real+m[1,1]*x.imag)
def pn(x,rng,var): return x*np.exp(1j*np.cumsum(rng.normal(0,np.sqrt(var),len(x))))
def rapp(x,bo=BO,p=P):
    if p<=0: raise ValueError('positive Rapp smoothness required')
    v=np.sqrt(power(x))*10**(bo/20)
    return x/(1+(abs(x)/v)**(2*p))**(1/(2*p)) if v else x.copy()
def add_dc(x,d): return x+d
def qr(x,b,a=1.):
    if not b:return x
    k=2**(b-1);return np.clip(np.rint(np.asarray(x)*k/a),-k,k-1)*a/k
def q(x,b,a=1.): return qr(np.real(x),b,a)+1j*qr(np.imag(x),b,a) if b else x
def validate_bw(bw,rate):
    if BWS[bw][0]*12*SCS/2+168e3>=rate/2: raise ValueError('occupied band plus CFO exceeds Nyquist')
@lru_cache(None)
def fir(b):
    h=signal.firwin(193,12e6,fs=FS,window=('kaiser',8));return qr(h,18) if b else h

def waveform(bw,seed,loaded=False):
    rng=np.random.default_rng(seed);nr,_=BWS[bw];k=np.arange(-nr*6,nr*6);k=k if loaded else k[k!=0]
    vals=((2*rng.integers(0,4,(NS,len(k)))-3)+1j*(2*rng.integers(0,4,(NS,len(k)))-3))/np.sqrt(10)
    grid=np.zeros((NS,N),complex);grid[:,k%N]=vals;ts=fft.ifft(grid,axis=1)*np.sqrt(N)
    cp=np.array([352]+[288]*(NS-1));wave=np.concatenate([np.r_[s[-c:],s] for s,c in zip(ts,cp)])
    scale=RMS/np.sqrt(power(wave));return wave*scale,vals*scale,k,np.r_[0,np.cumsum(N+cp[:-1])]+cp

def stimulus(bw,ppm,seed,loaded=False,ideal=False):
    w,vals,k,starts=waveform(bw,seed,loaded);off=3*GUARD+TRAIN+VALID
    x=np.zeros(off+len(w)+GUARD,complex);x[off:off+len(w)]=w if ideal else rapp(w)
    f=ppm*1e-6*FC;x=cfo(x,f)
    if not ideal:
        x=pn(x,np.random.default_rng(seed+100000),2*np.pi*LW/FS)
        r=np.random.default_rng(seed+200000);x+=(r.normal(size=len(x))+1j*r.normal(size=len(x)))*RMS*10**(-SNR/20)/np.sqrt(2)
    m=np.eye(2) if ideal else iq_matrix();return iq(x,m),m,vals,k,starts+off,f,off

@lru_cache(maxsize=128)
def basis(n,fs,f,kind):
    ff=np.array(([0] if f==0 else [0,-f,f]) if kind=='all' else [-f] if kind=='tone' else [0]);z=np.exp(2j*np.pi*np.arange(n)[:,None]*ff/fs)
    gram=z.conj().T@z
    # Near-coincident tones cannot be separately identified; avoid an unstable Gram inverse.
    # Preserve the original well-conditioned campaign arithmetic.
    inv=np.linalg.pinv(z,rcond=1e-10) if np.linalg.cond(gram)>1e10 else np.linalg.solve(gram,z.conj().T)
    return z,inv,ff

def fit(x,fs,f,kind='all'):
    z,inv,ff=basis(len(x),fs,f,kind);a=np.sum(inv*x[None,:],axis=1)
    return a,ff,power(np.sum(z*a,axis=1))

def process(y,m,f,bw,b,order,cal='quiet',off=0):
    dec=BWS[bw][1];step=1;rate=FS;x=y.copy();rot=False;est=0j;clips=0;work=b+4 if b else 0
    def quant(v):
        nonlocal clips
        if work:clips+=int(np.count_nonzero((v.real>1-2**(1-work))|(v.real<-1)|(v.imag>1-2**(1-work))|(v.imag<-1)))
        return q(v,work)
    for op in ('ICR' if order=='NONE' else order):
        if op=='R' and dec>1:
            validate_bw(bw,rate/dec);x=quant(signal.resample_poly(x,1,dec,window=fir(b)));rate/=dec;step*=dec
        elif op=='I':
            inv=np.linalg.inv(m);x=quant(iq(x,qr(inv,19,4.) if b else inv))
        elif op=='C':
            r=np.exp(-2j*np.pi*f*np.arange(len(x))/rate);x=quant(x*q(r,18,2.) if b else x*r);rot=True
        elif op in ('D','T'):
            start=(GUARD if cal=='quiet' else off)//step;length=TRAIN//step
            if op=='D':est=np.mean(x[start:start+length]);r=1
            else:
                ff=-f if rot else 0.;a,_,_=fit(x[start:start+length],rate,f,'tone' if rot else 'dc');est=a[0]*np.exp(-2j*np.pi*ff*start/rate);r=np.exp(2j*np.pi*ff*np.arange(len(x))/rate);r=q(r,18,2.) if b else r
            est=q(est,work+4 if work else 0);x=quant(x-est*r)
    return x,rate,step,est,clips

def demod(x,step,k,starts):
    n=N//step;ss=np.stack([x[s//step:s//step+n] for s in starts]);return fft.fft(ss,axis=1)[:,k%n]/np.sqrt(n)*np.sqrt(step)
def metrics(x,rate,step,vals,k,starts,f):
    v=(2*GUARD+TRAIN)//step;quiet=x[v:v+VALID//step];a,ff,coh=fit(quiet,rate,f);rx=demod(x,step,k,starts);evm=100*np.sqrt(power(rx-vals)/power(vals))
    phase=np.angle(np.sum(rx*np.conj(vals),axis=1));e=rx*np.exp(-1j*phase[:,None])-vals;near=abs(k)<=8
    return dict(tone_dbfs=db(coh),dc_dbfs=db(abs(a[0])**2),tone_power=coh,evm_pct=float(evm),cpe_evm_pct=float(100*np.sqrt(power(e)/power(vals))),near_evm_pct=float(100*np.sqrt(power(e[:,near])/power(vals[:,near])))),quiet,100*np.sqrt(np.mean(abs(e)**2,axis=0)/np.mean(abs(vals)**2,axis=0)),a,ff

def psd(x,fs):
    n=min(4096,len(x));w=signal.windows.hann(n,sym=False);z=fft.fftshift(fft.fft(x[:n]*w));return fft.fftshift(fft.fftfreq(n,1/fs)),10*np.log10(np.maximum(abs(z)**2/(fs*np.sum(w*w)),1e-30))

def run(out,quick=False):
    t=time.time();out.mkdir(exist_ok=True,parents=True);rows=[];traces={};controls=[];seeds=SEEDS[:1] if quick else SEEDS;ppms=[-48,0,48] if quick else [-48,-5,0,5,48]
    for bw,ppm,seed in itertools.product(BWS,ppms,seeds):
        base,m,vals,k,starts,f,off=stimulus(bw,ppm,seed)
        orders=[o for o in ORDERS if bw==20 or o not in ('RDIC','DRIC','ICRD','ICRT')]
        for b in [0,10,12,14]:
            # paired same-sample no-offset control (for all quiet campaign scenarios)
            refs={}
            for o in orders:
                z,rt,st,_,_=process(q(base,b),m,f,bw,b,o,off=off);refs[o]=(z,demod(z,st,k,starts))
            for lev in [.5,8,32]:
                analog=add_dc(base,lev*REF_LSB*(1+1j));y=q(analog,b);ac=int(np.count_nonzero((abs(analog.real)>=1)|(abs(analog.imag)>=1)))
                for o in orders:
                    x,rate,step,est,clips=process(y,m,f,bw,b,o,off=off);met,quiet,per,a,ff=metrics(x,rate,step,vals,k,starts,f)
                    zr,rr=refs[o];delta=demod(x,step,k,starts)-rr;near=abs(k)<=8;v=(2*GUARD+TRAIN)//step
                    row=dict(bw=bw,ppm=ppm,seed=seed,dc_lsb=lev,bits=b,order=o,cal='quiet',adc_clips=ac,dfe_clips=clips,estimate_i=float(est.real),estimate_q=float(est.imag),incremental_evm_pct=float(100*np.sqrt(power(delta)/power(vals))),incremental_near_evm_pct=float(100*np.sqrt(power(delta[:,near])/power(vals[:,near]))),paired_quiet_dbfs=db(power((x-zr)[v:v+VALID//step])),**met);rows.append(row)
                    if seed==SEEDS[0] and lev==32 and b==12 and ppm in [-48,0,48]:
                        fx,px=psd(quiet,rate);sel=abs(fx)<=600e3;ix=abs(k)<=16;traces[f'{bw}/{ppm}/{o}']=dict(f_khz=(fx[sel]/1e3).tolist(),psd=px[sel].tolist(),k=k[ix].tolist(),evm=per[ix].tolist(),coefficients=[[float(j),float(c.real),float(c.imag)] for j,c in zip(ff,a)])
        print(f'{bw} MHz {ppm:+} ppm seed {seed}: {len(rows)} rows ({time.time()-t:.1f}s)',flush=True)
    for bw,ppm,loaded,seed in itertools.product(BWS,[-48,0,48],[False,True],seeds):
        base,m,vals,k,starts,f,off=stimulus(bw,ppm,seed,loaded);y=q(add_dc(base,8*REF_LSB*(1+1j)),12)
        for o in ['DICR','ICDR','ICTR']:
            x,rate,step,est,clips=process(y,m,f,bw,12,o,'loaded',off);met,*_=metrics(x,rate,step,vals,k,starts,f);controls.append(dict(bw=bw,ppm=ppm,seed=seed,dc_loaded=loaded,order=o,estimate_i=float(est.real),estimate_q=float(est.imag),**met))
    for name,rs in [('campaign.csv',rows),('loaded_calibration.csv',controls)]:
        with (out/name).open('w',newline='') as fh:w=csv.DictWriter(fh,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
    (out/'traces.json').write_text(json.dumps(traces,allow_nan=False,separators=(',',':')))
    fx,h=signal.freqz(fir(0),worN=16384,fs=FS);pa=abs(h[fx<=9.35e6]);st=abs(h[fx>=15.36e6]);meta=dict(fs=FS,fc=FC,nfft=N,scs=SCS,train=TRAIN,valid=VALID,guard=GUARD,symbols=NS,rms=RMS,snr=SNR,iq_g=G,iq_phi_deg=3,linewidth=LW,backoff=BO,smoothness=P,seeds=list(seeds),numpy=np.__version__,scipy=scipy.__version__,python=platform.python_version(),rows=len(rows),loaded_rows=len(controls),elapsed_s=time.time()-t,filter_ripple_db=float(20*np.log10(max(pa)/min(pa))),filter_stopband_db=float(20*np.log10(max(st))),max_adc_clips=max(r['adc_clips'] for r in rows),max_dfe_clips=max(r['dfe_clips'] for r in rows))
    (out/'metadata.json').write_text(json.dumps(meta,indent=2));print(json.dumps(meta,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=Path(__file__).parent/'results');p.add_argument('--quick',action='store_true');a=p.parse_args();run(a.out,a.quick)

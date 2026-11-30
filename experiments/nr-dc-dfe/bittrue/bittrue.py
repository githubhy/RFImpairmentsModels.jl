"""Integer sample-domain DFE; offline float is restricted to configuration/stimulus.
Canonical streaming order D-G-I-C-R. Batch calibration adapter supports legacy orders.
No implicit wrap except NCO phase. Signed RNE then componentwise saturation.
"""
from dataclasses import dataclass, field
from collections import Counter, deque
from pathlib import Path
from functools import lru_cache
import numpy as np
from upstream.fixed_dc import Tracker, round_shift_even, sat

FS=122_880_000; PHASE_BITS=32; ADDR_BITS=16; CF=16; HF=17; GF=16
MASK=(1<<PHASE_BITS)-1; LATENCY=16; L=193; DELAY=96
ROOT=Path(__file__).parent

def check_signed(x,w):
    if int(x)!=x or not -(1<<(w-1))<=x<(1<<(w-1)):
        raise ValueError(f'{x} outside signed {w} bits')
    return int(x)

def div_even(x,d):
    """Signed exact nearest-even division by positive arbitrary integer."""
    if d<=0: raise ValueError('positive denominator required')
    q,r=divmod(int(x),int(d)); return q+int(2*r>d or (2*r==d and q&1))

def q_int(a,w,f):
    """Offline float-to-code conversion; not part of integer sample processing."""
    a=np.asarray(a)
    if not np.all(np.isfinite(a)): raise ValueError('nonfinite coefficient or stimulus')
    return np.clip(np.rint(a*(1<<f)),-(1<<(w-1)),(1<<(w-1))-1).astype(np.int64)

def adc_codes(x,b): return q_int(np.column_stack((x.real,x.imag)),b,b-1)

def complex_float(x,f): return (x[:,0]+1j*x[:,1])/(1<<f)

def fcw(f_hz):
    v=int(round(-float(f_hz)*(1<<32)/FS))
    return check_signed(v,32)

@lru_cache(None)
def rom():
    a=np.load(ROOT/'vectors'/'nco_rom.npy',allow_pickle=False)
    assert a.shape==(1<<ADDR_BITS,2) and a.dtype==np.int64
    a.flags.writeable=False
    return a

@lru_cache(None)
def fir_rom():
    a=np.load(ROOT/'vectors'/'fir193.npy',allow_pickle=False)
    assert a.shape==(L,) and a.dtype==np.int64
    a.flags.writeable=False
    return a

def nco_scalar(phase):
    a=round_shift_even(int(phase)&MASK,PHASE_BITS-ADDR_BITS)&((1<<ADDR_BITS)-1)
    return tuple(map(int,rom()[a]))

def rne_arr(x,s):
    x=np.asarray(x,dtype=np.int64)
    if s<0: return x<<(-s)
    if s==0:return x
    q=x>>s;r=x&((1<<s)-1);h=1<<(s-1)
    return q+((r>h)|((r==h)&((q&1)!=0)))

def narrow(x,s,w):
    y=round_shift_even(int(x),s) if s>=0 else int(x)<<(-s)
    z=sat(y,w);return z,int(z!=y)

def narrow_arr(x,s,w):
    y=rne_arr(x,s);z=np.clip(y,-(1<<(w-1)),(1<<(w-1))-1)
    return z,int(np.count_nonzero(z!=y))

def mac_rot(x,c):
    i,q=map(int,x);a,b=map(int,c)
    return (i*a-q*b,i*b+q*a)

def rot_arr(x,c):
    i,q=x.T;a,b=c.T
    return np.column_stack((i*a-q*b,i*b+q*a))

def nco_arr(word,n,origin=0,step=1):
    # Restrict length to prevent int64 wrap in the calculation of absolute phase.
    if n<0 or n>1_000_000 or abs(origin)>1_000_000 or step not in (1,4):raise ValueError('batch length/origin')
    word=check_signed(word,32)
    phase=(word*(origin+np.arange(n,dtype=np.int64)*step))&MASK
    addr=rne_arr(phase,PHASE_BITS-ADDR_BITS)&((1<<ADDR_BITS)-1)
    return rom()[addr]

@dataclass(frozen=True)
class Format:
    bits:int=12
    guard:int=0  # additional integer headroom, not extra fractional precision
    dc_frac:int=16
    dc_shift:int=12
    shifts:tuple=(0,0,0,0,0) # D,G,I,C,R; right shifts are intentional gain changes
    def __post_init__(self):
        if self.bits not in (10,12,14) or not 0<=self.guard<=2:raise ValueError('supported ADC/guard')
        if not 1<=self.dc_shift<self.dc_frac<=20:raise ValueError('DC shift/frac')
        if len(self.shifts)!=5 or any(type(v)!=int or not 0<=v<=4 for v in self.shifts):raise ValueError('stage right shifts 0..4')
    @property
    def w(self):return self.bits+4+self.guard
    @property
    def f(self):return self.bits+3
    @property
    def widths(self):
        w=self.w; b=self.bits; f=self.dc_frac
        return dict(adc=b,dc_state=b+f,dc_error=b+f+1,dc_add=b+f+1,gain_product=w+19,iq_product=w+19,iq_sum=w+20,cfo_product=w+18,cfo_sum=w+19,fir_product=w+18,fir_sum=w+18+8,interstage=w,interstage_fraction=self.f,phase=32,phase_address=16,cal_dc_est=w+4,cal_t_product=w+18,cal_t_mac=w+19,cal_t_sum=w+19+14,cal_t_est_product=w+4+18,cal_t_est_mac=w+4+19,cal_t_sub=w+4+20)

def coefficients(m): return q_int(np.linalg.inv(m),19,CF)

def matrix_checked(a):
    a=np.asarray(a)
    if a.shape!=(2,2):raise ValueError('IQ matrix shape')
    return np.array([[check_signed(v,19) for v in r] for r in a],dtype=np.int64)

@dataclass
class Stream:
    """One accepted input sample per clock, no backpressure, no stalls in output registers.
    Gain ID selects DC state bank. First/recalled banks may be cold; use gate training.
    reset wins over valid; invalid clocks do not consume controls or phase. A transition
    marks exactly blank accepted samples (including transition) as suspect, propagated
    through the FIR footprint. valid and suspect are independent.
    """
    fmt:Format=field(default_factory=Format)
    dec:int=4
    iqcoef:object=field(default_factory=lambda:np.eye(2,dtype=np.int64)*(1<<CF))
    bank_policy:str='recall'
    blank:int=8
    def __post_init__(self):
        if self.dec not in (1,4) or self.bank_policy not in ('recall','reset') or not 0<=self.blank<=65535:raise ValueError('configuration')
        self.iqcoef=matrix_checked(self.iqcoef)
        self.h=tuple(map(int,fir_rom())) if self.dec==4 else (1<<HF,)
        self.cycle=0;self._clear()
    def _clear(self):
        self.banks={};self.gid=None;self.gain=None;self.remaining=0;self.n=0;self.phase=0
        self.hist=deque([(0,0)]*len(self.h),maxlen=len(self.h));self.bad=deque([False]*len(self.h),maxlen=len(self.h))
        self.pending={};self.counts=Counter()
    def _q(self,key,x,s):
        a,b=narrow(x[0],s,self.fmt.w);c,d=narrow(x[1],s,self.fmt.w)
        self.counts[key]+=b+d;return (a,c),b+d
    def tick(self,i=0,q=0,*,valid=True,reset=False,gate=True,gain_id=0,gain=1<<GF,word=0):
        cyc=self.cycle;self.cycle+=1
        if reset:self._clear();return None,None
        out=self.pending.pop(cyc,None)
        if not valid:return out,None
        b=self.fmt.bits;w=self.fmt.w;ds,gs,ins,cs,rs=self.fmt.shifts
        i=check_signed(i,b);q=check_signed(q,b);gain=check_signed(gain,19);word=check_signed(word,32)
        if not 0<=gain_id<4 or gain<=0:raise ValueError('gain ID 0..3; gain positive')
        change=gain_id!=self.gid or gain!=self.gain
        if gain_id!=self.gid and (gain_id not in self.banks or self.bank_policy=='reset'):
            self.banks[gain_id]=[Tracker(b,self.fmt.dc_frac,self.fmt.dc_shift) for _ in range(2)]
        if change:self.remaining=self.blank
        self.gid=gain_id;self.gain=gain
        suspect=self.remaining>0;self.remaining=max(0,self.remaining-1)
        tr=self.banks[gain_id];states_pre=tuple(t.state for t in tr)
        e=tuple(t.tick(x,bool(gate and not suspect)) for t,x in zip(tr,(i,q)))
        d,sd=self._q('D',e,self.fmt.dc_frac-4+ds)
        g,sg=self._q('G',(d[0]*gain,d[1]*gain),GF+gs)
        a=self.iqcoef;z,si=self._q('I',tuple(int(a[k,0])*g[0]+int(a[k,1])*g[1] for k in (0,1)),CF+ins)
        phase=self.phase;c=nco_scalar(phase);y,sc=self._q('C',mac_rot(z,c),CF+cs);self.phase=(phase+word)&MASK
        self.hist.appendleft(y);self.bad.appendleft(suspect)
        n=self.n;self.n+=1;emit=n%self.dec==0; acc=None; sr=0
        if emit:
            acc=tuple(sum(h*x[k] for h,x in zip(self.h,self.hist)) for k in (0,1))
            r,sr=self._q('R',acc,HF+rs)
            result=dict(cycle=cyc+LATENCY,input_cycle=cyc,n=n,signal_n=n-(DELAY if self.dec==4 else 0),i=r[0],q=r[1],suspect=int(any(self.bad)),startup=int(n<len(self.h)-1))
            self.pending[cyc+LATENCY]=result
        trace=dict(n=n,phase=phase,cos=c[0],sin=c[1],state_pre_i=states_pre[0],state_pre_q=states_pre[1],state_i=tr[0].state,state_q=tr[1].state,error_i=e[0],error_q=e[1],dc_i=d[0],dc_q=d[1],gain_i=g[0],gain_q=g[1],iq_i=z[0],iq_q=z[1],cfo_i=y[0],cfo_q=y[1],sat_d=sd,sat_g=sg,sat_i=si,sat_c=sc,sat_r=sr,train=int(bool(gate and not suspect)),suspect=int(suspect),emit=int(emit),fir_acc_i=None if acc is None else acc[0],fir_acc_q=None if acc is None else acc[1])
        return out,trace


def batch(adc,fmt,dec,iqcoef,word,order,train_start,train_len):
    """Calibration-and-replay adapter. D/T estimates use a whole training block;
    deliberately NOT the online gated tracker. Causal FIR only; time coordinate is
    sample index minus group delay. All calculations after ingress are integers.
    Returns unaligned physical output and delay in original sample units.
    """
    x=np.asarray(adc)
    if x.dtype!=np.int64 or x.ndim!=2 or x.shape[1]!=2 or not len(x) or len(x)>1_000_000:raise ValueError('ADC array')
    if np.any(x<-(1<<(fmt.bits-1))) or np.any(x>=(1<<(fmt.bits-1))):raise ValueError('ADC range')
    if dec not in (1,4) or order not in ('DICR','IDCR','ICDR','CDIR','CIDR','DCIR','RDIC','DRIC','ICRD','ICTR','ICRT','NONE'):raise ValueError('order')
    if not 0<train_len<=16384:raise ValueError('train length')
    # Legacy comparisons have unity gain. Optional G scale applied at ingress.
    x=x<<4;w=fmt.w;ds,gs,ins,cs,rs=fmt.shifts;counts=Counter();step=1;delay=0;rot=False;est=(0,0)
    x,counts['G']=narrow_arr(x,gs,w);a=matrix_checked(iqcoef)
    for op in ('ICR' if order=='NONE' else order):
        if op=='I':x,counts['I']=narrow_arr(x@a.T,CF+ins,w)
        elif op=='C':
            x,counts['C']=narrow_arr(rot_arr(x,nco_arr(word,len(x),-delay,step)),CF+cs,w);rot=True
        elif op=='R':
            if dec>1:
                h=fir_rom();p=np.column_stack([np.convolve(x[:,k],h)[:len(x):dec] for k in (0,1)])
                x,counts['R']=narrow_arr(p,HF+rs,w);step=dec;delay=DELAY
            else:x,counts['R']=narrow_arr(x,rs,w)
        elif op in 'DT':
            if (train_start+delay)%step or train_len%step:raise ValueError('training alignment')
            j=(train_start+delay)//step;t=x[j:j+train_len//step]
            if len(t)!=train_len//step:raise ValueError('training beyond end')
            if op=='T' and rot:
                r=nco_arr(word,len(x),-delay,step);rt=r[j:j+len(t)].copy();rt[:,1]*=-1
                num=rot_arr(t,rt).sum(axis=0);den=int(np.sum(rt*rt))
                est=tuple(sat(div_even(int(v)*(1<<(CF+4)),den),w+4) for v in num)
                p=rot_arr(np.broadcast_to(np.array(est,dtype=np.int64),x.shape),r)
                x,counts['D']=narrow_arr((x<<(CF+4))-p,CF+4+ds,w)
            else:
                est=tuple(sat(div_even(int(v)<<4,len(t)),w+4) for v in t.sum(axis=0))
                x,counts['D']=narrow_arr((x<<4)-np.array(est,dtype=np.int64),4+ds,w)
    return x,delay,step,dict(counts),est

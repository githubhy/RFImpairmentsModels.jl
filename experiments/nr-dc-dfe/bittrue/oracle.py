"""Independent, deliberately simple exact-rational scoreboard for streaming vectors.
No imports of DFE arithmetic functions or the reviewed Tracker. Only ROM words shared.
"""
from fractions import Fraction
from pathlib import Path
import numpy as np
ROOT=Path(__file__).parent

def rnd(x,d):return round(Fraction(int(x),int(d)))
def bound(x,w):return min(max(int(x),-2**(w-1)),2**(w-1)-1)

def expected(config,stim):
    b=config['bits'];frac=config['dc_frac'];k=config['dc_shift'];w=b+4+config['guard'];sh=config['shifts'];m=config['iqcoef'];dec=config['dec'];blank=config['blank'];policy=config['bank_policy'];lat=16
    rom=np.load(ROOT/'vectors/nco_rom.npy').tolist();h=np.load(ROOT/'vectors/fir193.npy').tolist() if dec==4 else [2**17]
    banks={};last=None;phase=0;count=0;xs=[];flags=[];pending={};rem=0;outputs=[];traces=[]
    for cycle,v in enumerate(stim):
        if v['reset']:
            banks={};last=None;phase=0;count=0;xs=[];flags=[];pending={};rem=0;outputs.append(None);traces.append(None);continue
        outputs.append(pending.pop(cycle,None))
        if not v['valid']:traces.append(None);continue
        gid=v['gain_id'];gain=v['gain'];previous=last
        if gid not in banks or (policy=='reset' and (last is None or last[0]!=gid)):banks[gid]=[0,0]
        if last!=(gid,gain):rem=blank
        last=(gid,gain);bad=rem>0;rem=max(0,rem-1);train=v['gate'] and not bad
        pre=banks[gid].copy();e=[v[key]*2**frac-pre[j] for j,key in enumerate(('i','q'))]
        if train:banks[gid]=[bound(pre[j]+rnd(e[j],2**k),b+frac) for j in range(2)]
        def quant(a,exponent):
            raw=[round(Fraction(int(v),1)*Fraction(2)**(-exponent)) for v in a];z=[bound(t,w) for t in raw];return z,sum(i!=j for i,j in zip(raw,z))
        d,sd=quant(e,frac-4+sh[0]);g,sg=quant([v*gain for v in d],16+sh[1]);a,si=quant([sum(m[i][j]*g[j] for j in range(2)) for i in range(2)],16+sh[2]);addr=rnd(phase,2**16)%2**16;c=rom[addr]
        y,sc=quant([a[0]*c[0]-a[1]*c[1],a[1]*c[0]+a[0]*c[1]],16+sh[3]);ph=phase;phase=(phase+v['word'])%2**32
        xs.append(y);flags.append(bad);n=count;count+=1;emit=n%dec==0;acc=None;sr=0
        if emit:
            acc=[sum(h[j]*xs[-1-j][k] for j in range(min(len(xs),len(h)))) for k in range(2)];r,sr=quant(acc,17+sh[4]);pending[cycle+lat]=dict(cycle=cycle+lat,input_cycle=cycle,n=n,signal_n=n-(96 if dec==4 else 0),i=r[0],q=r[1],suspect=int(any(flags[-len(h):])),startup=int(n<len(h)-1))
        traces.append(dict(n=n,phase=ph,cos=c[0],sin=c[1],state_pre_i=pre[0],state_pre_q=pre[1],state_i=banks[gid][0],state_q=banks[gid][1],error_i=e[0],error_q=e[1],dc_i=d[0],dc_q=d[1],gain_i=g[0],gain_q=g[1],iq_i=a[0],iq_q=a[1],cfo_i=y[0],cfo_q=y[1],sat_d=sd,sat_g=sg,sat_i=si,sat_c=sc,sat_r=sr,train=int(train),suspect=int(bad),emit=int(emit),fir_acc_i=None if acc is None else acc[0],fir_acc_q=None if acc is None else acc[1]))
    return outputs,traces

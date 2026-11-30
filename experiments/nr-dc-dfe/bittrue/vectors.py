"""Create cycle-indexed stimuli, expected outputs, debug traces, packed RTL memory words."""
import csv,json,random
from pathlib import Path
import numpy as np
from bittrue import *
from oracle import expected
from upstream import simulate as s

def cfg(bits=12,guard=0,dec=4,shifts=(0,0,0,0,0),policy='recall',blank=8,k=12,df=16,extreme=False):
    a=coefficients(s.iq_matrix()) if not extreme else np.array([[262143,-262144],[262143,262143]])
    return dict(bits=bits,guard=guard,dc_frac=df,dc_shift=k,shifts=list(shifts),dec=dec,iqcoef=a.tolist(),bank_policy=policy,blank=blank)
def build(c):
    return Stream(Format(c['bits'],c['guard'],c['dc_frac'],c['dc_shift'],tuple(c['shifts'])),c['dec'],c['iqcoef'],c['bank_policy'],c['blank'])
def tick(i=0,q=0,valid=1,reset=0,gate=1,gain_id=0,gain=65536,word=0):
    return dict(i=i,q=q,valid=valid,reset=reset,gate=gate,gain_id=gain_id,gain=gain,word=word)

def cases():
    rng=random.Random(291126)
    for bits,dec,policy,guard in [(10,4,'recall',0),(12,4,'recall',0),(14,1,'reset',2),(12,1,'recall',0)]:
        c=cfg(bits,guard,dec,policy=policy,k=5,df=12);stim=[];rail=2**(bits-1)
        for n in range(870):
            gid=0 if n<250 or n>=650 else 1;gain=65536 if gid==0 else 32768
            # Offset per gain, real data + invalid clocks, mid-flight resets, retune without phase reset.
            i,q=(17,-9) if gid==0 else (59,23)
            if n%41==0:i,q=-rail,rail-1
            elif n%7==0:i+=rng.randrange(-rail//3,rail//3);q+=rng.randrange(-rail//3,rail//3)
            if n in (290,291):gain=131072
            stim.append(tick(i,q,valid=int(n%13!=5),reset=int(n in (0,480)),gate=int(n<190 or 250<=n<390 or 480<=n<580),gain_id=gid,gain=gain,word=fcw(168000 if n<420 else -168000)))
        stim.extend(tick(valid=0) for _ in range(16));yield f'b{bits}_d{dec}_{policy}',c,stim
    # All rails + large IQ gains and non-unity interstage shifts; exact positive/negative tie cases.
    c=cfg(12,0,1,(0,0,0,0,1),blank=0,k=1,df=2,extreme=True)
    stim=[tick(reset=1)]+[tick(i,q,gate=int(n<6),gain=262143,word=1073741824) for n,(i,q) in enumerate([(-2048,-2048),(2047,2047),(2047,-2048),(-2048,2047),(0,1),(1,0),(-1,-1),(1,1)]*8)]+[tick(valid=0) for _ in range(16)]
    yield 'rails_saturation',c,stim
    c=cfg(12,2,4,(1,2,1,0,1),blank=0,k=3,df=12)
    stim=[tick(reset=1)]+[tick(rng.randrange(-2048,2048),rng.randrange(-2048,2048),gate=int(n%5==0),gain=98304,word=fcw(168000)) for n in range(500)]+[tick(valid=0) for _ in range(16)]
    yield 'scale_headroom',c,stim
    # Exact impulse timing including prehistory, phase = 0, unity IQ.
    c=cfg(12,0,4,blank=0);c['iqcoef']=[[65536,0],[0,65536]]
    stim=[tick(1024,0,gate=0)]+[tick(gate=0) for _ in range(208)]+[tick(valid=0) for _ in range(16)]
    yield 'impulse',c,stim

def pack(row,fields):
    v=0;total=0
    for key,w,signed in fields:
        a=int(row[key]);lo=-(1<<(w-1)) if signed else 0;hi=(1<<(w-1)) if signed else (1<<w)
        if not lo<=a<hi:raise ValueError((key,w,a))
        v=(v<<w)|(a&((1<<w)-1));total+=w
    return f'{v:0{(total+3)//4}x}'
def unpack(line,fields):
    v=int(line,16);d={}
    for key,w,signed in reversed(fields):
        n=v&((1<<w)-1);v>>=w;d[key]=n-(1<<w) if signed and n>>(w-1) else n
    assert v==0;return d

def writecsv(p,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r));
    with p.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)

def generate():
    root=ROOT/'vectors';manifest=[]
    for name,c,stim in cases():
        p=root/name;p.mkdir(exist_ok=True);m=build(c);outs=[];tr=[]
        for v in stim:
            o,t=m.tick(**v);outs.append(o);tr.append(t)
        eo,et=expected(c,stim);assert outs==eo and tr==et,name
        fmt=m.fmt;w=fmt.w
        inf=[('reset',1,False),('valid',1,False),('gate',1,False),('gain_id',2,False),('gain',19,True),('word',32,True),('i',fmt.bits,True),('q',fmt.bits,True)]
        outf=[('valid',1,False),('suspect',1,False),('startup',1,False),('n',32,False),('signal_n',32,True),('i',w,True),('q',w,True)]
        iv=[];ov=[];debug=[];outputrows=[];sats=0
        for cyc,(v,o,t) in enumerate(zip(stim,outs,tr)):
            row=dict(valid=0,suspect=0,startup=0,n=0,signal_n=0,i=0,q=0) if o is None else dict(valid=1,**{k:o[k] for k,_,_ in outf if k!='valid'})
            a=pack(v,inf);b=pack(row,outf);assert unpack(a,inf)==v and unpack(b,outf)==row;iv.append(a);ov.append(b);outputrows.append(dict(cycle=cyc,**row,input_cycle='' if o is None else o['input_cycle']))
            debug.append(dict(cycle=cyc,accepted=int(t is not None),**(t or {})));sats+=sum(t[k] for k in ('sat_d','sat_g','sat_i','sat_c','sat_r')) if t else 0
        writecsv(p/'stimulus.csv',[dict(cycle=i,**v) for i,v in enumerate(stim)]);writecsv(p/'expected.csv',outputrows);writecsv(p/'trace.csv',debug)
        (p/'input.mem').write_text('\n'.join(iv)+'\n');(p/'expected.mem').write_text('\n'.join(ov)+'\n')
        iq_mem=[f'{int(v)&((1<<19)-1):05x}' for row in c['iqcoef'] for v in row];(p/'iq.mem').write_text('\n'.join(iq_mem)+'\n')
        meta=dict(name=name,config=c,formats=fmt.widths,latency=16,msb_to_lsb_input=inf,msb_to_lsb_expected=outf,input_width=sum(x[1] for x in inf),output_width=sum(x[1] for x in outf),cycles=len(stim),accepted=sum(t is not None for t in tr),outputs=sum(o is not None for o in outs),saturation_components=sats,independent_oracle_equal=True)
        (p/'config.json').write_text(json.dumps(meta,indent=2));manifest.append(meta)
    (root/'manifest.json').write_text(json.dumps(manifest,indent=2));print(json.dumps([{k:r[k] for k in ('name','cycles','accepted','outputs','saturation_components','independent_oracle_equal')} for r in manifest],indent=2))
if __name__=='__main__':generate()

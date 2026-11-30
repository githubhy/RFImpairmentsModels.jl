"""Offline coefficient synthesis only. Exact ROM words are shipped as artifacts."""
from pathlib import Path
import numpy as np
from upstream import simulate as s
from bittrue import q_int, ADDR_BITS, CF, HF
p=Path(__file__).parent/'vectors';p.mkdir(exist_ok=True)
a=2*np.pi*np.arange(1<<ADDR_BITS)/(1<<ADDR_BITS)
r=q_int(np.column_stack((np.cos(a),np.sin(a))),18,CF)
# cardinal points explicitly exact
r[[0,16384,32768,49152]]=[[65536,0],[0,65536],[-65536,0],[0,-65536]]
h=q_int(s.fir(0),18,HF)
for name,x,w in [('nco_rom',r,18),('fir193',h,18)]:
    np.save(p/(name+'.npy'),x,allow_pickle=False)
    with (p/(name+'.mem')).open('w') as fh:
        for row in x:
            # NCO packed {cos[17:0],sin[17:0]}; FIR single 18-bit two's complement.
            if np.ndim(row):v=(int(row[0])&((1<<w)-1))<<w | (int(row[1])&((1<<w)-1));digits=9
            else:v=int(row)&((1<<w)-1);digits=5
            fh.write(f'{v:0{digits}x}\n')
print('FIR sum',int(h.sum()),'L1',int(abs(h).sum()),'max',int(abs(h).max()))

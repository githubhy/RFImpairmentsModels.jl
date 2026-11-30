"""Causal integer-exact tracking of quiet calibration, drift step and gated payload."""
import csv, json, math
from pathlib import Path
import numpy as np
from fixed_dc import Tracker
from simulate import FS
root=Path(__file__).parent/'results'
# Independent scalar-code stimulus, not an NR BLER or captured ADC stream.
# Gate 0: quiet, 1: active payload; an offset step during payload remains until next quiet window.
N=196608
rows=[];summary=[]
for k in (8,10,12):
    rng=np.random.default_rng(2711)
    t=Tracker(bits=12,frac=16,shift=k)
    estimates=[];res=[]
    # 0..32767 quiet +8; 32768..98303 active; step at 65536; then quiet +12
    for n in range(N):
        target=8 if n<65536 else 12
        gate=n<32768 or n>=98304
        noise=float(rng.normal(0,1.0))
        payload=0 if gate else float(rng.normal(0,220.))
        code=int(np.clip(round(target+noise+payload),-2048,2047))
        residual=t.tick(code,gate)/(1<<t.frac)
        estimate=t.state/(1<<t.frac);estimates.append(estimate);res.append(residual)
        if n%512==0 or n in (32767,65535,65536,98303,98304,N-1):rows.append(dict(shift=k,sample=n,time_us=n/FS*1e6,dc=target,estimate=estimate,gate=int(gate)))
    est=np.asarray(estimates);summary.append(dict(shift=k,tau_us=-1/(FS*math.log1p(-2**-k))*1e6,pre_step_mean=float(np.mean(est[32768:65536])),frozen_post_step_error=float(12-np.mean(est[65536:98304])),settled_mean_error=float(np.mean(est[-16384:]-12)),settled_rms_error=float(np.sqrt(np.mean((est[-16384:]-12)**2))),deadband_bound_lsb=2**(k-16-1)))
with (root/'tracking.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(root/'tracking_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))

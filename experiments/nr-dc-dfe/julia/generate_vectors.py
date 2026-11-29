"""Deterministic Python oracle vectors for the Julia compatibility regression."""
import sys,csv
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import simulate as s
x=np.array([0.,.125+.25j,-.3+.4j,.5-.2j,-.75-.1j,.01-.02j],complex)
outs=[x,s.cfo(x,168000,s.FS,7),s.iq(x,s.iq_matrix(-25,np.deg2rad(3))),s.rapp(x,12,3),x+(.125-.25j)]
with Path(__file__).with_name('vectors.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['x_i','x_q','cfo_i','cfo_q','iq_i','iq_q','rapp_i','rapp_q','dc_i','dc_q']);w.writerows([[v for y in outs for v in (y[i].real,y[i].imag)] for i in range(len(x))])

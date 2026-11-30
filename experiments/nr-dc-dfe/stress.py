"""Additional sensitivity cases, not upstream IQ model: asymmetric quadrature skew and RX DC step."""
import numpy as np, csv,itertools
from pathlib import Path
import simulate as s

def run(out=Path(__file__).parent/'results'/'sensitivity.csv'):
    rows=[]
    for bw,ppm,seed,profile in itertools.product(s.BWS,[-48,0,48],s.SEEDS,['physical_iq','dc_step','cfo_error_300hz']):
        # Reconstruct from exactly same upstream-impaired input, substitute a physically distinct IQ matrix if requested.
        base,m,vals,k,starts,f,off=s.stimulus(bw,ppm,seed)
        if profile=='physical_iq':
            # Q branch amplitude ratio +0.8 dB; Q mixer phase skew +5 degrees (not common rotation).
            g=10**(.8/20);phi=np.deg2rad(5);alt=np.array([[1,0],[g*np.sin(phi),g*np.cos(phi)]])
            base=s.iq(s.iq(base,np.linalg.inv(m)),alt);m=alt
        d=np.full(len(base),8*s.REF_LSB*(1+1j),complex)
        if profile=='dc_step':d[2*s.GUARD+s.TRAIN:]+=4*s.REF_LSB*(1-1j)
        corr=f+(300 if profile=='cfo_error_300hz' else 0)
        y=s.q(base+d,12)
        for o in ['DICR','IDCR','ICDR','DCIR','ICTR','RDIC']:
            if bw==100 and o=='RDIC':continue
            x,rate,step,est,clips=s.process(y,m,corr,bw,12,o,off=off);met,*_=s.metrics(x,rate,step,vals,k,starts,corr)
            rows.append(dict(bw=bw,ppm=ppm,seed=seed,profile=profile,order=o,cfo_error_hz=corr-f,**met))
    with out.open('w',newline='') as h:w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(f'{len(rows)} sensitivity rows')
if __name__=='__main__':run()

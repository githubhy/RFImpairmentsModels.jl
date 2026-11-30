from campaign import *

def run():
    rows=[]
    for bw,ppm,seed,profile in itertools.product(s.BWS,[-48,0,48],s.SEEDS,['physical_iq','dc_step','cfo_error_300hz']):
        base,m,vals,k,starts,f,off=s.stimulus(bw,ppm,seed)
        if profile=='physical_iq':
            g=10**(.8/20);phi=np.deg2rad(5);alt=np.array([[1,0],[g*np.sin(phi),g*np.cos(phi)]])
            base=s.iq(s.iq(base,np.linalg.inv(m)),alt);m=alt
        d=np.full(len(base),8*s.REF_LSB*(1+1j),complex)
        if profile=='dc_step':d[2*s.GUARD+s.TRAIN:]+=4*s.REF_LSB*(1-1j)
        corr=f+(300 if profile=='cfo_error_300hz' else 0)
        fmt=Format(12);adc=adc_codes(base+d,12);qa=complex_float(adc,11);dec=s.BWS[bw][1]
        for o in ['DICR','IDCR','ICDR','DCIR','ICTR','RDIC']:
            if bw==100 and o=='RDIC':continue
            x,delay,step,counts,_=batch(adc,fmt,dec,coefficients(m),fcw(corr),o,s.GUARD,s.TRAIN);y=aligned(x,delay,step,fmt.f)
            legacy,_,_,_,_=s.process(qa,m,corr,bw,12,o,off=off);rms,peak,ok=errors(y,legacy,step,fmt);met=summary(y,step,vals,k,starts,corr);lm=summary(legacy,step,vals,k,starts,corr)
            rows.append(dict(bw=bw,ppm=ppm,seed=seed,profile=profile,order=o,cfo_error_hz=corr-f,bits=12,sat_components=sum(counts.values()),legacy_rms_diff=rms,legacy_peak_diff=peak,legacy_budget_pass=ok,legacy_cpe_evm_pct=lm['cpe_evm_pct'],**met))
    write(ROOT/'results'/'sensitivity.csv',rows);print('sensitivity',len(rows),'budget failures',sum(not r['legacy_budget_pass'] for r in rows),'max rms',max(r['legacy_rms_diff'] for r in rows))
if __name__=='__main__':run()

"""Verify campaign coverage, acceptance, vector packing and provenance. Not RTL verification."""
import csv,itertools,json,hashlib
from pathlib import Path
from bittrue import ROOT
from upstream import simulate as s
from vectors import unpack

def read(f):return list(csv.DictReader((ROOT/'results'/f).open()))
def main():
    batches=read('batch.csv');track=read('tracking.csv');loaded=read('loaded.csv');stress=read('sensitivity.csv')
    orders=lambda b:[o for o in s.ORDERS if b==20 or o not in ('RDIC','DRIC','ICRD','ICRT')]
    want={(b,p,seed,l,w,o) for b,p,seed,l,w in itertools.product(s.BWS,[-48,-5,0,5,48],s.SEEDS,[.5,8,32],[10,12,14]) for o in orders(b)}
    def key(r):return (int(r['bw']),int(r['ppm']),int(r['seed']),float(r['dc_lsb']),int(r['bits']),r['order'])
    assert len(batches)==len(want)==2700 and {key(r) for r in batches}==want
    assert len(track)==270 and {key(r)[:-1] for r in track}=={v[:-1] for v in want}
    wantl={(b,p,seed,load,o) for b,p,seed,load,o in itertools.product(s.BWS,[-48,0,48],s.SEEDS,[0,1],['DICR','ICDR','ICTR'])}
    assert len(loaded)==108 and {(int(r['bw']),int(r['ppm']),int(r['seed']),int(r['dc_loaded']),r['order']) for r in loaded}==wantl
    wants={(b,p,seed,profile,o) for b,p,seed,profile,o in itertools.product(s.BWS,[-48,0,48],s.SEEDS,['physical_iq','dc_step','cfo_error_300hz'],['DICR','IDCR','ICDR','DCIR','ICTR','RDIC']) if not(b==100 and o=='RDIC')}
    assert len(stress)==297 and {(int(r['bw']),int(r['ppm']),int(r['seed']),r['profile'],r['order']) for r in stress}==wants
    for name,rows,pre in [('batch',batches,'legacy'),('tracker',track,'float'),('loaded',loaded,'legacy'),('sensitivity',stress,'legacy')]:
        for r in rows:
            lsb=2.**-(int(r['bits'])+3);assert float(r[pre+'_rms_diff'])<=2*lsb+.00015 and float(r[pre+'_peak_diff'])<=6*lsb+.0005 and int(r[pre+'_budget_pass'])==1
        print(name,len(rows),'coverage exact; numerical budget pass',len(rows),'DFE saturations',sum(int(r['sat_components']) for r in rows))
    manifest=json.load(open(ROOT/'vectors'/'manifest.json'));n=0;outs=0
    for v in manifest:
        p=ROOT/'vectors'/v['name'];ins=(p/'input.mem').read_text().splitlines();os=(p/'expected.mem').read_text().splitlines();a=list(csv.DictReader(open(p/'stimulus.csv')));b=list(csv.DictReader(open(p/'expected.csv')))
        assert len(ins)==len(os)==len(a)==len(b)==v['cycles'];n+=len(a);outs+=sum(int(r['valid']) for r in b)
        for x,y,ar,br in zip(ins,os,a,b):assert unpack(x,v['msb_to_lsb_input'])=={k:int(ar[k]) for k,_,_ in v['msb_to_lsb_input']} and unpack(y,v['msb_to_lsb_expected'])=={k:int(br[k]) for k,_,_ in v['msb_to_lsb_expected']}
    print('RTL memory decode agrees with CSV:',n,'cycles,',outs,'valid outputs')
    assert len(read('gain_summary.csv'))==8 and len(read('scaling.csv'))==24
    print('gain/scaling coverage: 8 and 24 rows')
if __name__=='__main__':main()

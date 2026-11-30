"""Check exact arithmetic-preserving RTL architecture candidates, not RTL or PPA."""
import csv
from collections import deque
import json
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bittrue import ROOT, rom, fir_rom


def quarter_sine(a, table):
    a &= 65535
    q, r = divmod(a, 16384)
    v = table[16384-r if q & 1 else r]
    return -v if q & 2 else v


def folded(h, hist, branch):
    # 193 taps: 96 pair pre-adds (W+1 bits) and one centre sample.
    return sum(h[k]*(hist[k][branch]+hist[192-k][branch]) for k in range(96)) + h[96]*hist[96][branch]


def main():
    a = rom()
    table = [int(v) for v in a[:16385,1]]
    assert all(0 <= x <= 65536 for x in table)
    for i, (c,s) in enumerate(a):
        assert (quarter_sine(i+16384,table),quarter_sine(i,table)) == (int(c),int(s)), i
    p = Path(__file__).parent/'nco_quarter.mem'
    p.write_text(''.join(f'{v:05x}\n' for v in table))
    assert [int(v,16) for v in p.read_text().splitlines()] == table
    h = tuple(map(int,fir_rom())); assert h == h[::-1]
    checked = 0; cases = 0
    for cfgpath in sorted((ROOT/'vectors').glob('*/config.json')):
        config = json.loads(cfgpath.read_text())['config']
        if config['dec'] != 4: continue
        hist = deque([(0,0)]*193,maxlen=193)
        cases += 1
        with (cfgpath.parent/'stimulus.csv').open() as st, (cfgpath.parent/'trace.csv').open() as tr:
            for v,t in zip(csv.DictReader(st),csv.DictReader(tr),strict=True):
                if int(v['reset']): hist=deque([(0,0)]*193,maxlen=193)
                if not int(t['accepted']): continue
                hist.appendleft((int(t['cfo_i']),int(t['cfo_q'])))
                if int(t['emit']):
                    for k,name in enumerate(('fir_acc_i','fir_acc_q')):
                        assert folded(h,hist,k)==int(t[name]),(cfgpath,t['n'],name)
                        checked+=1
    rng = random.Random(20261130)
    random_components=0
    for w in range(14,21):
        for _ in range(100):
            hist=[tuple(rng.choice((-2**(w-1),2**(w-1)-1,rng.randrange(-2**(w-1),2**(w-1)))) for _ in range(2)) for _ in h]
            for k in (0,1):
                ref=sum(c*x[k] for c,x in zip(h,hist))
                assert folded(h,hist,k)==ref
                assert -(1<<(w+25))<=ref<(1<<(w+25))
                random_components+=1
    print(json.dumps(dict(result='PASS',nco_addresses=65536,full_rom_bits=65536*36,
        quarter_rom_bits=16385*18,quarter_single_copy_reduction_pct=100*(1-16385*18/(65536*36)),
        fir_vector_suites=cases,fir_direct_products_per_component=193,fir_folded_products_per_component=97,
        fir_vector_accumulator_components=checked,fir_random_accumulator_components=random_components),indent=2))

if __name__=='__main__': main()

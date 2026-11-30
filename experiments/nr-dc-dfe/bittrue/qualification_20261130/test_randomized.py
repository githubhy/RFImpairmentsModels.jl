"""Additional deterministic streaming stress; run from bittrue/ with python qualification_20261130/test_randomized.py."""
from __future__ import annotations
import itertools
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bittrue import LATENCY, Stream
from oracle import expected
from vectors import build, pack, unpack, tick


def main():
    rng = random.Random(20261130)
    totals = dict(configs=0, clocks=0, accepted=0, outputs=0,
                  saturation_components=0, resets=0, bubbles=0,
                  gain_changes=0, all_four_banks=0)
    for bits, guard, dec, policy in itertools.product((10, 12, 14), (0, 1, 2), (1, 4), ('recall', 'reset')):
        rail = 1 << (bits-1)
        frac = rng.choice((2, 4, 12, 16, 20))
        k = rng.randint(1, frac-1)
        blank = rng.choice((0, 1, 8, 16, 193, 65535))
        iqcoef = [[rng.randint(-262144, 262143) for _ in range(2)] for _ in range(2)]
        shifts = [rng.randrange(5) for _ in range(5)]
        c = dict(bits=bits, guard=guard, dec=dec, bank_policy=policy,
                 blank=blank, dc_frac=frac, dc_shift=k, shifts=shifts, iqcoef=iqcoef)
        stim = []
        gids = set(); last = None
        for n in range(640):
            gid = (n//120) % 4 if n % 9 else rng.randrange(4)
            gain = rng.choice((1, 32768, 65536, 131072, 262143)) if n % 17 == 0 else 65536
            v = tick(rng.choice((-rail, rail-1, 0, rng.randrange(-rail, rail))),
                     rng.choice((-rail, rail-1, 0, rng.randrange(-rail, rail))),
                     valid=int(n % 11 != 3), reset=int(n in (0, 257, 501)),
                     gate=int(rng.random() < .65), gain_id=gid, gain=gain,
                     word=rng.choice((-2**31, 2**31-1, -5872026, 5872026, 0, rng.randrange(-2**31,2**31))))
            if v['reset']:
                totals['resets'] += 1; last = None
            elif not v['valid']:
                totals['bubbles'] += 1
            else:
                gids.add(gid)
                pair = (gid,gain)
                if pair != last: totals['gain_changes'] += 1
                last = pair
            stim.append(v)
        stim.extend(tick(valid=0) for _ in range(LATENCY))
        m = build(c)
        o,t = expected(c,stim)
        actual = [m.tick(**v) for v in stim]
        assert actual == list(zip(o,t)), c
        w = m.fmt.w
        widths = m.fmt.widths
        def within(x, width): return -(1 << (width-1)) <= x < (1 << (width-1))
        fields = [('reset',1,False),('valid',1,False),('gate',1,False),('gain_id',2,False),('gain',19,True),('word',32,True),('i',bits,True),('q',bits,True)]
        for cycle,(v,out,tr) in enumerate(zip(stim,o,t)):
            assert unpack(pack(v,fields),fields) == v
            if out is not None:
                assert out['cycle']==cycle and out['input_cycle']+LATENCY==cycle
                assert out['n']%dec==0 and out['signal_n']==out['n']-(96 if dec==4 else 0)
                assert within(out['i'],w) and within(out['q'],w)
            if tr is not None:
                for branch in ('i','q'):
                    assert within(tr['state_'+branch],widths['dc_state'])
                    assert within(tr['error_'+branch],widths['dc_error'])
                    for stage in ('dc','gain','iq','cfo'):
                        assert within(tr[stage+'_'+branch],w)
                    if tr['emit']:
                        assert within(tr['fir_acc_'+branch],widths['fir_sum'])
        totals['configs']+=1; totals['clocks']+=len(stim)
        totals['accepted']+=sum(v is not None for v in t)
        totals['outputs']+=sum(v is not None for v in o)
        totals['saturation_components']+=sum(sum(tr['sat_'+key] for key in 'dgicr') for tr in t if tr is not None)
        totals['all_four_banks']+=int(gids==set(range(4)))
    assert totals['configs']==36 and totals['all_four_banks']==36
    print(json.dumps(dict(seed=20261130, **totals, result='PASS'),indent=2))

if __name__ == '__main__':
    main()

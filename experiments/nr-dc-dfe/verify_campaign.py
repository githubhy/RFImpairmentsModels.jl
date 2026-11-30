"""Independent audit of table cardinality, grouping and published comparison."""
import csv, itertools, hashlib, math, json
from pathlib import Path
R=Path(__file__).parent/'results'
def read(n):
    with (R/n).open() as f:return list(csv.DictReader(f))
main=read('campaign.csv');loaded=read('loaded_calibration.csv');stress=read('sensitivity.csv')
keys=['bw','ppm','seed','dc_lsb','bits','order']; assert len(main)==3600 and len(loaded)==108 and len(stress)==297
assert len({tuple(r[k] for k in keys) for r in main})==3600
for r in main:
    assert math.isfinite(float(r['tone_dbfs'])) and math.isfinite(float(r['cpe_evm_pct']))
    assert abs(float(r['tone_dbfs'])-10*math.log10(max(1e-30,float(r['tone_power']))))<1e-9
    assert int(r['adc_clips'])>=0 and int(r['dfe_clips'])>=0
orders={'20':12,'100':8}
for bw,ppm,bits,dc in itertools.product(orders,['-48','-5','0','5','48'],['0','10','12','14'],['0.5','8','32']):
    rows=[r for r in main if (r['bw'],r['ppm'],r['bits'],r['dc_lsb'])==(bw,ppm,bits,dc)]
    assert len(rows)==orders[bw]*3 and len({r['seed'] for r in rows})==3
for bw in orders:
    by={o:[r for r in main if (r['bw'],r['ppm'],r['dc_lsb'],r['bits'],r['order'])==(bw,'48','32','12',o)] for o in ['DICR','ICDR','ICTR']}
    vals={o:10*math.log10(sum(float(r['tone_power']) for r in rs)/len(rs)) for o,rs in by.items()}
    assert vals['ICDR']-vals['DICR']>45 and abs(vals['ICTR']-vals['DICR'])<2
    print(bw,'MHz',vals)
print('PASS: 3600 unique campaign rows, 108 loaded rows, 297 stress rows; all groups and power conversions verified.')
for name in ['campaign.csv','loaded_calibration.csv','sensitivity.csv','traces.json']:
    print(hashlib.sha256((R/name).read_bytes()).hexdigest(),name)

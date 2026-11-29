from pathlib import Path
import json,csv,collections,math
root=Path(__file__).parent
r=root/'results'
def load(n):
    with (r/n).open() as f:return list(csv.DictReader(f))
def aggregate(rows,keys):
    groups=collections.defaultdict(list)
    for row in rows:groups[tuple(row[k] for k in keys)].append(row)
    result=[]
    for key,rs in groups.items():
        obj=dict(zip(keys,key));obj['seeds']=len(rs)
        for name in ['tone_dbfs','dc_dbfs','paired_quiet_dbfs','evm_pct','cpe_evm_pct','near_evm_pct','incremental_evm_pct','incremental_near_evm_pct']:
            if name not in rs[0]:continue
            vals=[float(z[name]) for z in rs]
            obj[name]=round(10*math.log10(sum(10**(v/10) for v in vals)/len(vals)),5) if name.endswith('dbfs') else round(math.sqrt(sum(v*v for v in vals)/len(vals)),6)
        if 'adc_clips' in rs[0]:obj['adc_clips']=max(int(z['adc_clips']) for z in rs);obj['dfe_clips']=max(int(z['dfe_clips']) for z in rs)
        result.append(obj)
    return result
meta=json.loads((r/'metadata.json').read_text());data=dict(meta=meta,main=aggregate(load('campaign.csv'),['bw','ppm','dc_lsb','bits','order']),loaded=aggregate(load('loaded_calibration.csv'),['bw','ppm','dc_loaded','order']),stress=aggregate(load('sensitivity.csv'),['bw','ppm','profile','order']),traces=json.loads((r/'traces.json').read_text()),tests=(r/'review-tests.log').read_text() if (r/'review-tests.log').exists() else (r/'tests.log').read_text(),tracking=[{k:float(v) for k,v in x.items()} for x in load('tracking.csv')],tracking_summary=json.loads((r/'tracking_summary.json').read_text()))
(root/'report.html').write_text((root/'report_template.html').read_text().replace('/*__DATA__*/',json.dumps(data,separators=(',',':'),allow_nan=False)))
print('report written:',(root/'report.html').stat().st_size)

import csv,json
from pathlib import Path
ROOT=Path(__file__).parent

def read(p):return list(csv.DictReader(p.open()))
def result(n):return read(ROOT/'results'/f'{n}.csv')
def num(v):
    try:return int(v)
    except ValueError:
        try:return float(v)
        except ValueError:return v if v else None

def fields(r,ks):return [num(r[k]) for k in ks.split()]
def main():
    b=result('batch');t=result('tracking');l=result('loaded');s=result('sensitivity');g=result('gain');gs=result('gain_summary');sc=result('scaling');v=json.load(open(ROOT/'vectors/manifest.json'))
    data=dict(batch=[fields(r,'bw ppm bits dc_lsb seed order cpe_evm_pct legacy_cpe_evm_pct float_cpe_evm_pct tone_dbfs float_tone_dbfs legacy_rms_diff incremental_evm_pct') for r in b],tracking=[fields(r,'bw ppm bits dc_lsb seed order cpe_evm_pct float_cpe_evm_pct tone_dbfs float_tone_dbfs float_rms_diff') for r in t],loaded=[fields(r,'bw ppm seed dc_loaded order cpe_evm_pct legacy_cpe_evm_pct tone_dbfs legacy_rms_diff') for r in l],stress=[fields(r,'bw ppm seed profile order cpe_evm_pct legacy_cpe_evm_pct tone_dbfs legacy_rms_diff') for r in s],gain=[fields(r,'dec policy drift us state_i resid_i') for r in g],gainSummary=[{k:num(x) for k,x in r.items()} for r in gs],scale=[{k:num(x) for k,x in r.items()} for r in sc],summary=[],vec={})
    for name,rows,pre in [('Batch calibration replay',b,'legacy'),('Causal tracker',t,'float'),('Loaded calibration',l,'legacy'),('Sensitivity',s,'legacy')]:
        data['summary'].append(dict(name=name,count=len(rows),rms=max(float(r[pre+'_rms_diff']) for r in rows),peak=max(float(r[pre+'_peak_diff']) for r in rows),evm=max(abs(float(r['cpe_evm_pct'])-float(r[pre+'_cpe_evm_pct'])) for r in rows),sat=sum(int(r['sat_components']) for r in rows)))
    for c in v:
        p=ROOT/'vectors'/c['name'];rows=[]
        for a,o,t in zip(read(p/'stimulus.csv'),read(p/'expected.csv'),read(p/'trace.csv')):
            rows.append(fields(a,'cycle valid reset gate gain_id')+fields(t,'accepted')+fields(o,'valid suspect startup')+fields(a,'i q')+fields(t,'phase state_i state_q')+fields(o,'i q n'))
        data['vec'][c['name']]=dict(meta=c,rows=rows)
    html=(ROOT/'report_template.html').read_text().replace('__REPORT_DATA__',json.dumps(data,separators=(',',':'),allow_nan=False).replace('</','<\\/'))
    (ROOT/'report.html').write_text(html)
if __name__=='__main__':main()

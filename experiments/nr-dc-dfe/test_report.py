"""Optional browser smoke/exhaustive filter check (requires Playwright + Chromium)."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import shutil
with sync_playwright() as p:
    browser=p.chromium.launch(executable_path=shutil.which('chromium'),headless=True,args=['--no-sandbox'])
    page=browser.new_page(viewport={'width':1280,'height':960}); errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
    html=(Path(__file__).parent/'report.html').read_text();page.set_content(html);assert page.locator('#resultTable tbody tr').count()==8
    assert '-69.237' in page.locator('#pOut').inner_text();assert '-114.008' in page.locator('#pOut').inner_text()
    assert page.locator('#psdChart polyline').count()==2
    print('Default:',page.locator('#campaignNote').inner_text())
    # Exhaustively check every 2×5×3×4 main setting; use same event handler as browser controls.
    for bw in ['20','100']:
        page.select_option('#bw',bw)
        for ppm in ['-48','-5','0','5','48']:
            page.select_option('#ppm',ppm)
            for dc in ['0.5','8','32']:
                page.select_option('#dc',dc)
                for bits in ['0','10','12','14']:
                    page.select_option('#bits',bits)
                    assert page.locator('#resultTable tbody tr').count()==(12 if bw=='20' else 8)
                    assert 'No matching' not in page.locator('#campaignNote').inner_text()
    page.select_option('#metric','incremental_near_evm_pct');page.locator('#resultTable tbody tr').first.click();assert page.locator('#selectedChain span').count()>=5
    for bw in ['20','100']:
        page.select_option('#sBw',bw);page.select_option('#stBw',bw)
        for ppm in ['-48','0','48']:
            page.select_option('#sPpm',ppm);page.select_option('#stPpm',ppm)
            for opt in page.locator('#sB option').evaluate_all('(o)=>o.map(x=>x.value)'):
                page.select_option('#sB',opt);assert page.locator('#psdChart polyline').count()==2
            for profile in ['physical_iq','dc_step','cfo_error_300hz','loaded_null','loaded_on']:
                page.select_option('#stressType',profile);assert page.locator('#stressTable tbody tr').count()>=3
    page.select_option('#bw','100');page.select_option('#ppm','48');page.select_option('#dc','32');page.select_option('#bits','12');page.select_option('#metric','tone_dbfs');page.locator('#explore').scroll_into_view_if_needed();page.screenshot(path=str(Path(__file__).parent/'results'/'browser-preview.png'))
    mobile=browser.new_page(viewport={'width':390,'height':844});mobile.on('pageerror',lambda e:errors.append(str(e)));mobile.set_content(html);assert mobile.locator('#resultTable tbody tr').count()==8;assert mobile.evaluate('document.documentElement.scrollWidth<=innerWidth+1'),mobile.evaluate('({w:document.documentElement.scrollWidth,iw:innerWidth})');mobile.screenshot(path=str(Path(__file__).parent/'results'/'browser-mobile.png'))
    for k in ['8','10','12']:
        page.select_option('#intK',k);assert page.locator('#intChart polyline').count()==2;assert 'Settled estimate RMS error' in page.locator('#intTiles').inner_text()
    assert not errors,errors
    print('PASS: 120 campaign selections, spectrum order changes, 30 sensitivity selections, normalization, 3 integer tracker settings, mobile viewport; no browser JS errors')
    browser.close()

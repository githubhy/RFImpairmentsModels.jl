"""Browser checks for standalone report using local Chromium or Playwright-installed Chromium."""
from pathlib import Path
import shutil
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).parent

def main():
    with sync_playwright() as p:
        opts={'headless':True,'args':['--no-sandbox']};ch=shutil.which('chromium') or shutil.which('chromium-browser')
        if ch:opts['executable_path']=ch
        browser=p.chromium.launch(**opts)
        for w,h in [(1440,1000),(390,844)]:
            page=browser.new_page(viewport={'width':w,'height':h});errors=[];page.on('pageerror',lambda e:errors.append(str(e)));page.set_content((ROOT/'report.html').read_text());page.wait_for_selector('#camprows tr');assert not errors,errors
            assert page.locator('#camprows tr').count()==12;assert page.locator('#campaignSummary tr').count()==4
            page.select_option('#cbw','100');assert page.locator('#camprows tr').count()==8
            page.select_option('#metric','rms');assert 'Normalized FS RMS difference' in page.locator('#campaignplot').text_content()
            page.select_option('#wb','14');page.select_option('#wg','2');assert 'W=20, F=17' in page.locator('#widthdesc').inner_text()
            page.select_option('#gpolicy','reset');assert '35.777' in page.locator('#gstats').inner_text();page.select_option('#gdrift','4');assert '39.395' in page.locator('#gstats').inner_text()
            page.select_option('#sprofile','physical_iq');assert page.locator('#stressrows tr').count()==6
            page.select_option('#sbw','100');assert page.locator('#stressrows tr').count()==5
            page.select_option('#srms','0.65');assert '469' in page.locator('#scalerows').inner_text()
            page.select_option('#vcase','impulse');assert '225 clocks' in page.locator('#vdesc').inner_text()
            page.locator('#vstart').evaluate('(e)=>{e.value=96;e.dispatchEvent(new Event("input"))}');assert page.locator('#vstartlabel').inner_text()=='96';assert page.locator('#vrows tr').count()==10
            page.locator('#ppmcalc').evaluate('(e)=>{e.value=-48;e.dispatchEvent(new Event("input"))}');assert '5,872,026' in page.locator('#ncoresult').inner_text()
            assert not errors,errors
            dim=page.evaluate('({scroll:document.documentElement.scrollWidth,width:innerWidth})');assert dim['scroll']<=dim['width']+1,dim
            page.set_content((ROOT/'report.html').read_text());page.screenshot(path=str(ROOT/'results'/f'browser_{w}.png'));print(f'{w}×{h}: all interactive checks pass; no JS errors or page overflow')
            page.close()
        browser.close()
if __name__=='__main__':main()

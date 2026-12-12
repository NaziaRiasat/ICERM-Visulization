"""Browser smoke test (requires Playwright and Chromium). Inline loading avoids a server."""
from playwright.sync_api import sync_playwright
from pathlib import Path
import re, sys, os, tempfile, zipfile
p=Path(__file__).resolve().parents[1]; h=(p/'index.html').read_text(); h=re.sub(r'<script[^>]*src="([^"]+)"[^>]*></script>', '',h); h=h.replace('<link rel="stylesheet" href="style.css">','<style>'+ (p/'style.css').read_text()+'</style>')
with sync_playwright() as pw:
    b=pw.chromium.launch(executable_path=os.getenv('CHROMIUM_PATH','/usr/bin/chromium'),headless=True,args=['--no-sandbox']); page=b.new_page(viewport={'width':1440,'height':1000},accept_downloads=True);errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
    page.set_content(h)
    for f in ['vendor/plotly.min.js','vendor/cytoscape.js','vendor/jszip.min.js','vendor/tex-svg.js','stats.js','app.js']:page.add_script_tag(content=(p/f).read_text())
    def ready():
        page.evaluate('queue.then(()=>true)'); assert 'Calculation error' not in page.locator('#notice').inner_text()
    ready(); assert page.locator('.metric').count()==4; print('PASS initial application')
    if len(sys.argv)>1: page.screenshot(path=sys.argv[1])
    for t in ['geometry','network','learning','fidelity']:
        page.locator(f'[data-tab={t}]').click();ready(); assert page.locator('#'+t).is_visible()
    assert page.locator('#netA canvas').count()>0; print('PASS five analysis tabs and network rendering')
    for preset in ['block','nonlinear','gap','gene','opposite']:
        page.locator('#preset').select_option(preset);ready();assert page.evaluate('state.c.p')>=2
        if preset=='gene':
            page.locator('#geneMode').select_option('preserve');ready();assert page.evaluate('state.c.kindB')=='block';assert page.evaluate('state.A.D.R.every((r,i)=>r.every((v,j)=>v===state.B.D.R[i][j]))')
    print('PASS all five presets and gene preservation mode')
    page.locator('[data-tab=learning]').click();ready()
    for mode in ['multiple','pca','simple']:
        page.locator('#model').select_option(mode);ready();assert page.locator('#regResults table').count()==2
    print('PASS three regression modes')
    page.locator('#toggle').click();ready();assert not page.locator('#controls').is_visible();page.locator('#toggle').click();ready();assert page.locator('#controls').is_visible()
    page.locator('.math summary').click();page.wait_for_selector('mjx-container');print('PASS control toggle and MathJax')
    with page.expect_download(timeout=35000) as d: page.locator('#export').click()
    out=Path(sys.argv[2]) if len(sys.argv)>2 else Path(tempfile.gettempdir())/'dependence-test-analysis.zip';d.value.save_as(out)
    with zipfile.ZipFile(out) as z:
        assert z.testzip() is None; assert all(x in z.namelist() for x in ['data/reference.csv','data/comparison.csv','parameters.json','report.html','figures/network_reference.png','figures/network_reference.svg','results/regression.json']);assert z.read('figures/scatterA.svg').startswith(b'<svg');assert z.read('figures/scatterA.png').startswith(b'\x89PNG')
    assert not errors,errors;print('PASS full export, PNG/SVG signatures, no uncaught page errors');b.close()

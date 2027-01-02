"""Offline browser regression for the two experiment views."""
import json
from pathlib import Path
from playwright.sync_api import sync_playwright

root=Path(__file__).resolve().parent
families,items=json.loads((root/'measurements/scaling.json').read_text())

def toggle(page,selectors):
    def colors():
        return page.evaluate("""specs=>specs.flatMap(([selector,key])=>
            Array.from(document.querySelectorAll(selector),v=>getComputedStyle(v)[key]))""",selectors)
    prior=colors()
    page.click('#theme')
    page.wait_for_timeout(400)
    after=colors()
    assert prior and all(x!=y for x,y in zip(prior,after,strict=True)),(prior[:4],after[:4])

def header(path):
    return path.read_text().split('<header>',1)[1].split('</header>',1)[0]

expected=header(root.parent/'index.html').replace('href="./"', 'href="../"')
for page_path in root.glob('*.html'):
    assert header(page_path)==expected,page_path

with sync_playwright() as p:
    browser=p.chromium.launch(executable_path=str(Path.home()/'.local/bin/tavis-nix/chromium-automation'),headless=True)
    try:
        page=browser.new_page(offline=True)
        page.set_default_timeout(4000)
        errors=[]
        page.on('pageerror',lambda e:errors.append(str(e)))
        page.on('console',lambda m:errors.append(m.text[:140]) if 'Content Security Policy' in m.text else None)
        page.goto((root/'index.html').as_uri())
        assert page.locator('.speedups strong').all_text_contents()==['508× faster','155× faster','46.5× faster']
        for width in [360,390,768,1170]:
            page.set_viewport_size({'width':width,'height':850})
            for plain in [False,True]:
                page.evaluate("off=>{for(const sheet of document.styleSheets)sheet.disabled=off}",plain)
                for link in page.locator('.speedups a').all():
                    lines=[t for t in link.inner_text().splitlines() if t.strip()]
                    assert len(lines)>=4 and lines[0].endswith('faster'),lines
                assert page.evaluate("document.documentElement.scrollWidth<=innerWidth") or plain
        page.evaluate("()=>{for(const sheet of document.styleSheets)sheet.disabled=false}")
        assert page.locator('#native-studies .entry').count()==12
        urls=page.locator('.entry h2 a').evaluate_all('links=>links.map(l=>l.href)')
        assert len(urls)==17
        for url in urls:
            page.goto(url)
            assert page.locator('#plot svg').count()
            assert page.locator('td[data-label="Median difference"]').count()
            for width in [360,1170]:
                page.set_viewport_size({'width':width,'height':850})
                assert page.evaluate('document.documentElement.scrollWidth<=innerWidth'),url
        page.goto((root/'index.html').as_uri())
        page.click('a[href="scaling.html"]')
        page.wait_for_selector('#studies a')
        assert not errors,errors
        assert page.locator('#studies a').count()==27
        for width in [1170,360]:
            page.set_viewport_size({'width':width,'height':850})
            page.click('#time')
            toggle(page,[['#studies polyline, #chart polyline,#chart line','stroke'],['#chart circle,#chart text','fill'],['#keys i','backgroundColor']])
            for i,s in enumerate(items):
                page.select_option('#study',str(i))
                page.wait_for_function("expected=>document.querySelector('h2').textContent===expected",arg=s['title'])
                assert page.inner_text('#application')
                page.click('#ratio')
                pts=s['curves'][0]['points']
                assert page.locator('#chart circle').count()==len(pts)
                assert page.locator('h2').inner_text()==s['title']
                assert page.evaluate("document.documentElement.scrollWidth<=innerWidth"),(width,i)
                rows=page.locator('article table').first.locator('tr').all()
                assert len(rows)==1+len(pts)
                for j,row in enumerate(rows[1:]):
                    vals=row.locator('td').all_text_contents()
                    t=min(c['points'][j][1] for c in s['curves'] if c['control'])
                    assert abs(float(vals[1][:-1])-t/pts[j][1])<=.00501
                page.click('#time')
                assert page.locator('#time').inner_text()==(s.get('unit') or ('Expected races' if s.get('work') else 'Elapsed time'))
                assert ('races' in page.locator('#keys').inner_text())==bool(s.get('work'))
                assert page.locator('#chart circle').count()==2*len(pts)
                assert page.locator('#chart svg').bounding_box()['height']>250
                for k,c in enumerate(s['curves'][1:],1):
                    page.select_option('#compare',str(k))
                    assert c['label'] in page.locator('#keys').inner_text()
                assert page.evaluate("document.documentElement.scrollWidth<=innerWidth"),(width,i)
        page.click('a[href="split-test.html"]')
        page.wait_for_selector('#bar div')
        assert not errors,errors
        for width in [360,1170]:
            page.set_viewport_size({'width':width,'height':850})
            page.fill('#sa','432')
            toggle(page,[['#bar div','backgroundColor'],['#labels div','color']])
            assert page.input_value('#sa')=='432'
            for button in page.locator('#presets button').all():button.click()
            for panel in ['screen','extra','training','selection','mid','refit','stress']:
                page.select_option('#panel',panel)
                assert page.locator('#matched tr').count()==(2 if panel in ['screen','extra'] else 3)
                assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')
            page.select_option('#plan','gentler')
            assert '95.79%' in page.inner_text('#power')
        assert not errors,errors
        print('Both themes and widths, 87 grids and all controls passed.')
    finally:
        browser.close()

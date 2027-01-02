"""Render the public demonstration index and experiment pages."""
import argparse, csv
from collections import defaultdict
from html import escape
import json
from pathlib import Path
import re
from statistics import median

from cases import EXPERIMENTS
from context import LIVE_CONTEXT, NATIVE_CONTEXT, METHODS, TITLES, routes
from native_cases import STUDIES

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT/"native.json").read_text())
PORTFOLIO = "https://tavisrudd.github.io/math-papers-summary/"
GRAPH = ["2 · 1 · 2", "1 · 1 · 1", "1 · 10 · 1", "3 · 1 · 3 · 1"]
HOME = (ROOT.parent/"index.html").read_text()
# Use the site's header verbatim, adjusting the Working Notes link for this directory.
HEADER = HOME[HOME.index("<header>"):HOME.index("</header>")+len("</header>")].replace('href="./"', 'href="../"')
CHAPTERS = {code:slug for code, slug in re.findall(r'data-code="([^"]+)"[^>]*?data-slug="([^"]+)"',
                                                   HOME)}


LINKS=routes(ROOT,CHAPTERS)

def first_reading(key):
    return LINKS[key].partition('</a>')[0]+'</a>'

def frame(title, main, index=False):
    files = "" if index or 'id="plot"' not in main else '<script defer src="lab.js"></script>'
    return f"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'self' 'wasm-unsafe-eval'; style-src 'self' {PORTFOLIO}assets/; font-src 'self' {PORTFOLIO}assets/; img-src 'self' data:; connect-src 'self'; worker-src 'self'; base-uri 'none'; form-action 'none'">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="referrer" content="strict-origin-when-cross-origin">
<title>{escape(title)} · Working Notes</title>
<link rel="icon" href="data:,">
<link rel="stylesheet" href="{PORTFOLIO}assets/fonts.css">
<link rel="stylesheet" href="../site.css">
<link rel="stylesheet" href="lab.css?v=0.233.4">
<script src="../site.js"></script>{files}
</head><body>
{HEADER}
<main class="lab">{main}</main>
<footer><a href="index.html">All experiments</a><a href="README.md">Reproduction guide</a><a href="../about.html">About the notes</a></footer>
</body></html>
"""


def measurements(study):
    values = defaultdict(list)
    if study.special:
        for row in DATA["cases"]:
            if row["inputs"][0] != study.special:
                continue
            n = row["inputs"][1 if study.special==4 else 3]
            for arm, samples in zip("ab",zip(*row["elapsed_ns"]),strict=True):
                values[str(n),arm] = [v/row["calls"]/1e6 for v in samples]
    else:
        path = NATIVE/study.slug/("compare.csv" if study.slug=="phasors" else "time.csv")
        with path.open() as stream:
            for row in csv.DictReader(stream):
                values[row["case"],row["method"]].append(int(row["ns"])/1e6)
    return values



NATIVE=ROOT.parent/"native-experiments"

def timing_delta(a,b):
    ratio=a[1]/b[1]
    overlap=max(a[0],b[0])<=min(a[2],b[2])
    if abs(ratio-1)<.0005:return 'Equal within 0.05%'
    amount=(f'{abs(1-ratio):.1%} {"less" if ratio<1 else "more"} time' if .5<ratio<2
            else f'{1/ratio:,.1f}× faster' if ratio<1 else f'{ratio:,.1f}× as long')
    return f'<b class="{"blue" if ratio<1 else "red"}">{amount}</b>'+(' · ranges overlap' if overlap else '')

context={
'attention':'1,024 queries after 100,000 edits',
'filter':'1,024 steps · 384 states',
'word-risk':'28 symbols · pair 2',
'overlap':'65,536 buckets · estimates can differ',
'network':'32 links · two failures · 16 networks',
'duels':'64× strength · simulated oracle',
'randomization':'120 units · 8 grids',
'reconstruction':'1,024 trials · verification only',
'phasors':'50 copies each · one prime',
'laplace':'Log support 24 · local time only',
'quadrature':'6,384 vs 17,023 nodes · different workloads',
'fixed-overlap':'131,072 buckets · simulated keys',
'channels':'65,536 decisions',
}
def pair(study):
    left,blue,right,red=study.arms
    key=study.rows[-1][0]
    p,q=key if isinstance(key,tuple) else (key,key)
    samples=measurements(study)
    a,b=([min(v),median(v),max(v)] for v in (samples[p,left],samples[q,right]))
    return a,b

def gain(study):
    a,b=pair(study)
    return b[1]/a[1]

def headline(study):
    a,b=pair(study)
    blue,red=METHODS[study.slug]
    return (f'<strong>{timing_delta(a,b)}</strong>\n'
            f'<span>{escape(blue)} · {time(a[1])}</span>\n<span>vs {escape(red)} · {time(b[1])}</span>\n'
            f'<span>{context[study.slug]}</span>')

LIVE=[
    ('87.5% fewer observations','40 harmonic vs 319 Bonferroni · 90% coverage'),
    ('Finite vs unbounded','Rank 2 vs 0 · 95% coverage'),
    ('4.41% more to 1.16% less','Expected weight vs shared clocks · cycle to path'),
    ('49.2% fewer calls','2,016 vs 3,969 · 64 candidates'),
]

def agreement_speed():
    _,grids=json.loads((ROOT/'measurements/scaling.json').read_text())
    assert grids[34]['title'].startswith('Bayesian agreement')
    return grids[34]['ratio'][-1]

def home():
    items = []
    for rank,i in enumerate([0,3,1,2],1):
        case=EXPERIMENTS[i]
        items.append(f"""<div class="entry live-entry">
<span class="number">{rank:02d}</span>
<div><span class="kicker">{case['topic']} · {case['code']}</span>
<h2><a href="{case['slug']}.html">{case['title']}</a></h2>
<p>{LIVE_CONTEXT[case['slug']]}</p><p class="read-result">{first_reading(case['slug'])}</p></div>
<div class="highlight"><strong>{LIVE[i][0]}</strong>
<span>{LIVE[i][1]}</span></div>
<span class="go" aria-hidden="true">↗</span></div>""")
    native=[]
    ordered=sorted(STUDIES,key=lambda x:(x.slug=='quadrature',-gain(x)))
    assert [x.slug for x in ordered[:2]]==['fixed-overlap','laplace']
    for i,study in enumerate(ordered,1):
        native.append(f"""<div class="entry native-entry">
<span class="number">{i:02d}</span>
<div><span class="kicker">{escape(study.topic)}</span>
<h2><a href="native-{study.slug}.html">{TITLES[study.slug]}</a></h2>
<p>{NATIVE_CONTEXT[study.slug][0]}</p><p class="read-result">{first_reading(study.slug)}</p></div>
<div class="highlight">{headline(study)}</div>
<span class="go" aria-hidden="true">↗</span></div>""")
    return frame("Algorithm experiments", f"""
<div class="eyebrow">Working Notes · Algorithm experiments</div>
<h1>Where the algorithms save time</h1>
<ul class="speedups">
<li><a href="native-fixed-overlap.html">
<strong>{gain(ordered[0]):.0f}× faster</strong><br>
<b>Simulating set overlap</b><br>
<span>Geometric vs Bernoulli sampling<br>131,072 buckets · simulated keys</span>
</a></li>
<li><a href="native-laplace.html">
<strong>{gain(ordered[1]):.0f}× faster</strong><br>
<b>Recovering a Laplace transform</b><br>
<span>Adaptive sampling vs a fixed grid<br>Log support 24 · local time</span>
</a></li>
<li><a href="scaling.html#s34">
<strong>{agreement_speed():.1f}× faster</strong><br>
<b>Computing Bayesian agreement</b><br>
<span>Interval updates vs state scans<br>65,536 states · uniform path</span>
</a></li>
</ul>
<ul class="experiment-links">
<li><a href="scaling.html">27 scaling studies&nbsp;→</a></li>
<li><a href="split-test.html">Bayesian A/B test&nbsp;→</a></li>
<li><a href="#live-studies">4 live experiments&nbsp;↓</a></li>
<li><a href="method.html">Timing method&nbsp;→</a></li>
</ul>
<div id="native-studies" class="entries">{''.join(native[:-1])}</div>
<h2 class="collection">How sample size affects runtime</h2>
<p>The same method runs on two different workloads.</p>
<div class="entries">{native[-1]}</div>
<h2 class="collection" id="live-studies">Live experiments</h2>
<div class="entries">{''.join(items)}</div>""",True)


def controls(case):
    result = []
    for i,(label,choices,default) in enumerate(case['controls']):
        options = []
        for item in choices:
            value, text = item if isinstance(item,tuple) else (item,format(item,','))
            options.append(f'<option value="{value}"{" selected" if value==default else ""}>{text}</option>')
        result.append(f'<label>{label}<select id="q{i}">{"".join(options)}</select></label>')
    return ''.join(result)


def time(ms):
    return f"{ms*1000:,.2f} µs" if ms<1 else f"{ms:,.3f} ms"


def chart(i,case):
    rows, table = [], []
    for row in DATA["cases"]:
        if row["inputs"][0] != i:
            continue
        key=row["inputs"][1] if case["line"] is None else row["inputs"][case["line"]+1]
        label=GRAPH[key] if case["line"] is None else format(key,",")
        pairs = [[t/row['calls']/1e6 for t in r] for r in zip(*row['elapsed_ns'])]
        a,b = [[min(s),median(s),max(s)] for s in pairs]
        rows.append([label,a,b])
        def cell(v,label):
            return f'<td data-label="{label}">{time(v[1])}<small>{time(v[0])} – {time(v[2])}</small></td>'
        table.append(f'<tr><th scope="row">{label}</th>{cell(a,case["left"])}{cell(b,case["right"])}<td data-label="Median difference">{timing_delta(a,b)}</td></tr>')
    assert rows
    packed=escape(json.dumps(rows,separators=(",",":")),quote=True)
    return f"""<section class="measure" aria-labelledby="native">
<div class="chart-title"><div><div class="kicker">Native Rust · recorded on one core</div><h2 id="native">Elapsed time by input</h2></div>
<div class="switch" role="group" aria-label="Time units"><button aria-pressed="true" id="relative">Relative</button><button aria-pressed="false" id="absolute">Time</button></div></div>
<p class="fixture">{case['fixture']}</p>
<div class="legend"><span class="blue">● {case['left']}</span><span class="red">◆ {case['right']}</span></div>
<p class="delta-key">Median time for {case["left"]} compared with {case["right"]}</p><div id="plot" data-series="{packed}"></div><p id="scale-note"></p>
<p>{case['result']}</p>
<details open><summary>All native times</summary>
<div class="scroll" tabindex="0" role="region" aria-label="Recorded times">
<table><thead><tr><th>{case['scale']}</th><th>{case['left']}</th><th>{case['right']}</th><th>Median difference</th></tr></thead><tbody>{''.join(table)}</tbody></table></div>
<p class="note">Medians and full ranges over eight alternating rounds. Differences compare the first method with the second. Times include synthetic input generation. These fixed runs are independent of the live controls above.</p>
<a href="method.html">Machine and timing method</a> · <a href="native.json">All samples</a></details></section>"""


def detail(i,c):
    proof=LINKS[c['slug']]
    if i==0:proof=LINKS['score-race']+' · '+proof
    return frame(c["title"],f"""
<div class="eyebrow"><a href="index.html">Experiments</a> / {c['topic']} · {c['code']}</div>
<h1>{c['title']}</h1><p class="lead">{c['intro']}</p>
<p class="read-result">{proof}</p>
<noscript>Enable JavaScript for the live controls. The measurements and methods below are available without it.</noscript>
<section id="experiment" data-task="{i}" aria-label="Interactive comparison">
<div class="controls">{controls(c)}<button id="reset">Reset</button></div>
<div class="outcome" aria-live="polite"><div id="diagram"></div><div id="decision"><p>{c['takeaway']}</p></div></div>
<div class="run"><button id="run">Run in this browser</button><div id="status" role="status">WebAssembly · runs locally</div></div>
<div id="live" hidden></div></section>
<div class="guide"><div><h2>How the comparison works</h2><p>{c['method']}</p><p>{c['example']}</p>
<p class="source"><a href="{c['src']}">Rust source</a></p>
</div><aside><b>Limits</b><p>{c['limit']}</p></aside></div>
{chart(i,c)}""")


def method():
    return frame("Measurement method",f"""
<div class="eyebrow"><a href="index.html">Experiments</a> / Method</div>
<article><h1>What the clocks measure</h1>
<p class="lead">Compare measurements within one study. Check the input size, output and timing boundary before interpreting a ratio. The blue circle marks the featured method. A rust diamond marks its comparison.</p>
<h2>How to read the timing charts</h2>
<p>The <a href="index.html#native-studies">recorded studies</a> use pinned native runs. Each chart reports one elapsed time per batch or call as labelled. Switch to relative time to divide both medians by the first. The whiskers span all rounds. These ranges measure timing variation, not statistical uncertainty.</p>
<p>See each study for the cost of setup, the source of its inputs and the guarantees required from each implementation. An estimate with a larger error, a partial decision and an exact solver perform different work. The quadrature chart compares the same procedure at two sample sizes. External package measurements have their own replay commands.</p>
<p>Eleven studies share a <a href="../native-experiments/README.md">native replay guide</a>. The fixed-load sketch and backup-channel examples use the shared harness below.</p>
<h2>Shared Rust measurements</h2>
<p>One logical CPU ({DATA['core']}) on an {escape(DATA['cpu'])}, Linux {DATA['platform']}. The compiler was {DATA['rust']}, optimization level 3, targeting the native CPU. These are standalone implementations. They use fixed-size scratch arrays.</p>
<p>The timer includes generating the input, executing the chosen algorithm and writing four 64-bit words in memory. It excludes compilation, process startup, text output and correctness checks. The two versions warm up once. Their execution order reverses on each of eight rounds. Each plotted point is the median time per call. Whiskers span the full range. When the ranges overlap we leave speed undecided.</p>
<h2>In your browser</h2>
<p>A dedicated worker loads the WebAssembly module only when you run an example. No observations leave your browser. Five rounds alternate the two methods after a warm-up. The time includes reading each answer through the WebAssembly interface. It excludes loading and compiling the module and rendering the page. Your machine, browser and timer resolution affect the result. Native timings are kept separate.</p>
<h2>Checks and interpretation</h2>
<p>The order-statistic controls must agree with sorting. The matching rules can differ, so simulated means are checked against exact probabilities. The two duel simulations must agree on pair draws and how often the first label wins. Repetition measures timing variability on one input, not uncertainty in the underlying statistical model.</p>
<p class="source"><a href="README.md">Replay guide</a> · <a href="replay.py">Build and check</a> · <a href="timing.rs">Native timer</a> · <a href="tests.rs">Checks</a> · <a href="native.json">Raw timings</a> · <a href="hashes.json">File hashes</a></p>
</article>""")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    from studies import render
    render(ROOT,frame,args.check,LINKS)
    pages={"index":home(),"method":method()}
    for i,c in enumerate(EXPERIMENTS):
        pages[c["slug"]]=detail(i,c)
    for slug,html in pages.items():
        path=ROOT/(slug+".html")
        if args.check:
            if html!=path.read_text():
                raise SystemExit(f"Stale {path.name}")
        else:
            path.write_text(html)
    print(len(pages),"pages")

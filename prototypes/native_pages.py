"""Render the static native pages with markdown-it-py 4.3.0."""
import argparse
from collections import defaultdict
import csv
from html import escape
import json
import re
from statistics import median

from markdown_it import MarkdownIt
from pages import frame, time, ROOT, DATA
from native_cases import STUDIES

NATIVE = ROOT.parent / "native-experiments"
MD = MarkdownIt("commonmark", {"html":False}).enable("table")


from pages import measurements, timing_delta, headline, LINKS
from context import METHODS, NATIVE_CONTEXT, TITLES

def chart(study):
    samples = measurements(study)
    left,_,right,_=study.arms
    blue,red=METHODS[study.slug]
    table,points=[],[]
    for key,label in study.rows:
        p,q=key if isinstance(key,tuple) else (key,key)
        a,b=samples[p,left],samples[q,right]
        assert len(a)==len(b)>=8 and min(a+b)>0
        times=[[min(v),median(v),max(v)] for v in (a,b)]
        points.append([label,*times])
        cells="".join(f'<td data-label="{escape(name)}">{time(v[1])}<small>{time(v[0])} – {time(v[2])}</small></td>'
                      for name,v in zip([blue,red],times))
        table.append(f'<tr><th scope="row">{escape(label)}</th>{cells}<td data-label="Median difference">{timing_delta(*times)}</td><td data-label="Rounds">{len(a)}</td></tr>')
    packed=escape(json.dumps(points,separators=(",",":")),quote=True)
    return f"""<section class="measure" aria-labelledby="native">
<div class="chart-title"><div><div class="kicker">Single core · Native measurements</div>
<h2 id="native">{escape(study.problem)}</h2></div>
<div class="switch" role="group" aria-label="Time units"><button aria-pressed="false" id="relative">Relative</button><button aria-pressed="true" id="absolute">Time</button></div></div>
<div class="legend"><span class="blue">● {escape(blue)}</span><span class="red">◆ {escape(red)}</span></div>
<div id="plot" data-series="{packed}"></div><p id="scale-note"></p>
<p>{escape(study.note)}</p>
<details open><summary>Median and full range</summary>
<div class="scroll" tabindex="0" role="region" aria-label="Timing comparison"><table>
<thead><tr><th scope="col">{escape(study.problem)}</th><th scope="col">{escape(blue)}</th><th scope="col">{escape(red)}</th><th scope="col">Median difference</th><th scope="col">Rounds</th></tr></thead>
<tbody>{''.join(table)}</tbody></table></div></details></section>"""


def allocation_report(slug):
    fixtures = {
        "attention": "A two-dimensional summary at tolerance 10⁻⁶, followed by an insertion, a query and a deletion.",
        "duels": "64 simulations per method on 64 items at strength ratio 4.",
        "filter": "A dense model with 384 states reduced to 96, then 1,024 observations.",
        "laplace": "W = 192 with three front-loaded batches, followed by one surface query at (0.2, 0.3).",
        "network": "One prepared market with ten vertices, 32 links and a two-link failure budget.",
        "overlap": "Two arrays of 1,024 quantized values, with the second shifted by 23 positions. The layout uses the eight-bit split rule.",
        "phasors": "The Rust symmetric recurrence through order 100,000 with four copies of each of two lengths. Output and state buffers are supplied.",
        "quadrature": "512 sorted angles and order eight. The solve reuses the prepared workspace.",
        "randomization": "120 units with 60 responders for the risk calculation.",
        "reconstruction": "1,024 trials and a 24-row search buffer. The radius step starts with an empty cache. Checking is separate.",
        "word-risk": "The first source pair at length 28, including both tree builds and their traversal.",
    }
    with (NATIVE/"allocations.csv").open() as stream:
        rows = [row for row in csv.DictReader(stream) if row["study"] == slug]
    assert rows
    table = ["| Operation | Requests | Bytes requested |", "|---|---:|---:|"]
    for row in rows:
        name = row["operation"].replace("_", " ").capitalize()
        table.append(f'| {name} | {int(row["requests"]):,} | {int(row["requested_bytes"]):,} |')
    return "\n\n".join([
        "## Rust heap requests",
        fixtures[slug],
        "\n".join(table),
        "This separate run counts Rust allocation requests for each listed operation. "
        "The byte total excludes the stack and counts the full new size on reallocation. "
        "Zero applies only to the measured call with its inputs ready. "
        "[Audit source](../native-experiments/allocations.rs) · "
        "[All counts](../native-experiments/allocations.csv) · "
        "[Checksums](../native-experiments/allocations.sha256)",
    ])


def report(study):
    if study.special:
        raw=(ROOT/"README.md").read_text()
        body=raw.split("### Native studies")[1].split("\n## ",1)[0].split("- **")[study.special-3]
        body=body.split("**",1)[1].strip().replace("\n  "," ")
        if study.special==4:
            body+="\n\nAt 16,384 buckets the low and high groups made 364 and 393 errors out of 8,192 trials each. At 65,536 buckets the counts were three and four."
        else:
            body+="\n\nAt t = 1/10 and a gap target of 1/40, channel C alone costs 2. For one failure, buy A and C for 5. The expected pre-failure label fraction increases twelvefold."
        files=["README.md","native.json","hashes.json","replay.py",
               *(["overlap.rs","overlap.jsonl","sweep.rs"] if study.special==4 else ["channels.rs","channels/tests.rs"])]
        prefix=""
        citation="Native clocks include generated inputs. See the replay guide for definitions."
    else:
        directory=NATIVE/study.slug
        body=(directory/"README.md").read_text().split("\n",1)[1].strip()
        body=re.sub(r"\(\.\./\.\./chapters/[^/]+/([^/]+)/[^)]+\)",r"(../chapter/\1/)",body)
        files=["README.md","time.csv","result.csv","manifest.json","main.rs","bench.rs","tests.rs"]
        files.extend(sorted(f.name for f in directory.iterdir() if f.is_file() and f.name not in files))
        prefix=f"../native-experiments/{study.slug}/"
        body += "\n\n" + allocation_report(study.slug)
        cpu=json.loads((directory/"manifest.json").read_text())["cpu"]
        citation=f"{escape(cpu)} · Rust 1.100.0 · <a href='../native-experiments/README.md'>Native replay guide</a> · <a href='../native-experiments/replay.py'>Replay script</a>"
    content=MD.render(body)
    content=re.sub(r' style="text-align:[^"]+"','',content)
    # Route chapter references in existing evidence to the same interactive text.
    content=re.sub(r'href="\.\./chapter/([^/]+)/"',lambda m:'href="../read.html?c='+re.search('data-chapter="([^"]+)"',(ROOT.parent/'chapter'/m[1]/'index.html').read_text())[1]+'"',content)
    def mobile(match):
        html=match.group()
        headings=re.findall(r"<th>(.*?)</th>",html)
        labels=iter(headings*(html.count("<tr>")-1))
        return re.sub(r"<td>",lambda _:f'<td data-label="{escape(next(labels))}">',html)
    content=re.sub(r"<table>.*?</table>",mobile,content,flags=re.S)
    links="".join(f'<a href="{prefix}{escape(f)}">{escape(f)}</a>' for f in files)
    return f"""<article class="record"><h2>Study and controls</h2>{content}
<h2 id="files">Source and evidence</h2><p>{citation}</p><p class="files">{links}</p></article>"""


def detail(study):
    purpose,method=NATIVE_CONTEXT[study.slug]
    reading=LINKS[study.slug]
    if study.slug=='duels':reading+=' · '+LINKS['duel-cost']
    if study.slug=='quadrature':reading+=' · '+LINKS['circle']
    return frame(TITLES[study.slug],f"""
<div class="overview"><div><div class="eyebrow"><a href="index.html#native-studies">Experiments</a> · {escape(study.topic)}</div>
<h1>{TITLES[study.slug]}</h1><p class="lead">{purpose}</p>
<p>{method}</p><p class="read-result">{reading}</p></div>
<aside class="highlight">{headline(study)}<p>{escape(study.featured)} {escape(study.unit)}</p>
<p><a href="#files">Source and evidence ↓</a></p></aside></div>
{chart(study)}{report(study)}""")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    for study in STUDIES:
        path=ROOT/f"native-{study.slug}.html"
        text=detail(study)
        if args.check:
            if path.read_text()!=text:
                raise SystemExit(f"Stale {path.name}")
        else:
            path.write_text(text)
    print(len(STUDIES),"native pages")

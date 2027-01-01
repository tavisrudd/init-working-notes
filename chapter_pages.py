"""Write the entry page of each listed chapter: chapter/SLUG/index.html.

A page holds its address, title and summary, for search engines and link previews. chapter.js fills in the
rest in the browser from the published files of the chapter. So a page changes only with its title or summary,
or with the template below, and a page that has not changed is not written.
"""
from html import escape
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PAGES = 'https://tavisrudd.github.io/init-working-notes/'
SITE = 'https://tavisrudd.github.io/math-papers-summary/'
SYNTHESIS = 'syntheses-and-compressions'
# The policy and the hashes are those of read.html. The base lets the page use the same addresses as the others.
PAGE = '''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'self' {site}assets/; style-src 'self' {site}assets/ 'unsafe-inline'; font-src 'self' {site}assets/; img-src 'self' data:; connect-src 'self'; base-uri 'self'; form-action 'none'">
<meta name="referrer" content="strict-origin-when-cross-origin">
<base href="../../">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title} · Working Notes</title>
<meta name="description" content="{summary}">
<meta name="author" content="Tavis Rudd">
<meta property="og:type" content="article">
<meta property="og:title" content="{title}">
<meta property="og:description" content="{summary}">
<meta property="og:url" content="{pages}chapter/{slug}/">
<link rel="canonical" href="{pages}chapter/{slug}/">
<link rel="icon" href="data:,">
<link rel="stylesheet" href="{site}assets/fonts.css">
<link rel="stylesheet" href="{site}assets/package/dist/katex.min.css" integrity="sha384-5TcZemv2l/9On385z///+d7MSYlvIEw9FuZTIdZ14vJLqWphw7e7ZPuOiCHJcFCP" crossorigin="anonymous">
<link rel="stylesheet" href="site.css">
<script src="site.js"></script>
<script defer src="{site}assets/package/dist/katex.min.js" integrity="sha384-cMkvdD8LoxVzGF/RPUKAcvmm49FQ0oxwDF3BGKtDXcEc+T1b2N+teh/OJfpU0jr6" crossorigin="anonymous"></script>
<script defer src="read.js"></script>
<script defer src="chapter.js"></script>
</head>
<body>
<header><div class="bar"><a class="brand" aria-label="Hard Problems over Hidden Structure" href="{site}"><span>Hard Problems</span><em>Hidden Structure</em></a>
<nav><a href="{site}discover/">Discover</a><a href="{site}papers/">Papers</a><a href="{site}visual-guides/">Visual Guides</a><a href="{site}docs/">Atlas</a><a aria-current="page" href="./">Working Notes</a><a href="https://tavisrudd.github.io/ergodis/">Ergodis ↗</a></nav>
<button id="theme" aria-label="Switch colour theme">◐ Carbon</button></div></header>
<main data-chapter="{part}/{slug}"><article class="reading">
<p class="eyebrow"><a id="place" href="./">Working Notes</a></p>
<h1>{title}</h1>
<p class="paper-actions"><a href="read.html?c={part}/{slug}">Read Interactively&nbsp;→</a><span><a id="pdf" href="{pdf}">PDF</a> · <a href="assembled/{part}/{slug}.tex">TeX</a> · <a href="theorems.html#{slug}">Table of theorems</a></span></p>
<p class="record" id="record">Working Notes</p>
<p class="record">A working note: proved and checked by AI systems, not yet fully reviewed by the author. <a href="about.html">How it is checked →</a></p>
<p id="summary">{summary}</p>
<div id="live"></div>
</article></main>
<footer><a href="{site}">Tavis Rudd · Mathematics</a>
<a href="https://github.com/tavisrudd/init-working-notes">GitHub ↗</a></footer>
</body>
</html>
'''


def load(path):
    return json.loads((ROOT / path).read_text(encoding='utf-8'))


def pages():
    """The pages of the chapters that the volume lists, by path."""
    found = {}
    for part in load('volume.json')['parts']:
        for slug in load(f'chapters/{part}/part.json')['chapters']:
            meta = load(f'chapters/{part}/{slug}/chapter.json')
            pdf = f'preprints/{slug}.pdf' if part == SYNTHESIS else f'{part}.pdf'
            found[f'chapter/{slug}/index.html'] = PAGE.format(
                site=SITE, pages=PAGES, part=part, slug=slug, pdf=pdf, title=escape(meta['title']), summary=escape(meta['summary']))
    return found


if __name__ == '__main__':
    made, written = pages(), 0
    for name, page in made.items():
        path = ROOT / name
        if not path.is_file() or path.read_text(encoding='utf-8') != page:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(page, encoding='utf-8')
            written += 1
    print(f'chapter pages: {written} of {len(made)} written')
    # An address that was published stays, so a page without a chapter is for a person to settle.
    if extra := sorted(p.parent.name for p in ROOT.glob('chapter/*/index.html') if f'chapter/{p.parent.name}/index.html' not in made):
        print('pages of chapters that are not listed: ' + ', '.join(extra))

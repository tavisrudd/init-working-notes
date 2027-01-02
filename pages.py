"""README.md and index.html. web_pages() of build.py runs this file and gives it the names of build.py that it uses.

It stands apart from build.py because the saved builds of the PDFs depend on that file. A change here compiles nothing.
"""
import html
import re

PREPRINTS = 'https://tavisrudd.github.io/math-papers-summary/papers/'
README_BLOCK = r'(<!-- generated: {} -->\n).*?(<!-- end -->)'


def part_id(volume, part):
    """The place of a part in index.html. site.js opens the part that an address names."""
    return f'part-{letter(volume, part.name).lower()}'


def readme(volume, parts, text):
    """README.md with its marked blocks brought up to date."""
    doi, blocks = volume['doi'], {}
    badge = ''
    if doi:
        badge = (f'[![DOI](https://img.shields.io/badge/DOI-{doi.replace("/", "%2F")}-blue.svg)](https://doi.org/{doi}) · '
                 f'Originally published {volume["first_date"]} ([{volume["first_doi"]}](https://doi.org/{volume["first_doi"]}))\n\n')
    # The links lead to the site. The short contents: each part with its number of chapters, its list there and its PDF.
    headings = {part.name: f'Part {letter(volume, part.name)}. {part.meta["title"]}' for part in parts}
    chapters_in = lambda n: f'{n} chapter' + ('' if n == 1 else 's')
    blocks['files'] = (f'**[Read the notes online →]({PAGES})** · **[Search the table of theorems]({PAGES}theorems.html)** · '
                       f'**[Algorithmic and complexity bounds]({PAGES}bounds.html)** · **[Algorithm experiments]({PAGES}prototypes/)**\n\n') + ''.join(
        f'- **[{headings[part.name]}]({PAGES}#{part_id(volume, part)})** · {chapters_in(len(part.chapters))}'
        + ('\n' if part.name == SYNTHESIS else f' · [PDF]({PAGES}{part.name}.pdf)\n')
        for part in parts) + f'\n{chapters_in(sum(len(part.chapters) for part in parts))} in all.\n'
    blocks['header'] = f'# {volume["title"]}\n\n{badge}Tavis Rudd · Working notes · {volume["date"]}\n'
    # The chapters are listed below it, so the opening paragraph does not repeat them.
    blocks['summary'] = volume['summary'] + '\n'
    listing = []
    for part in parts:
        listing.append(f'### {headings[part.name]}\n\n' + ''.join(
            f'{n}. **[{c.meta["title"]}]({PAGES}chapter/{c.slug}/).** {c.meta["summary"]}'
            # The entry page of a chapter has its PDF. Part Z has no PDF of its own above, so its chapters name theirs.
            + (f' [PDF]({PAGES}{chapter_target(part, c)})\n' if part.name == SYNTHESIS else '\n')
            for n, c in enumerate(part.chapters, 1)))
    blocks['chapters'] = '\n'.join(listing)
    blocks['disclosure'] = disclosure()
    blocks['citation'] = (f'Tavis Rudd, *{volume["title"]}*, working notes, {volume["date"]}'
                          + (f', DOI [{doi}](https://doi.org/{doi})' if doi else '') + '.\n')
    for name, body in blocks.items():
        text, count = re.subn(README_BLOCK.format(name), lambda m: m[1] + body + m[2], text, flags=re.S)
        if count != 1:
            raise Problem(f'README.md needs one block marked generated: {name}')
    return text


def index_page(volume, parts):
    """The page at the address of the repository: the files, and the chapters of each."""
    say, items = html.escape, []
    site = 'https://tavisrudd.github.io/math-papers-summary/'
    total = sum(len(part.chapters) for part in parts)
    for part in parts:
        mark = letter(volume, part.name)
        part_title = f'Part {mark}. {part.meta["title"]}'
        count = f'{len(part.chapters)} chapter' + ('' if len(part.chapters) == 1 else 's')
        pdf_link = '' if part.name == SYNTHESIS else f'<a class="group-page" href="{part.name}.pdf">PDF ↗</a>'
        about = f'<p class="part-subjects">{say(part.meta["subjects"][:1].upper() + part.meta["subjects"][1:])}.</p>\n' if part.meta.get('subjects') else ''
        rows = []
        for idx, c in enumerate(part.chapters, 1):
            code = f'{mark}{idx}'
            title = c.meta['title']
            summary = c.meta['summary']
            ab = (c.meta.get('abstract') or summary).strip()
            kw = ', '.join(c.meta.get('keywords', []))
            href = chapter_target(part, c)
            rows.append(
                '<div class="entry">'
                f'<a class="row" href="{href}" data-code="{code}" data-part="{say(part_title)}" '
                f'data-title="{say(title)}" data-slug="{say(c.slug)}" '
                f'data-summary="{say(summary)}" data-abstract="{say(ab)}" data-keywords="{say(kw)}">'
                f'<span class="code">{code}</span><span>{say(title)}</span></a>'
                f'<details class="chapter-more"><summary>Abstract</summary>'
                f'<div class="more-body"><p>{say(summary)}</p>'
                + (f'<div class="meta">Keywords: {say(kw)}</div>' if kw else '')
                + '</div></details></div>\n'
            )
        items.append(
            f'<div class="group-row" id="{part_id(volume, part)}"><details class="paper-group">'
            f'<summary><span>{say(part_title)}</span><small>{count}</small></summary>\n'
            f'{about}<div class="listing">\n' + ''.join(rows) + '</div>\n</details>'
            f'{pdf_link}</div>\n'
        )
    doi = f' · <a href="https://doi.org/{volume["doi"]}">doi:{volume["doi"]}</a>' if volume['doi'] else ''
    return (
        '<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
        # The same policy and hashes stand in read.html, bounds_index.py, chapter_pages.py and theorem_index.html.in.
        f'<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; script-src \'self\' {site}assets/; '
        f'style-src \'self\' {site}assets/ \'unsafe-inline\'; font-src \'self\' {site}assets/; img-src \'self\' data:; '
        'connect-src \'self\'; base-uri \'none\'; form-action \'none\'">\n'
        '<meta name="referrer" content="strict-origin-when-cross-origin">\n'
        '<meta name="viewport" content="width=device-width,initial-scale=1">\n'
        f'<title>{say(volume["title"])} · Tavis Rudd</title>\n'
        '<link rel="icon" href="data:,">\n'
        f'<link rel="stylesheet" href="{site}assets/fonts.css">\n'
        '<link rel="stylesheet" href="site.css">\n'
        f'<link rel="stylesheet" href="{site}assets/package/dist/katex.min.css" integrity="sha384-5TcZemv2l/9On385z///+d7MSYlvIEw9FuZTIdZ14vJLqWphw7e7ZPuOiCHJcFCP" crossorigin="anonymous">\n'
        f'<script defer src="{site}assets/package/dist/katex.min.js" integrity="sha384-cMkvdD8LoxVzGF/RPUKAcvmm49FQ0oxwDF3BGKtDXcEc+T1b2N+teh/OJfpU0jr6" crossorigin="anonymous"></script>\n'
        f'<script defer src="{site}assets/package/dist/contrib/auto-render.min.js" integrity="sha384-hCXGrW6PitJEwbkoStFjeJxv+fSOOQKOPbJxSfM6G5sWZjAyWhXiTIIAmQqnlLlh" crossorigin="anonymous"></script>\n'
        '<script src="site.js"></script>\n'
        '</head>\n<body>\n'
        f'<header><div class="bar"><a class="brand" aria-label="Hard Problems over Hidden Structure" href="{site}">'
        '<span>Hard Problems</span><em>Hidden Structure</em></a>\n'
        f'<nav><a href="{site}discover/">Discover</a><a href="{site}papers/">Papers</a>'
        f'<a href="{site}visual-guides/">Visual Guides</a><a href="{site}docs/">Atlas</a>'
        '<a aria-current="page" href="./">Working Notes</a>'
        '<a href="https://tavisrudd.github.io/ergodis/">Ergodis ↗</a></nav>\n'
        '<button id="theme" aria-label="Switch colour theme">◐ Carbon</button></div></header>\n'
        '<main>\n'
        f'<div class="eyebrow">Working Notes · {total} chapters</div>\n'
        f'<h1>{say(volume["title"])}</h1>\n'
        f'<p class="meta-line">Tavis Rudd · {say(volume["date"])} · {say(volume["version"])}{doi}</p>\n'
        # The same words open README.md. about.html has the whole text.
        '<p class="lead">These notes are the first output of my “gem mining” research swarm: many AI agents, working under my direction, '
        'that search mathematics for beautiful new results and prove them. We want explanatory reach and synthesis, so we look above all '
        'for bridges between fields, and push each find through multiple rounds for its latent headline. '
        'The notes are a new step between initial research and a finished preprint, and I have not yet '
        'reviewed every chapter myself. <a href="about.html">What we look for, and how a chapter is checked →</a></p>\n'
        f'<p class="lead">{say(volume["summary"])}</p>\n'
        '<div class="actions">'
        '<a href="theorems.html">Search the table of theorems →</a>'
        '<a href="bounds.html">Algorithmic &amp; complexity bounds →</a>'
        '<a href="prototypes/">Algorithm experiments →</a>'
        f'<a href="{PREPRINTS}">Browse the finished preprints →</a>'
        '</div>\n'
        '<p class="note-banner"><strong>More than 100 finished preprints are published separately.</strong> '
        'These working notes are in addition to them. Hover over any chapter title to preview its abstract.</p>\n'
        '<div class="paper-tools">'
        '<button type="button" id="toggle-parts" hidden>Expand all</button>'
        '<label for="chapter-query" class="eyebrow">Search chapters</label>'
        '<input type="search" id="chapter-query" autocomplete="off" placeholder="Title, code, topic or keyword">'
        '<span id="chapter-count" role="status"></span>'
        '</div>\n'
        + ''.join(items) +
        '</main>\n'
        f'<footer><a href="{site}">Tavis Rudd · Mathematics</a>\n'
        '<a href="https://github.com/tavisrudd/init-working-notes">GitHub ↗</a></footer>\n'
        '</body>\n</html>\n'
    )

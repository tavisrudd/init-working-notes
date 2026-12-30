"""HTML edition of the PDF tables. Render the mathematical text once per chapter."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from html import escape
import json
from pathlib import Path
import re
import subprocess
from string import Template
import tempfile


def digest(data):
    return sha256(json.dumps(data, ensure_ascii=False).encode()).hexdigest()


def destinations(aux):
    # The third field (caption) can contain nested braces. Take the target
    # from the end of the record, including hyperref's actual counter name.
    return {label: (number, page, anchor) for label, number, page, anchor in re.findall(
        r'^\\newlabel\{([^{}]+)\}\{\{([^{}]*)\}\{(\d+)\}\{.*\}\{([^{}]+)\}\{\}\}$', aux, re.M)}


def convert(statements, macros):
    if not statements:
        return []
    source = macros + '\n\n' + '\n\n'.join(statements).replace(r'{\rm ab}', r'{\mathrm{ab}}')
    result = subprocess.run(['pandoc', '--sandbox', '--fail-if-warnings', '-f', 'latex',
                             '-t', 'html5', '--mathml', '--wrap=none'],
                            input=source, capture_output=True, text=True)
    if result.returncode:
        raise ValueError(result.stderr[:500])
    lines = result.stdout.splitlines()
    if len(lines) != len(statements) or any(not re.fullmatch('<p>.+</p>', l) for l in lines):
        raise ValueError('Expected one paragraph per theorem table entry')
    return [line[3:-4] for line in lines]


def shard(folder, environment, slug, statements, macros):
    # Typeset numbers used in the text are resolved before hashing. Page
    # offsets, chapter headings and volume versions cannot invalidate math.
    if folder:
        key = digest([environment, slug, statements])
        target = folder / key
        try:
            rows, seal = json.loads(target.read_text())
            if isinstance(rows, list) and len(rows) == len(statements) and seal == digest([key, rows]):
                return rows, True
        except (OSError, ValueError, TypeError):
            pass
    try:
        rows = convert(statements, macros)
    except ValueError as exc:
        raise ValueError(f'{slug}: {exc}') from exc
    if folder:
        with tempfile.NamedTemporaryFile('w', dir=folder, delete=False) as stream:
            json.dump([rows, digest([key, rows])], stream, ensure_ascii=False)
        Path(stream.name).replace(target)
    return rows, False


def pages(pdf):
    # A label can be written just before a page break. Use the physical page
    # of the PDF destination, which may differ from the auxiliary page.
    data = subprocess.check_output(['pdfinfo', '-dests', '-'], input=pdf).decode(errors='replace')
    return {name: page for page, name in re.findall(r'^\s*(\d+)\s+\[.*?\]\s+"(.*?)"', data, re.M)}


def render(volume, tables, auxes, pdfs, receipts):
    base = Path(__file__).parent
    folder = receipts / 'theorem-html' if receipts else None
    if folder:
        folder.mkdir(parents=True, exist_ok=True)
    macros = '\n'.join(re.findall(r'^\\newcommand\{\\(?:[QRCZE]|dd|ii)\}.*$',
                                  (base / 'preamble.tex').read_text(), re.M))
    version = subprocess.check_output(['pandoc', '--version'], text=True)
    environment = digest([Path(__file__).read_text(), version, macros])
    labels = {stem + '.pdf': destinations(aux) for stem, aux in auxes.items()}
    physical = {stem + '.pdf': pages(pdf) for stem, pdf in pdfs.items()}
    parts, kinds = {}, set()
    prepared = []
    total = 0
    for mark, title, pdf, slug, name, records in tables:
        parts[mark] = title
        lookup = labels[pdf]

        def resolve(match):
            number = lookup[match[2]][0]
            return '(' + number + ')' if match[1] == 'eqref' else number

        summaries = []
        for kind, label, local, statement, first in records:
            kinds.add(kind)
            summaries.append(re.sub(r'\\(eqref|ref)\{([^{}]+)\}', resolve, statement))
        prepared.append((slug, summaries))
        total += len(records)

    def run(job):
        return shard(folder, environment, *job, macros)

    with ThreadPoolExecutor(max_workers=4) as pool:
        converted = list(pool.map(run, prepared))
    if folder:
        print(f'Theorem table: {total} results, {sum(hit for rows, hit in converted)}/{len(tables)} chapters cached')
    groups = []
    positions = {}
    for (mark, title, pdf, slug, name, records), (texts, _) in zip(tables, converted):
        lookup = labels[pdf]
        positions[mark] = positions.get(mark, 0) + 1
        if pdf.startswith('preprints/'):
            code, target = f'{mark}{positions[mark]}', pdf
        else:
            code, _, dest = lookup['part:' + slug]
            target = f'{pdf}#page={physical[pdf][dest]}'
        heading = f'<span>{code}</span> <a href="{target}">{escape(name)}</a>'
        rows = [f'<tbody id="{slug}" data-part="{mark}"><tr><th colspan="3" scope="rowgroup">{heading}</th></tr>']
        for (kind, label, local, _, first), text in zip(records, texts):
            if label not in lookup or lookup[label][2] not in physical[pdf]:
                raise ValueError(f'{pdf}: missing PDF destination for {label}')
            number, _, anchor = lookup[label]
            page = physical[pdf][anchor]
            ident = escape(slug + '--' + local)
            rows.append(f'<tr id="{ident}" data-kind="{kind}"><td>'
                        f'<a href="{pdf}#nameddest={escape(anchor)}">{kind} {escape(number)}</a>'
                        f'<a class="page" href="{pdf}#page={page}">PDF · p. {page}</a></td>'
                        f'<td><div class="statement">{text}</div></td><td>{escape(first)} <a class="link" aria-label="Link to this row" href="#{ident}">#</a></td></tr>')
        groups.append('\n'.join(rows) + '</tbody>')

    def options(items):
        return ''.join(f'<option value="{key}">{escape(value)}</option>' for key, value in items)

    return Template((base / 'theorem_index.html.in').read_text()).substitute(
        title=escape(volume['title']), version=escape(volume['version']), total=f'{total:,}',
        parts=options((key, key + ' · ' + name) for key, name in parts.items()),
        kinds=options((kind, kind) for kind in sorted(kinds)), groups='\n'.join(groups))

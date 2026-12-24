"""Assemble and build the volume, one part of it, or one chapter alone.

  python3 build.py chapter PART/SLUG [--source DIR] [--pdf FILE]
  python3 build.py part PART [--pdf FILE]     one part with its table and sources
  python3 build.py update                     assemble every part and rebuild main.pdf
  python3 build.py check [--draft]            compare the tracked files with a fresh build

The volume has parts, and each part has chapters. chapters/PART/part.json gives
the title and the chapter order of a part, and chapters/PART/introduction.tex its
paragraph in the introduction of the volume, which names chapters by \\ref{part:SLUG}. Any selection of chapters builds: the
abstract, contents, keywords and table come from the listed chapters. A chapter is a directory
chapters/PART/SLUG with chapter.json, chapter.tex, symbols.tex and refs.bib, and
optionally macros.tex, further TeX files, figures/ and verification/. Labels,
symbol scopes and citation keys are local to the chapter. Assembly adds the slug
to each. It writes everything in assembled/, notation/symbols.tex, .zenodo.json and
the marked blocks of README.md. Nobody edits these by hand. They are tracked, so the
volume builds with LaTeX and BibTeX alone. Only the standard library is used.

Reports on the whole volume name parts, chapters and kinds of problem, and never
quote text. Build the part or the chapter alone for the details.

The version is in volume.json. released.json records, for each theorem listed in
a chapter.json, the version and date of its first release and a hash of its
statement. A released statement cannot change without an entry that says what
changed. In a repository of its own, the version must also match the Git tag.
"""
import argparse
import collections
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import string
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
SEP = '--'
DETAILS = False  # set by the commands for one chapter or one part
KINDS = 'theorem|proposition|lemma|corollary|conjecture|definition|remark|example'
CITE = r'(\\(?:ReaderCites|cite[tp]?(?:\[[^\]]*\]){0,2})\{)([^}]*)\}'
LABELLED = (r'(\\(?:label|ref|eqref|pageref|autoref|uses|proves|ReaderFocus|ReaderPartOf|ReaderScope)\{)'
            r'([^}]*)\}')
REQUIRED = ('slug', 'title', 'summary', 'abstract', 'subject', 'keywords', 'theorems', 'related_dois', 'paper_alias')
PART_REQUIRED = ('part', 'title', 'chapters')
NAME = re.compile(r'[a-z0-9]+(-[a-z0-9]+)*')
SYMBOL_HEAD = ('% \\ReaderSymbol{scope}{spelling}{name}{type}{meaning}{limits}{source label}\n'
               '% \\ReaderAlias{scope}{spelling}{other spellings, separated by commas}\n'
               '% \\ReaderUse{new scope}{original scope}{spelling}\n')


class Problem(Exception):
    pass


def detail(text):
    return text if DETAILS else 'build that part or chapter alone for the details'


def load_json(path):
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError) as error:
        raise Problem(f'{path}: {error}') from None


def fields(meta, required, where):
    missing, extra = sorted(set(required) - set(meta)), sorted(set(meta) - set(required))
    if missing or extra:
        raise Problem(f'{where}: missing fields {missing}, unexpected fields {len(extra)}')


def plain(text, where):
    """Titles and summaries also go to the README and the deposit, so they hold no markup."""
    if not text.strip() or re.search(r'[\\\\${}<>|*_#]', text):
        raise Problem(f'{where}: must be plain Unicode text without TeX or Markdown')


def strip_comments(text):
    text = re.sub(r'(?m)^[ \t]*%[^\n]*\n', '', text)
    return re.sub(r'(?<!\\)%[^\n]*', '%', text)


def expand(path, folder):
    """The text of a chapter file with its \\input files in place."""
    if not path.is_file():
        raise Problem(f'missing {path}')
    def one(match):
        name = match[1] if match[1].endswith('.tex') else match[1] + '.tex'
        return expand(folder / name, folder).rstrip('\n')
    return re.sub(r'\\input\{([^}]*)\}', one, strip_comments(path.read_text()))


def bib_entries(path):
    text, found = path.read_text() if path.is_file() else '', {}
    for match in re.finditer(r'@(\w+)\{([^,\s]+)', text):
        depth = 0
        for end in range(text.index('{', match.start()), len(text)):
            depth += {'{': 1, '}': -1}.get(text[end], 0)
            if not depth:
                break
        else:
            raise Problem(f'{path}: unbalanced entry: ' + detail(match[2]))
        if match[2] in found:
            raise Problem(f'{path}: duplicate key: ' + detail(match[2]))
        found[match[2]] = text[match.start():end + 1]
    return found


def source_identities(entry):
    """The marks of a source. Two entries with a mark in common are the same source."""
    marks = []
    doi = re.search(r'\b(10\.\d{4,9}/[^\s},]+)', entry)
    if doi:
        marks.append('doi:' + doi[1].lower().rstrip('.'))
    arxiv = re.search(r'arXiv:\s*([\w.-]+/\d{7}|\d{4}\.\d{4,5})', entry)
    if arxiv:
        marks.append('arxiv:' + arxiv[1].lower())
    title = re.search(r'\btitle\s*=\s*[{"](.*?)[}"]\s*,?\s*\n', entry, re.S)
    year = re.search(r'\byear\s*=\s*[{"]?(\d{4})', entry)
    plain = re.sub(r'[^a-z0-9]', '', (title[1] if title else entry).lower())
    return marks + [f'title:{plain}:{year[1] if year else ""}']


def linked(entry):
    """Every arXiv number and DOI in a note as a link, all in one form."""
    if '\\href' in entry:
        return entry
    entry = re.sub(r'\\url\{https?://(?:dx\.)?doi\.org/([^}]*)\}', r'doi:\1', entry)
    entry = re.sub(r'\\url\{https?://arxiv\.org/abs/([^}]*)\}', r'arXiv:\1', entry)
    entry = re.sub(r'\bdoi:\s*(10\.\d{4,9}/[^\s},]+)', r'\\href{https://doi.org/\1}{\\path{doi:\1}}', entry)
    return re.sub(r'\barXiv:\s*((?:[\w.-]+/\d{7}|\d{4}\.\d{4,5})(?:v\d+)?)',
                  r'\\href{https://arxiv.org/abs/\1}{\\texttt{arXiv:\1}}', entry)


class Chapter:
    def __init__(self, part, slug):
        self.part, self.slug, self.name_in_volume = part, slug, f'{part}/{slug}'
        self.folder = ROOT / 'chapters' / part / slug
        if not NAME.fullmatch(part) or not NAME.fullmatch(slug):
            raise Problem(f'{part}/{slug}: names have lower-case letters, digits and single hyphens')
        self.meta = load_json(self.folder / 'chapter.json')
        fields(self.meta, REQUIRED, f'{part}/{slug}')
        if self.meta['slug'] != slug:
            raise Problem(f'{part}/{slug}: chapter.json has another slug')
        for key in ('title', 'summary'):
            plain(self.meta[key], f'{part}/{slug}: {key}')
        self.body = expand(self.folder / 'chapter.tex', self.folder).strip() + '\n'
        macros = self.folder / 'macros.tex'
        self.macros = strip_comments(macros.read_text()).strip() + '\n' if macros.is_file() else ''
        self.symbols = (self.folder / 'symbols.tex').read_text()
        self.bib = bib_entries(self.folder / 'refs.bib')
        found = re.findall(r'\\label\{([^}]*)\}', self.body)
        twice = sorted({k for k in found if found.count(k) > 1})
        bare = [k for k in found if not re.fullmatch(r'[a-z]+:[\w.-]+', k) or SEP in k]
        if twice or bare:
            raise Problem(f'{part}/{slug}: duplicate labels, or labels not of the form kind:name: ' + detail(f'{twice}, {bare}'))
        self.labels = set(found)
        self.statements = self.find_statements()
        for item in self.meta['theorems']:
            if set(item) != {'label', 'statement'} or item['label'] not in self.statements:
                raise Problem(f'{part}/{slug}: chapter.json lists something that is not a labelled statement: '
                              + detail(f'{item.get("label")!r}'))

    def find_statements(self):
        found = {}
        for match in re.finditer(r'\\begin\{(' + KINDS + r')\}(.*?)\\end\{\1\}', self.body, re.S):
            label = re.search(r'\\label\{([^}]*)\}', match[2])
            if label:
                found[label[1]] = re.sub(r'\s+', ' ', match[0]).strip()
        return found

    def statement_hash(self, label):
        return hashlib.sha256(self.statements[label].encode()).hexdigest()

    def digest(self):
        """Hash of every file of the chapter directory."""
        total = hashlib.sha256()
        for path in sorted(p for p in self.folder.rglob('*') if p.is_file() and '__pycache__' not in p.parts):
            total.update(str(path.relative_to(self.folder)).encode() + b'\0')
            total.update(hashlib.sha256(path.read_bytes()).digest())
        return total.hexdigest()

    def local(self, label):
        kind, name = label.split(':', 1)
        return f'{kind}:{self.slug}{SEP}{name}'

    def name(self, label):
        """Add the slug to a label of this chapter; leave labels of the volume alone."""
        proof = 'proof-' if label.startswith('proof-') else ''
        bare = label[len(proof):]
        return proof + self.local(bare) if bare in self.labels else label

    def labelled(self, text):
        """The text with the slug added to the labels it names."""
        return re.sub(LABELLED, lambda match: match[1] + ','.join(
            self.name(k.strip()) for k in match[2].split(',')) + '}', text)

    def listed_theorems(self):
        """The entries of the table of theorems, in the order of the text and so of the numbers."""
        return sorted(self.meta['theorems'], key=lambda item: self.body.index(f'\\label{{{item["label"]}}}'))

    def namespaced(self, keys):
        def cites(match):
            try:
                return match[1] + ','.join(keys[k.strip()] for k in match[2].split(',')) + '}'
            except KeyError as key:
                raise Problem(f'{self.name_in_volume}: refs.bib lacks a cited source: ' + detail(str(key))) from None
        text = re.sub(CITE, cites, self.labelled(self.body))
        return re.sub(r'(\\includegraphics(?:\[[^\]]*\])?\{)', rf'\1chapters/{self.part}/{self.slug}/', text)

    def namespaced_symbols(self):
        text = strip_comments(self.symbols)
        def scopes(match):
            return match[1] + self.name(match[2]) + '}'
        # First argument of each entry, second of \ReaderUse, last of \ReaderSymbol.
        text = re.sub(r'(\\Reader(?:Symbol|Alias|Use)\{)([^}]*)\}', scopes, text)
        text = re.sub(r'(\\ReaderUse\{[^}]*\}\{)([^}]*)\}', scopes, text)
        text = re.sub(r'(\{)((?:' + '|'.join(sorted(map(re.escape, self.labels), key=len, reverse=True))
                      + r'))\}(?=\s*(?:\\Reader|\Z))', scopes, text)
        return f'% {self.slug}\n' + text.strip() + '\n'

    def frontmatter(self):
        return '\\begin{abstract}\n' + self.meta['abstract'].strip() + '\n\\end{abstract}\n'

    def standalone(self, out):
        """Write the source of this chapter as a paper of its own."""
        out.mkdir(parents=True, exist_ok=True)
        volume = load_json(ROOT / 'volume.json')
        for name in ('preamble.tex', 'reader-annotations.tex'):
            shutil.copy(ROOT / name, out)
        for name in ('figures', 'verification'):
            if (self.folder / name).is_dir():
                shutil.copytree(self.folder / name, out / name, dirs_exist_ok=True)
        (out / 'notation').mkdir(exist_ok=True)
        (out / 'notation/symbols.tex').write_text(self.symbols)
        (out / 'refs.bib').write_text('\n\n'.join(map(linked, self.bib.values())) + '\n')
        (out / 'main.tex').write_text(
            '\\pdftrailerid{}\n\\documentclass[11pt]{article}\n\\input{preamble}\n' + self.macros
            + f'\\title{{{self.meta["title"]}}}\n\\author{{Tavis Rudd}}\n\\date{{{volume["date"]}}}\n'
            + '\\begin{document}\n\\maketitle\n' + self.frontmatter() + self.body
            + ('\\bibliographystyle{plainurl}\n\\bibliography{refs}\n' if re.search(CITE, self.body) else '')
            + '\\end{document}\n')


def merge_sources(chapters):
    """One entry per source over all chapters, and the key each chapter must use."""
    merged, seen, keys, notes = {}, {}, {}, []
    for chapter in chapters:
        used = {k.strip() for m in re.finditer(CITE, chapter.body) for k in m[2].split(',')}
        keys[chapter.slug] = {}
        for key, entry in chapter.bib.items():
            if key not in used:
                notes.append((chapter.part, f'{chapter.name_in_volume}: source {key} is not cited'))
                continue
            marks = source_identities(entry)
            first = next((seen[mark] for mark in marks if mark in seen), None)
            if first is None:
                first = f'{chapter.slug}{SEP}{key}'
                merged[first] = entry.replace('{' + key + ',', '{' + first + ',', 1)
            else:
                plain = lambda text: re.sub(r'\s+', '', re.sub(r'^@\w+\{[^,]*,', '', text)).lower()
                if plain(merged[first]) != plain(entry):
                    notes.append((chapter.part, f'{chapter.name_in_volume}: {key} is also cited by an earlier chapter, whose entry is used'))
            seen.update((mark, seen.get(mark, first)) for mark in marks)
            keys[chapter.slug][key] = first
    return merged, keys, notes


def released_versions(released, chapters, strict):
    """First version of each released theorem, and notes on changes since the release.

    Strict, as for a release and its check, it fails on a change that has no entry.
    """
    first, latest, notes = {}, {}, []
    for entry in released['theorems']:
        key = entry['chapter'], entry['label']
        first.setdefault(key, entry)
        latest[key] = entry
    current = {c.slug: c for c in chapters}
    for (slug, label), entry in latest.items():
        if slug not in current or label not in current[slug].statements:
            text = f'{entry["part"]}/{slug}: a released statement is missing from the volume'
        elif current[slug].statement_hash(label) != entry['sha256']:
            text = (f'{entry["part"]}/{slug}: a statement differs from the one released in {entry["version"]}. '
                    'The release must say what changed')
        else:
            continue
        if strict:
            raise Problem(text)
        notes.append((entry['part'], text))
    return first, notes


def record_release(volume, chapters, released, changes):
    """New released.json content. changes maps (slug, label) to a sentence."""
    latest = {(e['chapter'], e['label']): e for e in released['theorems']}
    entries, used = list(released['theorems']), set()
    for chapter in chapters:
        listed = [t['label'] for t in chapter.meta['theorems']]
        for label in listed + [k for s, k in latest if s == chapter.slug and k not in listed]:
            if label not in chapter.statements:
                raise Problem(f'{chapter.name_in_volume}: a released statement is missing')
            key, value = (chapter.slug, label), chapter.statement_hash(label)
            entry = dict(part=chapter.part, chapter=chapter.slug, label=label, sha256=value,
                         version=volume['version'], date=volume['date'])
            if key in latest and latest[key]['sha256'] != value:
                if not changes.get(key):
                    raise Problem(f'{chapter.name_in_volume}: a statement changed since {latest[key]["version"]}; say what changed')
                entry['change'] = changes[key]
                used.add(key)
                entries.append(entry)
            elif key not in latest:
                entries.append(entry)
    if set(changes) - used:
        raise Problem(f'{len(set(changes) - used)} --change entries match no changed statement')
    added = entries[len(released['theorems']):]
    old, new = released['version'], volume['version']
    if old:
        before, after = number(old), number(new)
        if after < before:
            raise Problem(f'version {new} is older than the released {old}')
        if added and (after[:2] <= before[:2] or after[2]):
            raise Problem(f'theorems were added or changed since {old}: use the next minor version, not {new}')
    return dict(version=new, theorems=entries)


def number(version):
    match = re.fullmatch(r'v(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)', version or '')
    if not match:
        raise Problem(f'{version!r} is not a version of the form vX.Y.Z')
    return tuple(map(int, match.groups()))


def unlisted(volume):
    """Directories under chapters/ that no list names. They must not be published."""
    found = []
    for folder in sorted(p for p in (ROOT / 'chapters').iterdir() if p.is_dir()):
        if folder.name not in volume['parts']:
            found.append(folder.name)
            continue
        listed = load_json(folder / 'part.json')['chapters']
        found += [f'{folder.name}/{p.name}' for p in sorted(folder.iterdir()) if p.is_dir() and p.name not in listed]
    return found


def check_release(volume, parts, released):
    """volume.json, released.json and the tag of this repository agree."""
    if released['version'] != volume['version']:
        raise Problem(f'released.json is at {released["version"]}, volume.json at {volume["version"]}')
    chapters = [c for part in parts for c in part.chapters]
    if record_release(volume, chapters, released, {}) != released:
        raise Problem('released.json does not list every theorem of this version')
    top = subprocess.run(['git', 'rev-parse', '--show-toplevel'], cwd=ROOT, capture_output=True, text=True)
    if top.returncode or Path(top.stdout.strip()).resolve() != ROOT:
        return
    if unlisted(volume):
        raise Problem(f'{len(unlisted(volume))} directories under chapters/ are not part of this release')
    def tags(*args):
        out = subprocess.run(['git', 'tag', *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout
        return {t for t in out.split() if re.fullmatch(r'v\d+\.\d+\.\d+', t)}
    here, known = tags('--points-at', 'HEAD'), tags('--list')
    if here and here != {volume['version']}:
        raise Problem(f'this commit is tagged {sorted(here)}, volume.json says {volume["version"]}')
    if not here and known and max(map(number, known)) >= number(volume['version']):
        raise Problem(f'{volume["version"]} is not above the last tag {max(known, key=number)}')


class Part:
    def __init__(self, name):
        self.name, self.folder = name, ROOT / 'chapters' / name
        if not NAME.fullmatch(name):
            raise Problem(f'{name}: names have lower-case letters, digits and single hyphens')
        self.meta = load_json(self.folder / 'part.json')
        fields({k: v for k, v in self.meta.items() if k != 'subjects'}, PART_REQUIRED, f'part {name}')
        if self.meta['part'] != name:
            raise Problem(f'part {name}: part.json has another name')
        plain(self.meta['title'], f'part {name}: title')
        plain(self.meta.get('subjects', 'none'), f'part {name}: subjects')
        if not (self.folder / 'introduction.tex').is_file():
            raise Problem(f'part {name}: no introduction.tex')
        self.introduction = strip_comments((self.folder / 'introduction.tex').read_text()).strip() + '\n'
        self.chapters = [Chapter(name, slug) for slug in self.meta['chapters']]
        if not self.chapters:
            raise Problem(f'part {name}: no chapters')

    def digest(self):
        """Hash of the part's own files and of its listed chapters."""
        total = hashlib.sha256()
        for path in (self.folder / 'part.json', self.folder / 'introduction.tex', self.folder / 'CHANGELOG.md'):
            if not path.is_file():
                raise Problem(f'part {self.name}: no {path.name}')
            total.update(path.read_bytes() + b'\0')
        for chapter in self.chapters:
            total.update(f'{chapter.slug} {chapter.digest()}\n'.encode())
        return total.hexdigest()


def load_parts(volume, only=None):
    names = volume['parts']
    if only and only not in names:
        # A part may be built before the volume lists it.
        names = names + [only]
    parts = [Part(name) for name in names if only in (None, name)]
    seen = {}
    for chapter in (c for part in parts for c in part.chapters):
        if chapter.slug in seen:
            raise Problem(f'the slug {chapter.slug} is used by parts {seen[chapter.slug]} and {chapter.part}')
        seen[chapter.slug] = chapter.part
    return parts


def letter(volume, part):
    """Parts are lettered in the order of volume.json, which only grows."""
    names = volume['parts']
    return string.ascii_uppercase[names.index(part) if part in names else len(names)]


def abstract(volume, parts):
    """The abstract of the volume: its opening and the subjects of the parts, on one page. A part without "subjects" in its
    part.json lists its chapter titles. The contents and the introduction list and describe the chapters."""
    return ' '.join([volume['summary']] + [
        f'Part {letter(volume, part.name)}, {part.meta["title"]}, '
        + (f'is about {part.meta["subjects"]}.' if part.meta.get('subjects')
           else 'has the chapters: ' + '; '.join(c.meta['title'] for c in part.chapters) + '.') for part in parts])


def describe(volume, parts):
    """The description of the deposit: one sentence or two on each listed chapter."""
    return ' '.join([volume['summary']] + [c.meta['summary'] for part in parts for c in part.chapters])


def disclosure():
    """The text of disclosure.tex, the one source for the PDF and the README."""
    match = re.fullmatch(r'\\section\*\{([^}]*)\}\s*(.*?)\s*', (ROOT / 'disclosure.tex').read_text(), re.S)
    if not match or re.search(r'[\\\\{}$%~]', match[1] + match[2]):
        raise Problem('disclosure.tex must be its section heading followed by plain text without TeX commands')
    return f'## {match[1]}\n\n{match[2]}\n'


PDF_URL = 'https://tavisrudd.github.io/init-working-notes/main.pdf'
README_BLOCK = r'(<!-- generated: {} -->\n).*?(<!-- end -->)'


def readme(volume, parts, text):
    """README.md with its marked blocks brought up to date."""
    doi, blocks = volume['doi'], {}
    badge = ''
    if doi:
        badge = (f'[![DOI](https://img.shields.io/badge/DOI-{doi.replace("/", "%2F")}-blue.svg)](https://doi.org/{doi}) · '
                 f'Originally published {volume["first_date"]} ([{volume["first_doi"]}](https://doi.org/{volume["first_doi"]}))\n\n')
    blocks['header'] = f'# {volume["title"]}\n\n{badge}Tavis Rudd · Working notes · {volume["date"]}\n'
    # The chapters are listed below it, so the opening paragraph does not repeat them.
    blocks['summary'] = volume['summary'] + '\n'
    listing = []
    for part in parts:
        listing.append(f'### Part {letter(volume, part.name)}. {part.meta["title"]}\n\n' + ''.join(
            f'{n}. **[{c.meta["title"]}]({PDF_URL}#page=@{c.slug}@).** {c.meta["summary"]}\n'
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


def deposit(volume, parts):
    """The Zenodo record: fixed fields from volume.json, the rest from the parts."""
    # The first two keywords of a chapter are its most important ones.
    keywords = list(dict.fromkeys(k for part in parts for c in part.chapters for k in c.meta['keywords'][:2]))
    record = dict(title=volume['title'], description='Working notes. ' + describe(volume, parts), **volume['deposit'])
    notes = record.pop('notes')
    return json.dumps(dict(record, keywords=keywords, notes=notes), indent=2, ensure_ascii=False) + '\n'


def theorem_table(chapters):
    """The table of theorems, from pairs of a heading and rows (name, statement, first version).

    While all first versions agree, one sentence gives the version. Otherwise a column does.
    """
    versions = {row[2] for _, rows in chapters for row in rows}
    widths, names = (31, 72, 39), ('Result', 'Statement', 'First version')
    before = ''
    if len(versions) == 1:
        widths, names = (31, 116), names[:2]
        before = f'\\noindent Every statement in the table first appeared in {versions.pop()}.\n\n'
    head = f'\\toprule\n{" & ".join(names)}\\\\\n\\midrule\n'
    span = f'\\multicolumn{{{len(names)}}}{{@{{}}p{{148mm}}@{{}}}}'
    body = '\\addlinespace\n'.join(
        f'{span}{{{heading}}}\\\\*\n' + ''.join(' & '.join(row[:len(names)]) + '\\\\[2pt]\n' for row in rows)
        for heading, rows in chapters)
    columns = ''.join(f'>{{\\raggedright\\arraybackslash}}p{{{width}mm}}' for width in widths)
    return (f'{before}\\begin{{longtable}}{{@{{}}{columns}@{{}}}}\n{head}\\endfirsthead\n'
            f'{span}{{\\emph{{Table of theorems, continued}}}}\\\\\n{head}\\endhead\n{body}\\bottomrule\n\\end{{longtable}}\n')


def assembly(mode='draft', released=None, only=None):
    """The generated files of the volume, as a map from path to text."""
    volume = load_json(ROOT / 'volume.json')
    number(volume['version'])
    released = released or load_json(ROOT / 'released.json')
    parts = load_parts(volume, only)
    chapters = [c for part in parts for c in part.chapters]
    sources, keys, notes = merge_sources(chapters)
    history = dict(released, theorems=[e for e in released['theorems'] if only in (None, e['part'])])
    first, changed = released_versions(history, chapters, mode == 'release')
    files, table, order, index = {}, [], [], []
    for part in parts:
        mark, title = letter(volume, part.name), part.meta['title']
        order.append(f'\\VolumePart{{{mark}}}{{{title}}}\n')
        index.append(f'\\subsection*{{Part {mark}. {title}}}\n\n{part.introduction}')
        for chapter in part.chapters:
            slug = chapter.slug
            files[f'assembled/{part.name}/{slug}.tex'] = (
                f'\\part{{{chapter.meta["title"]}}}\\label{{part:{slug}}}\n\\begingroup\n' + chapter.macros
                + chapter.frontmatter() + chapter.namespaced(keys[slug]) + '\\endgroup\n')
            # The first chapter starts on the page of the part title.
            order.append('\\clearpage\n' * (chapter is not part.chapters[0]) + f'\\input{{assembled/{part.name}/{slug}}}\n')
            rows = []
            for item in chapter.listed_theorems():
                entry = first.get((slug, item['label']), volume)
                kind = re.match(r'\\begin\{(\w+)\}', chapter.statements[item['label']])[1].capitalize()
                rows.append((f'{kind}~\\ref{{{chapter.local(item["label"])}}}', chapter.labelled(item['statement']),
                             f'{entry["version"]}, {entry["date"]}'))
            table.append((f'\\emph{{Chapter~\\ref{{part:{slug}}}. {chapter.meta["title"]}}}', rows))
    files['assembled/chapters.tex'] = ''.join(order)
    files['assembled/version.tex'] = (f'\\title{{{volume["title"]}\\\\[.25em]\\large {volume["subtitle"]}}}\n'
                                      f'\\date{{{volume["date"]}}}\n'
                                      f'\\newcommand{{\\VolumeVersion}}{{{volume["version"]}}}\n')
    files['assembled/abstract.tex'] = abstract(volume, parts) + '\n'
    files['assembled/parts.tex'] = '\n'.join(index)
    files['assembled/theorems.tex'] = theorem_table(table)
    files['assembled/refs.bib'] = '\n\n'.join(linked(sources[k]) for k in sorted(sources, key=str.lower)) + '\n'
    files['assembled/bibliography.tex'] = ('\\bibliographystyle{plainurl}\n\\bibliography{assembled/refs}\n'
                                           if sources else '% no sources\n')
    files['notation/symbols.tex'] = SYMBOL_HEAD + '\n' + '\n'.join(c.namespaced_symbols() for c in chapters)
    files['.zenodo.json'] = deposit(volume, parts)
    files['README.md'] = readme(volume, parts, (ROOT / 'README.md').read_text())
    files['assembled/manifest.json'] = json.dumps(dict(
        version=volume['version'], build=mode, parts={p.name: p.digest() for p in parts}), indent=1) + '\n'
    return files, summarise(notes, only) + [text for _, text in changed]


def summarise(notes, only=None):
    """Full notes for one part. For the whole volume, a count for each part."""
    if only:
        return [note for _, note in notes]
    return [f'part {name}: {count} notes on sources' for name, count in collections.Counter(p for p, _ in notes).items()]


def write(files):
    keep = {ROOT / name for name in files}
    stale = [p for p in (ROOT / 'assembled').rglob('*') if p.is_file() and p not in keep]
    if stale:
        raise Problem(f'{len(stale)} files in assembled/ belong to no listed chapter; remove them by hand')
    for name, text in files.items():
        (ROOT / name).parent.mkdir(parents=True, exist_ok=True)
        (ROOT / name).write_text(text)


def log_problems(log, details):
    """Problems in a LaTeX log. Without details, a count for each chapter and kind."""
    found, place = collections.Counter(), 'front matter'
    lines = []
    for line in log.splitlines():
        for name in re.findall(r'\(\./assembled/([\w-]+/[\w-]+)\.tex', line):
            place = name
        kind = re.search(r'Warning:|Overfull|Missing character:', line)
        if kind:
            found[place, kind[0].rstrip(':')] += 1
            lines.append(line)
    return lines if details else [f'{place}: {count} times {kind}' for (place, kind), count in found.items()]


def compile_pdf(folder, details=True):
    """Build main.pdf in a scratch folder and return it with its log problems."""
    env = dict(os.environ, SOURCE_DATE_EPOCH='1767225600', FORCE_SOURCE_DATE='1')
    latex = ['pdflatex', '-interaction=nonstopmode', '-halt-on-error', '-file-line-error', 'main.tex']
    problems = []
    for command in (latex, ['bibtex', 'main'], latex, latex, latex):
        if command[0] == 'bibtex' and '\\bibdata' not in (folder / 'main.aux').read_text(errors='replace'):
            continue
        result = subprocess.run(command, cwd=folder, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, errors='replace')
        if command[0] == 'bibtex':
            found = re.findall(r"(?m)^(?:Warning--|.*error message|I couldn't|Repeated).*$", result.stdout)
            problems += found if details else [f'bibliography: {len(found)} problems'] * bool(found)
        elif result.returncode:
            errors = re.findall(r'(?m)^(\S+?:\d+): (.*)$', result.stdout)
            if not details:
                raise Problem('LaTeX stops at ' + (errors[0][0] if errors else 'an unknown place')
                              + '; build that part alone for the message')
            raise Problem('\n'.join(': '.join(e) for e in errors[:12]) or result.stdout[-1500:])
    problems += log_problems((folder / 'main.log').read_text(errors='replace'), details)
    return (folder / 'main.pdf').read_bytes(), problems


def link_chapters(files, aux):
    """Put the first page of each chapter, from the LaTeX aux file, into the links of README.md."""
    pages = dict(re.findall(r'\\newlabel\{part:([\w-]+)\}\{\{[^{}]*\}\{(\d+)\}', aux))
    try:
        files['README.md'] = re.sub(r'#page=@([\w-]+)@', lambda m: f'#page={pages[m[1]]}', files['README.md'])
    except KeyError as missing:
        raise Problem(f'no page found for chapter {missing}')


def build_volume(files, details=False):
    """Compile the tree in a scratch folder with the given generated files, and complete the links of README.md in them."""
    with tempfile.TemporaryDirectory() as directory:
        scratch = Path(directory) / 'volume'
        shutil.copytree(ROOT, scratch, ignore=shutil.ignore_patterns('main.pdf', '*.aux', '__pycache__', '.git'))
        for name, text in files.items():
            (scratch / name).parent.mkdir(parents=True, exist_ok=True)
            (scratch / name).write_text(text)
        result = compile_pdf(scratch, details)
        link_chapters(files, (scratch / 'main.aux').read_text(errors='replace'))
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest='command', required=True)
    alone = commands.add_parser('chapter')
    alone.add_argument('chapter', metavar='PART/SLUG')
    alone.add_argument('--source', type=Path, help='write the standalone source here')
    alone.add_argument('--pdf', type=Path, help='write the standalone PDF here')
    single = commands.add_parser('part')
    single.add_argument('part')
    single.add_argument('--pdf', type=Path, help='write the PDF of the part here')
    commands.add_parser('update')
    commands.add_parser('check').add_argument('--draft', action='store_true', help='accept a draft assembly')
    args = parser.parse_args()
    global DETAILS
    DETAILS = args.command in ('chapter', 'part')
    problems = []
    if args.command == 'chapter':
        chapter = Chapter(*args.chapter.split('/', 1))
        with tempfile.TemporaryDirectory() as directory:
            source = args.source or Path(directory) / 'source'
            chapter.standalone(source)
            if args.source and not args.pdf:
                return
            work = Path(directory) / 'work'
            shutil.copytree(source, work)
            pdf, problems = compile_pdf(work)
        if args.pdf:
            args.pdf.write_bytes(pdf)
    elif args.command == 'part':
        files, notes = assembly(only=args.part)
        pdf, problems = build_volume(files, details=True)
        print('\n'.join(notes))
        if args.pdf:
            args.pdf.write_bytes(pdf)
    elif args.command == 'update':
        files, notes = assembly()
        pdf, problems = build_volume(files)
        write(files)
        print('\n'.join(notes + [f'assembled {len(files)} files']))
        (ROOT / 'main.pdf').write_bytes(pdf)
    else:
        mode = load_json(ROOT / 'assembled/manifest.json')['build']
        if mode != 'release' and not args.draft:
            raise Problem('this is a draft assembly; use --draft to check it')
        files, _ = assembly(mode)
        if mode == 'release':
            volume = load_json(ROOT / 'volume.json')
            check_release(volume, load_parts(volume), load_json(ROOT / 'released.json'))
        pdf, problems = build_volume(files)
        stale = [name for name, text in files.items()
                 if not (ROOT / name).is_file() or (ROOT / name).read_text() != text]
        if stale:
            raise Problem(f'stale generated files: {stale}')
        if (ROOT / 'main.pdf').read_bytes() != pdf:
            raise Problem('the rebuilt PDF differs from main.pdf')
    if problems:
        raise Problem('\n'.join(problems))
    print(args.command, 'passed')


if __name__ == '__main__':
    try:
        main()
    except Problem as problem:
        sys.exit(f'build: {problem}')

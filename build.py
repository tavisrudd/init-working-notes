"""Assemble and build the volume, one part of it, or one chapter alone.

  python3 build.py chapter PART/SLUG [--source DIR] [--pdf FILE]
  python3 build.py part PART [--pdf FILE]     the file of one part
  python3 build.py update                     assemble every part and rebuild its PDF
  python3 build.py check [--draft]            compare the tracked files with a fresh build

The volume has parts, and each part has chapters. Part Z publishes standalone preprints. Each subject part is PART.pdf,
made from PART.tex, which sets the part and reads main.tex. chapters/PART/part.json gives
the title and the chapter order of a part, and chapters/PART/introduction.tex its
paragraph in the introduction of the volume, which names chapters by \\ref{part:SLUG}. Any selection of chapters builds: the
abstract, contents, keywords and table come from the listed chapters. A chapter is a directory
chapters/PART/SLUG with chapter.json, chapter.tex, symbols.tex and refs.bib, and
optionally macros.tex, further TeX files, figures/ and verification/. Labels,
symbol scopes and citation keys are local to the chapter. Assembly adds the slug
to each. A reference to a chapter of another part, by its number or its quoted title, becomes
a link to the file of that part. Assembly writes everything in assembled/, the files PART.tex,
notation/symbols.tex, .zenodo.json, parts.json, index.html, theorems.html and the marked blocks of README.md. Nobody edits these by hand. They are tracked, so the
volume builds with LaTeX and BibTeX alone. The HTML table uses Pandoc and pdfinfo from the flake.

Reports on the whole volume name parts, chapters and kinds of problem, and never
quote text. Build the part or the chapter alone for the details.

The volume version is in volume.json. The generated edition dates and versions in
assembled/manifest.json are retained for identical part inputs. Keep this record with
the source to reproduce a release, including in a checkout with no build cache. released.json records, for each theorem listed in
a chapter.json, the version and date of its first release and a hash of its
statement. A released statement cannot change without an entry that says what
changed. In a repository of its own, the version must also match the Git tag.
"""
import argparse
import collections
import concurrent.futures
import hashlib
import html
import json
import os
from pathlib import Path
import re
import runpy
import shutil
import string
import subprocess
import sys
import tempfile
import unicodedata

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
SEP = '--'
DETAILS = False  # set by the commands for one chapter or one part
KINDS = 'theorem|proposition|lemma|corollary|conjecture|definition|remark|example'
CITE = r'(\\(?:ReaderCites|cite[tp]?(?:\[[^\]]*\]){0,2})\{)([^}]*)\}'
REAL_CITE = r'\\cite[tp]?(?:\[[^\]]*\]){0,2}\{([^}]*)\}'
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

    def cited_keys(self):
        """Keys cited in the chapter: (all keys including ReaderCites, sorted LaTeX \\cite keys)."""
        all_cited = {k.strip() for m in re.finditer(CITE, self.body) for k in m[2].split(',')}
        real_cited = sorted({k.strip() for m in re.finditer(REAL_CITE, self.body) for k in m[1].split(',')})
        return all_cited, real_cited

    def namespaced(self):
        def cites(match):
            keys = [k.strip() for k in match[2].split(',')]
            for k in keys:
                if k not in self.bib:
                    raise Problem(f'{self.name_in_volume}: refs.bib lacks a cited source: ' + detail(repr(k)))
            return match[1] + ','.join(f'{self.slug}{SEP}{k}' for k in keys) + '}'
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
        if self.part == SYNTHESIS:
            shutil.copy(ROOT / 'disclosure.tex', out)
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
            + ('\\clearpage\n\\input{disclosure}\n' if self.part == SYNTHESIS else '')
            + '\\end{document}\n')


def check_sources(chapters):
    """Report BibTeX entries that a chapter defines but never cites."""
    notes = []
    for chapter in chapters:
        used, _ = chapter.cited_keys()
        for key in chapter.bib:
            if key not in used:
                notes.append((chapter.part, f'{chapter.name_in_volume}: source {key} is not cited'))
    return notes


def bbl_cache_env():
    """Pinned BibTeX environment for private per-chapter .bbl caching, or None if unpinned."""
    tools = [shutil.which(t) for t in ('bibtex', 'kpsewhich')]
    if not all(tool and tool.startswith('/nix/store/') for tool in tools) or (Path.home() / 'texmf').exists():
        return None
    env = {k: v for k, v in os.environ.items() if k.startswith(('TEX', 'BIB', 'BST', 'KPATH', 'LC_'))
           or k in ('LANG', 'TZ', 'LOCPATH')}
    if any(not key.startswith('LC_') and key not in ('LANG', 'TZ', 'LOCPATH') for key in env):
        return None
    bst = subprocess.run([tools[1], 'plainurl.bst'], capture_output=True, text=True)
    bst_path = bst.stdout.strip()
    if bst.returncode or not bst_path.startswith('/nix/store/') or not Path(bst_path).is_file():
        return None
    search = {p.name: file_hash(p) for p in ROOT.iterdir() if p.is_file() and p.suffix in ('.bst', '.cnf')}
    return [tools, bst_path, env, search]


def render_chapter_bbl(chapter, cited, bib_text, cache_dir=None, cache_env=None):
    """Run BibTeX on one chapter's cited entries and return (bbl_text, warnings)."""
    if not cited:
        return '', []
    key = None
    if cache_dir is not None and cache_env is not None:
        key = fingerprint(['chapter-bbl-v1', chapter.slug, cited, bib_text, cache_env])
        cached = cache_dir / key
        try:
            record = load_json(cached)
            bbl = record['bbl']
            if isinstance(bbl, str) and record['seal'] == fingerprint([key, bbl]):
                return bbl, []
        except (OSError, ValueError, Problem, TypeError, KeyError):
            pass
    if not shutil.which('bibtex'):
        raise Problem('bibtex not found: run inside the nix shell')
    env = dict(os.environ, SOURCE_DATE_EPOCH='1767225600', FORCE_SOURCE_DATE='1')
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / 'refs.bib').write_text(bib_text)
        aux = ('\\bibstyle{plainurl}\n'
               + ''.join(f'\\citation{{{chapter.slug}{SEP}{k}}}\n' for k in cited)
               + '\\bibdata{refs}\n')
        (work / 'job.aux').write_text(aux)
        result = subprocess.run(['bibtex', 'job'], cwd=work, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace')
        if result.returncode:
            raise Problem(f'{chapter.name_in_volume}: BibTeX failed'
                          + (': ' + result.stdout[-800:] if DETAILS else ''))
        found = re.findall(r"(?m)^(?:Warning--|.*error message|I couldn't|Repeated).*$", result.stdout)
        bbl = (work / 'job.bbl').read_text(errors='replace').strip() if (work / 'job.bbl').is_file() else ''
    if not found and key is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        record = dict(bbl=bbl, seal=fingerprint([key, bbl]))
        with tempfile.NamedTemporaryFile('w', dir=cache_dir, delete=False) as output:
            json.dump(record, output)
        os.replace(output.name, cache_dir / key)
    return bbl, found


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
    if taken := {'main', 'preamble', 'disclosure', 'reader-annotations'} & set(names):
        raise Problem(f'a part cannot be called {sorted(taken)}: its files would replace those of the volume')
    parts = [Part(name) for name in names if only in (None, name)]
    seen = {}
    for chapter in (c for part in parts for c in part.chapters):
        if chapter.slug in seen:
            raise Problem(f'the slug {chapter.slug} is used by parts {seen[chapter.slug]} and {chapter.part}')
        seen[chapter.slug] = chapter.part
    return parts


SYNTHESIS = 'syntheses-and-compressions'


def chapter_target(part, chapter):
    if part.name == SYNTHESIS:
        return f'preprints/{chapter.slug}.pdf'
    return f'{part.name}.pdf#page=@{chapter.slug}@'


def letter(volume, part):
    """Reserve Z for syntheses. Subject parts take A through Y in volume order."""
    synthesis = SYNTHESIS
    if part == synthesis:
        return 'Z'
    names = [name for name in volume['parts'] if name != synthesis]
    if len(names) + (part not in names) > 25:
        raise Problem('no subject letter remains before Part Z')
    return string.ascii_uppercase[names.index(part) if part in names else len(names)]


def abstract(volume, parts):
    """The abstract of the volume or of one part: the opening of the volume and the subjects of the parts, on one page. A part without "subjects" in its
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


PAGES = 'https://tavisrudd.github.io/init-working-notes/'
PREPRINTS = 'https://tavisrudd.github.io/math-papers-summary/papers/'
README_BLOCK = r'(<!-- generated: {} -->\n).*?(<!-- end -->)'


def anchor(heading):
    """The address that GitHub gives to a heading: lower case, no punctuation, hyphens for spaces."""
    return re.sub(r'[^\w\- ]', '', heading.lower()).replace(' ', '-')


def readme(volume, parts, text):
    """README.md with its marked blocks brought up to date."""
    doi, blocks = volume['doi'], {}
    badge = ''
    if doi:
        badge = (f'[![DOI](https://img.shields.io/badge/DOI-{doi.replace("/", "%2F")}-blue.svg)](https://doi.org/{doi}) · '
                 f'Originally published {volume["first_date"]} ([{volume["first_doi"]}](https://doi.org/{volume["first_doi"]}))\n\n')
    # The short contents: each part with its number of chapters, a link to its full list below and its PDF.
    headings = {part.name: f'Part {letter(volume, part.name)}. {part.meta["title"]}' for part in parts}
    chapters_in = lambda n: f'{n} chapter' + ('' if n == 1 else 's')
    blocks['files'] = f'**[Search the table of theorems]({PAGES}theorems.html)**\n\n' + ''.join(
        f'- **[{headings[part.name]}](#{anchor(headings[part.name])})** · {chapters_in(len(part.chapters))}'
        + ('\n' if part.name == SYNTHESIS else f' · [PDF]({PAGES}{part.name}.pdf)\n')
        for part in parts) + f'\n{chapters_in(sum(len(part.chapters) for part in parts))} in all.\n'
    blocks['header'] = f'# {volume["title"]}\n\n{badge}Tavis Rudd · Working notes · {volume["date"]}\n'
    # The chapters are listed below it, so the opening paragraph does not repeat them.
    blocks['summary'] = volume['summary'] + '\n'
    listing = []
    for part in parts:
        listing.append(f'### {headings[part.name]}\n\n' + ''.join(
            f'{n}. **[{c.meta["title"]}]({PAGES}{chapter_target(part, c)}).** {c.meta["summary"]}\n'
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
            f'<div class="group-row"><details class="paper-group">'
            f'<summary><span>{say(part_title)}</span><small>{count}</small></summary>\n'
            f'{about}<div class="listing">\n' + ''.join(rows) + '</div>\n</details>'
            f'{pdf_link}</div>\n'
        )
    doi = f' · <a href="https://doi.org/{volume["doi"]}">doi:{volume["doi"]}</a>' if volume['doi'] else ''
    return (
        '<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
        # The same policy and hashes stand in read.html, bounds_index.py and theorem_index.html.in.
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
        f'<p class="lead">{say(volume["summary"])}</p>\n'
        '<div class="actions">'
        '<a href="theorems.html">Search the table of theorems →</a>'
        '<a href="bounds.html">Algorithmic &amp; complexity bounds →</a>'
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


def parts_record(volume, parts):
    """The files of the volume for other programs, such as the author's list of papers."""
    return json.dumps(dict(
        title=f'{volume["title"]} {volume["subtitle"]}', summary=volume['summary'],
        parts=[dict(letter=letter(volume, p.name), title=p.meta['title'],
                    **(dict(chapters=[dict(letter=f'Z{i}', title=c.meta['title'], pdf=chapter_target(p, c))
                                      for i, c in enumerate(p.chapters, 1)])
                       if p.name == SYNTHESIS else dict(pdf=f'{p.name}.pdf')),
                    abstract=abstract(dict(volume, summary=''), [p]).strip()) for p in parts]), indent=1, ensure_ascii=False) + '\n'


def deposit(volume, parts):
    """The Zenodo record: fixed fields from volume.json, the rest from the parts."""
    # The first two keywords of a chapter are its most important ones.
    keywords = list(dict.fromkeys(k for part in parts for c in part.chapters for k in c.meta['keywords'][:2]))
    record = dict(title=volume['title'], description='Working notes. ' + describe(volume, parts), **volume['deposit'])
    notes = record.pop('notes')
    return json.dumps(dict(record, keywords=keywords, notes=notes), indent=2, ensure_ascii=False) + '\n'


def bare(title):
    """A title without markup, accents and signs, to compare TeX with plain text."""
    text = unicodedata.normalize('NFKD', re.sub(r'\\[a-zA-Z]+', '', title))
    return re.sub(r'[^a-z0-9]', '', text.lower())


class CrossLinks:
    """Links from one part to the chapters of the others. The words of the text stay as they are.

    A chapter is named by its number, as in Chapter~D22 or Theorem~D22.5.2, or by its title, as in: the
    chapter ``Title'' of this volume. The number is on the record in part.json, so no other part is read.
    """
    KIND = r'(?:Theorem|Proposition|Lemma|Corollary|Conjecture|Definition|Remark|Example)s?'
    NUMBER = re.compile(r'\bChapters?(?:~|\s)+[A-Z]\d+(?:(?:,|\s|~|and|to|--)+[A-Z]\d+)*|\b' + KIND + r'(?:~|\s)+\(?[A-Z]\d+(?:\.\d+){2}')
    TITLE = re.compile(r"\b([Cc]hapters?(?:~|\s)+``)(.+?)(''(?:(?:~|\s)+of(?:~|\s)+(?:this volume|these notes))?)", re.S)

    def __init__(self, volume, own):
        self.own, self.part, self.count, self.titles, self.made = letter(volume, own), {}, {}, {}, []
        short = []
        for name in volume['parts'] + [own] * (own not in volume['parts']):
            mark, slugs = letter(volume, name), load_json(ROOT / 'chapters' / name / 'part.json')['chapters']
            self.part[mark], self.count[mark] = name, len(slugs)
            for n, slug in enumerate(slugs, 1):
                title = load_json(ROOT / 'chapters' / name / slug / 'chapter.json')['title']
                self.titles[bare(title)] = f'{mark}{n}'
                short.append((bare(title.split(': ')[0]), f'{mark}{n}'))
        # The words before a colon are enough where they fit one chapter only.
        for title, chapter in short:
            if [words for words, _ in short].count(title) == 1:
                self.titles.setdefault(title, chapter)

    def link(self, chapter, text):
        self.made.append(chapter)
        if chapter.startswith('Z'):
            slugs = load_json(ROOT / 'chapters' / SYNTHESIS / 'part.json')['chapters']
            return f'\\href{{{PAGES}preprints/{slugs[int(chapter[1:]) - 1]}.pdf}}{{{text}}}'
        return f'\\href{{{PAGES}{self.part[chapter[0]]}.pdf\\#nameddest=part.{chapter}}}{{{text}}}'

    def __call__(self, text, where):
        # Headings go to the contents and the bookmarks, where a link has no place.
        closed = []
        for match in re.finditer(r'\\(?:(?:sub)*section|caption|part)\*?(?:\[[^\]]*\])?\{', text):
            depth, end = 1, match.end()
            while depth and end < len(text):
                depth += {'{': 1, '}': -1}.get(text[end], 0) if text[end - 1] != '\\' else 0
                end += 1
            closed.append((match.start(), end))
        inside = lambda match: any(a <= match.start() < b for a, b in closed)

        def number_link(match):
            def one(found):
                chapter = found[1]
                if chapter[0] == self.own or chapter[0] not in self.part:
                    return found[0]
                if not 1 <= int(chapter[1:]) <= self.count[chapter[0]]:
                    raise Problem(f'{where}: names a chapter that no part has: ' + detail(chapter))
                return self.link(chapter, found[0])
            return match[0] if inside(match) else re.sub(r'\b([A-Z]\d+)(?:\.\d+)*', one, match[0])

        def title_link(match):
            chapter = self.titles.get(bare(match[2]))
            if not chapter and match[3] != "''":
                raise Problem(f'{where}: names a chapter that no part has: ' + detail(match[2]))
            if not chapter or chapter[0] == self.own or inside(match):
                return match[0]
            return match[1] + self.link(chapter, match[2]) + match[3]

        text = self.NUMBER.sub(number_link, text)
        return self.TITLE.sub(title_link, text)


def theorem_table(chapters):
    """The table of theorems, from pairs of a heading and rows (name, statement, first version).

    While all first versions agree, one sentence gives the version. Otherwise a column does.
    """
    versions = {row[2] for _, rows in chapters for row in rows}
    widths, names = (33, 70, 39), ('Result', 'Statement', 'First version')
    before = ''
    if len(versions) == 1:
        widths, names = (33, 114), names[:2]
        before = f'\\noindent Every statement in the table first appeared in {versions.pop()}.\n\n'
    head = f'\\toprule\n{" & ".join(names)}\\\\\n\\midrule\n'
    span = f'\\multicolumn{{{len(names)}}}{{@{{}}p{{148mm}}@{{}}}}'
    body = '\\addlinespace\n'.join(
        f'{span}{{{heading}}}\\\\*\n' + ''.join(' & '.join(row[:len(names)]) + '\\\\[2pt]\n' for row in rows)
        for heading, rows in chapters)
    columns = ''.join(f'>{{\\raggedright\\arraybackslash}}p{{{width}mm}}' for width in widths)
    return (f'{before}\\begin{{longtable}}{{@{{}}{columns}@{{}}}}\n{head}\\endfirsthead\n'
            f'{span}{{\\emph{{Table of theorems, continued}}}}\\\\\n{head}\\endhead\n{body}\\bottomrule\n\\end{{longtable}}\n')


def other_files(volume, part):
    """A sentence for the introduction of a part: where the other parts are."""
    names = [name for name in volume['parts'] if name != part.name]
    if not names:
        return ''
    links = [f'\\href{{{PAGES}{name}.pdf}}{{Part~{letter(volume, name)}, {load_json(ROOT / "chapters" / name / "part.json")["title"]}}}'
             for name in names if name != SYNTHESIS]
    if SYNTHESIS in names:
        chapters = []
        for i, slug in enumerate(load_json(ROOT / 'chapters' / SYNTHESIS / 'part.json')['chapters'], 1):
            chapters.append(f'\\href{{{PAGES}preprints/{slug}.pdf}}{{Z{i}}}')
        links.append('Part~Z, Syntheses and Compressions (' + ', '.join(chapters) + ')')
    return (f'This file is Part~{letter(volume, part.name)}. The other files are\n'
            '\\begin{itemize}[nosep]\n' + ''.join(f'\\item {link}\n' for link in links) + '\\end{itemize}\n\n')


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def part_inputs(files, name):
    """All generated inputs to one job, including references to other parts."""
    return {path: text for path, text in files.items()
            if path == f'{name}.tex' or path.startswith((f'assembled/{name}/', f'assembled/front/{name}/'))}


def imprint(stamp, volume, title, doi, mark):
    return (
        f'\\title{{{volume["title"]}\\\\[.25em]\\large {volume["subtitle"]}\\\\[1em]\\LARGE Part {mark}. {title}}}\n'
        f'\\date{{{stamp["date"]}\\\\[.5em]\\normalsize {stamp["version"]}{doi}}}\n'
        f'\\hypersetup{{pdftitle={{{volume["title"]}. Part {mark}. {title}}}}}\n'
        f'\\newcommand{{\\VolumeVersion}}{{{stamp["version"]}}}\n')


def shared_inputs():
    return {path: file_hash(ROOT / path) for path in
            ('main.tex', 'preamble.tex', 'reader-annotations.tex', 'disclosure.tex', 'flake.nix', 'flake.lock')}


def editions(files, volume, parts):
    """Render the previous edition as a candidate. Keep its imprint only for identical inputs."""
    manifest = ROOT / 'assembled/manifest.json'
    prior = load_json(manifest).get('editions', {}) if manifest.exists() else {}
    shared = shared_inputs()
    result = {}
    for part in parts:
        name = part.name
        path = f'assembled/front/{name}/version.tex'
        title, doi, mark = files[path]
        sources = part.digest()

        def stamp_for(edition):
            files[path] = imprint(edition, volume, title, doi, mark)
            return dict(version=edition['version'], date=edition['date'],
                        inputs=fingerprint([shared, sources, part_inputs(files, name)]))

        previous = prior.get(name)
        if previous and number(previous['version']) <= number(volume['version']) and stamp_for(previous) == previous:
            result[name] = previous
        else:
            result[name] = stamp_for(volume)
    return result


def validate_receipts(receipts):
    if receipts and (not receipts.is_absolute() or receipts.resolve().is_relative_to(ROOT)):
        raise Problem('use an absolute receipt directory outside the volume')


class Assembly(dict):
    """Keep the PDF table inputs until the final typeset numbers are available."""
    def __init__(self, volume):
        super().__init__()
        self.volume = volume
        self.tables = []


def assembly(mode='draft', released=None, only=None, receipts=None):
    """The generated files of the volume, as a map from path to text."""
    validate_receipts(receipts)
    volume = load_json(ROOT / 'volume.json')
    number(volume['version'])
    released = released or load_json(ROOT / 'released.json')
    parts = load_parts(volume, only)
    chapters = [c for part in parts for c in part.chapters]
    notes = []
    history = dict(released, theorems=[e for e in released['theorems'] if only in (None, e['part'])])
    first, changed = released_versions(history, chapters, mode == 'release')
    cache_dir = receipts / 'chapter-bbl' if receipts else None
    cache_env = bbl_cache_env() if cache_dir is not None else None
    bib_jobs = []
    part_cross = {}
    for part in parts:
        cross = CrossLinks(volume, part.name)
        part_cross[part.name] = cross
        notes += check_sources(part.chapters)
        for chapter in part.chapters:
            _, real_cited = chapter.cited_keys()
            missing = [k for k in real_cited if k not in chapter.bib]
            if missing:
                raise Problem(f'{chapter.name_in_volume}: refs.bib lacks a cited source: ' + detail(repr(missing[0])))
            bib_text = '\n\n'.join(
                cross(linked(chapter.bib[k].replace('{' + k + ',', f'{{{chapter.slug}{SEP}{k},', 1)),
                      f'{chapter.name_in_volume}, sources')
                for k in real_cited
            ) + ('\n' if real_cited else '')
            bib_jobs.append((chapter, real_cited, bib_text))
    bbls, bib_problems = {}, []
    if bib_jobs:
        def one_bbl(job):
            chapter, real_cited, bib_text = job
            return chapter.name_in_volume, render_chapter_bbl(chapter, real_cited, bib_text, cache_dir, cache_env)
        with concurrent.futures.ThreadPoolExecutor(min(4, len(bib_jobs))) as pool:
            for key, (bbl, found) in pool.map(one_bbl, bib_jobs):
                bbls[key] = bbl
                if found:
                    bib_problems += ([f'{key}: {line}' for line in found] if DETAILS
                                     else [f'{key}: bibliography: {len(found)} problems'])
    if bib_problems:
        raise Problem('\n'.join(bib_problems))
    files = Assembly(volume)
    for part in parts:
        mark, title, front = letter(volume, part.name), part.meta['title'], f'assembled/front/{part.name}'
        cross = part_cross[part.name]
        order, table = [f'\\VolumePart{{{mark}}}{{{title}}}\n'], []
        for chapter in part.chapters:
            slug = chapter.slug
            bbl = bbls[chapter.name_in_volume]
            bib_block = (f'{{\\microtypesetup{{protrusion=false}}\n{bbl}\n}}\n' if bbl else '')
            files[f'assembled/{part.name}/{slug}.tex'] = (
                f'\\part{{{chapter.meta["title"]}}}\\label{{part:{slug}}}\n\\begingroup\n' + chapter.macros
                + cross(chapter.frontmatter() + chapter.namespaced(), chapter.name_in_volume)
                + bib_block + '\\endgroup\n')
            # The first chapter starts on the page of the part title.
            order.append('\\clearpage\n' * (chapter is not part.chapters[0]) + f'\\input{{assembled/{part.name}/{slug}}}\n')
            rows, records = [], []
            for item in chapter.listed_theorems():
                entry = first.get((slug, item['label']), volume)
                kind = re.match(r'\\begin\{(\w+)\}', chapter.statements[item['label']])[1].capitalize()
                rows.append((f'{kind}~\\ref{{{chapter.local(item["label"])}}}',
                             cross(chapter.labelled(item['statement']), chapter.name_in_volume),
                             f'{entry["version"]}, {entry["date"]}'))
                label = item['label'] if part.name == SYNTHESIS else chapter.local(item['label'])
                statement = item['statement'] if part.name == SYNTHESIS else rows[-1][1]
                records.append((kind, label, item['label'], statement, rows[-1][2]))
            if only is None:
                files.tables.append((mark, title, chapter_target(part, chapter).split('#')[0],
                                     slug, chapter.meta['title'], records))
            table.append((f'\\emph{{Chapter~\\ref{{part:{slug}}}. {chapter.meta["title"]}}}', rows))
        files[f'{part.name}.tex'] = (f'% Part {mark} of the volume, written by build.py. The text is in main.tex and assembled/.\n'
                                     f'\\newcommand{{\\VolumeFront}}{{{front}}}\n\\input{{main}}\n')
        files[f'{front}/chapters.tex'] = ''.join(order)
        doi = (f'\\\\ \\href{{https://doi.org/{volume["doi"]}}}{{\\texttt{{doi:{volume["doi"]}}}}}' if volume['doi'] else '')
        files[f'{front}/version.tex'] = (title, doi, mark)
        files[f'{front}/abstract.tex'] = abstract(volume, [part]) + '\n'
        files[f'{front}/introduction.tex'] = (
            other_files(volume, part) + f'\\subsection*{{Part {mark}. {title}}}\n\n' + cross(part.introduction, f'part {part.name}'))
        files[f'{front}/theorems.tex'] = theorem_table(table)
        notes += [(part.name, f'links to Chapter {chapter} in another file: {count}')
                  for chapter, count in sorted(collections.Counter(cross.made).items())]
    files['notation/symbols.tex'] = SYMBOL_HEAD + '\n' + '\n'.join(c.namespaced_symbols() for c in chapters)
    files['.zenodo.json'] = deposit(volume, parts)
    files['parts.json'] = parts_record(volume, parts)
    files['index.html'] = index_page(volume, parts)
    files['README.md'] = readme(volume, parts, (ROOT / 'README.md').read_text())
    files['assembled/manifest.json'] = json.dumps(dict(
        version=volume['version'], build=mode, parts={p.name: p.digest() for p in parts},
        editions=editions(files, volume, parts)), indent=1) + '\n'
    return files, summarise(notes, only) + [text for _, text in changed]


def summarise(notes, only=None):
    """Full notes for one part. For the whole volume, a count for each part."""
    if only:
        return [note for _, note in notes]
    return [f'part {name}: {count} notes on sources and links' for name, count in collections.Counter(p for p, _ in notes).items()]


def leftovers(files):
    """Files among the generated ones that this build does not make: of an older layout, or of a chapter or part no longer listed."""
    keep = {ROOT / name for name in files} | {ROOT / f'{name}.pdf' for name in published_names(part_files(files))}
    return sorted(str(p.relative_to(ROOT)) for p in [*(ROOT / 'assembled').rglob('*'), *ROOT.glob('*.pdf'), *ROOT.glob('preprints/*.pdf')]
                  if p.is_file() and p not in keep)


def no_leftovers(files):
    if found := leftovers(files):
        raise Problem(f'{len(found)} files belong to no listed part or chapter. Remove them by hand: git rm {" ".join(found)}')


def part_files(files):
    """The parts whose files an assembly makes."""
    return [name[:-4] for name in files if '/' not in name and name.endswith('.tex')]


def published_names(names):
    for name in names:
        if name == SYNTHESIS:
            for slug in load_json(ROOT / 'chapters' / name / 'part.json')['chapters']:
                yield f'preprints/{slug}'
        else:
            yield name


def tracked_pdfs(names):
    """The PDF of each part as it stands in the directory."""
    names = list(published_names(names))
    if missing := [f'{name}.pdf' for name in names if not (ROOT / f'{name}.pdf').is_file()]:
        raise Problem(f'missing {", ".join(missing)}')
    return {name: (ROOT / f'{name}.pdf').read_bytes() for name in names}


def write(files, pdfs):
    no_leftovers(files)
    for name, text in files.items():
        (ROOT / name).parent.mkdir(parents=True, exist_ok=True)
        (ROOT / name).write_text(text)
    for name, data in pdfs.items():
        path = ROOT / f'{name}.pdf'
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.is_file() or path.read_bytes() != data:
            path.write_bytes(data)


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


def compile_pdf(folder, details=True, job='main'):
    """Build job.pdf in a scratch folder and return it with its log problems."""
    # Without the long lines, the log breaks file names and log_problems names the wrong chapter.
    env = dict(os.environ, SOURCE_DATE_EPOCH='1767225600', FORCE_SOURCE_DATE='1', max_print_line='1000')
    latex = ['pdflatex', '-interaction=nonstopmode', '-halt-on-error', '-file-line-error', '-recorder', f'{job}.tex']
    problems = []

    def run_latex():
        result = subprocess.run(latex, cwd=folder, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, errors='replace')
        if result.returncode:
            errors = re.findall(r'(?m)^(\S+?:\d+): (.*)$', result.stdout)
            if not details:
                raise Problem('LaTeX stops at ' + (errors[0][0] if errors else 'an unknown place')
                              + '; build that part alone for the message')
            raise Problem('\n'.join(': '.join(e) for e in errors[:12]) or result.stdout[-1500:])

    def snapshot():
        return tuple((folder / f'{job}.{ext}').read_bytes() if (folder / f'{job}.{ext}').is_file() else b''
                     for ext in ('aux', 'toc', 'out'))

    run_latex()
    ran_bibtex = False
    if '\\bibdata' in (folder / f'{job}.aux').read_text(errors='replace'):
        ran_bibtex = True
        result = subprocess.run(['bibtex', job], cwd=folder, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, errors='replace')
        if result.returncode:
            raise Problem('BibTeX failed' + (': ' + result.stdout[-800:] if details else ''))
        found = re.findall(r"(?m)^(?:Warning--|.*error message|I couldn't|Repeated).*$", result.stdout)
        problems += found if details else [f'bibliography: {len(found)} problems'] * bool(found)
        run_latex()
    previous = snapshot()
    for _ in range(2 if ran_bibtex else 3):
        run_latex()
        current = snapshot()
        if current == previous:
            break
        previous = current
    problems += log_problems((folder / f'{job}.log').read_text(errors='replace'), details)
    return (folder / f'{job}.pdf').read_bytes(), problems


def link_chapters(files, auxes):
    """Put the first page of each chapter, from the LaTeX aux files, into the links of README.md and index.html."""
    pages = dict(re.findall(r'\\newlabel\{part:([\w-]+)\}\{\{[^{}]*\}\{(\d+)\}', '\n'.join(auxes.values())))
    for name in ('README.md', 'index.html'):
        try:
            files[name] = re.sub(r'#page=@([\w-]+)@', lambda m: f'#page={pages[m[1]]}', files[name])
        except KeyError as missing:
            raise Problem(f'no page found for chapter {missing}')


def broken_links(files, auxes):
    """Links from one part to another whose target the other file does not have."""
    found = []
    for name, text in files.items():
        for part, target in re.findall(re.escape(PAGES) + r'([\w-]+)\.pdf\\#nameddest=([\w.]+)\}', text):
            if part in auxes and f'{{{target}}}{{}}}}' not in auxes[part]:
                found.append(f'{name}: a link to {target} in {part}.pdf, which has no such chapter')
    return found


def receipt_key(files, name):
    """Private acceleration only. Require pinned Nix tools and a standard search path."""
    tools = [shutil.which(t) for t in ('pdflatex', 'bibtex', 'kpsewhich', 'python3')]
    if not all(tool and tool.startswith('/nix/store/') for tool in tools) or (Path.home() / 'texmf').exists():
        return None
    env = {k: v for k, v in os.environ.items() if k.startswith(('TEX', 'BIB', 'BST', 'KPATH', 'LC_'))
           or k in ('LANG', 'TZ', 'LOCPATH', 'OSFONTDIR', 'VARTEXFONTS')}
    if any(not key.startswith('LC_') and key not in ('LANG', 'TZ', 'LOCPATH') for key in env):
        return None
    # A local class, style, font or engine configuration can shadow a pinned file.
    search = {p.name: file_hash(p) for p in ROOT.iterdir() if p.is_file()
              and p.suffix in ('.cls', '.sty', '.cfg', '.bst', '.def', '.fd', '.map', '.tfm', '.fmt', '.cnf')}
    return fingerprint([name, part_inputs(files, name), tools, env, search, file_hash(ROOT / 'build.py'),
                        Part(name).digest(), shared_inputs()])


def additional_inputs(scratch, name, files):
    """Discover local inputs outside the declared set. Unpinned external files disable reuse."""
    extra = {}
    generated = part_inputs(files, name)
    out = {f'{name}.{ext}' for ext in ('aux', 'bbl', 'out', 'toc', 'log')}
    scratch = scratch.resolve()
    for line in (scratch / f'{name}.fls').read_text(errors='replace').splitlines():
        if not line.startswith('INPUT '):
            continue
        path = (scratch / line[6:]).resolve()
        if path.is_relative_to('/nix/store'):
            continue
        if not path.is_relative_to(scratch):
            return None
        rel = path.relative_to(scratch).as_posix()
        if rel in out or rel in generated or rel in extra:
            continue
        if rel in files or not path.is_file() or (path.suffix in ('.aux', '.pdf') and '/' not in rel):
            return None
        extra[rel] = file_hash(path)
    return extra


def reuse(directory, key, name):
    """A receipt only authorizes the tracked PDF and exact auxiliary text of a clean run."""
    path = ROOT / f'{name}.pdf'
    if not path.is_file():
        return None
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    try:
        receipt = load_json(directory / key)
        aux, extra = receipt['aux'], receipt['inputs']
        if not isinstance(aux, str) or receipt['seal'] != fingerprint([key, digest, aux, extra]):
            return None
        if all((ROOT / rel).resolve().is_relative_to(ROOT) and file_hash(ROOT / rel) == value
               for rel, value in extra.items()):
            return data, [], aux
    except (OSError, ValueError, Problem, TypeError, KeyError):
        pass
    return None


def remember(directory, key, pdf, aux, extra):
    directory.mkdir(parents=True, exist_ok=True)
    receipt = dict(aux=aux, inputs=extra, seal=fingerprint([key, hashlib.sha256(pdf).hexdigest(), aux, extra]))
    with tempfile.NamedTemporaryFile('w', dir=directory, delete=False) as output:
        json.dump(receipt, output)
    os.replace(output.name, directory / key)


def build_volume(files, details=False, receipts=None):
    """Compile each part of the given generated files in a scratch folder, all at the same time, and complete the links
    of README.md and index.html in them. Returns the PDFs by part, and the problems."""
    def leave_out(folder, names):
        return {n for n in names if n in ('__pycache__', '.git') or n.endswith('.aux')
                or (Path(folder) == ROOT and n.endswith('.pdf'))}
    validate_receipts(receipts)
    names = part_files(files)
    preprints, standalone_aux = {}, {}
    issues_by_chapter = []
    if SYNTHESIS in names:
        names.remove(SYNTHESIS)
        for stem in published_names([SYNTHESIS]):
            with tempfile.TemporaryDirectory() as directory:
                work = Path(directory) / 'work'
                Chapter(SYNTHESIS, Path(stem).name).standalone(work)
                preprints[stem], issues = compile_pdf(work, details)
                if not issues:
                    standalone_aux[stem] = (work / 'main.aux').read_text(errors='replace')
                issues_by_chapter.extend(f'{stem}: {issue}' for issue in issues)
    keys = {name: receipt_key(files, name) if receipts else None for name in names}
    results = {name: hit for name in names
               if keys[name] and (hit := reuse(receipts, keys[name], name))}
    jobs = [name for name in names if name not in results]
    if receipts:
        print(f'{len(jobs)} parts to compile, {len(results)} verified against local receipts')
    dependencies = {}
    if jobs:
        with tempfile.TemporaryDirectory() as directory:
            scratch = Path(directory) / 'volume'
            shutil.copytree(ROOT, scratch, ignore=leave_out)
            for name, text in files.items():
                (scratch / name).parent.mkdir(parents=True, exist_ok=True)
                (scratch / name).write_text(text)

            def compile_part(name):
                pdf, issues = compile_pdf(scratch, details, name)
                aux = (scratch / f'{name}.aux').read_text(errors='replace')
                return pdf, issues, aux

            with concurrent.futures.ThreadPoolExecutor(min(4, len(jobs))) as pool:
                results.update(zip(jobs, pool.map(compile_part, jobs)))
            for name in jobs:
                if keys[name]:
                    dependencies[name] = additional_inputs(scratch, name, files)
    auxes = {name: results[name][2] for name in names}
    link_chapters(files, auxes)
    problems = [problem for name in names for problem in results[name][1]] + broken_links(files, auxes)
    if not problems and not issues_by_chapter and getattr(files, 'tables', None):
        render = runpy.run_path(str(ROOT / 'theorem_index.py'))['render']
        pdfs = {name: results[name][0] for name in names} | preprints
        files['theorems.html'] = render(files.volume, files.tables, auxes | standalone_aux, pdfs, receipts)
    if not problems:
        for name in jobs:
            if dependencies.get(name) is not None and keys[name] == receipt_key(files, name):
                remember(receipts, keys[name], results[name][0], auxes[name], dependencies[name])
    return {name: results[name][0] for name in names} | preprints, problems + issues_by_chapter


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
    check = commands.add_parser('check')
    check.add_argument('--receipts', type=Path, help='reuse local clean builds from a trusted private directory')
    check.add_argument('--draft', action='store_true', help='accept a draft assembly')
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
        pdfs, problems = build_volume(files, details=True)
        print('\n'.join(notes))
        if args.pdf:
            if args.part == SYNTHESIS:
                raise Problem('Part Z has individual PDFs. Use chapter PART/SLUG --pdf FILE.')
            args.pdf.write_bytes(pdfs[args.part])
    elif args.command == 'update':
        files, notes = assembly()
        no_leftovers(files)
        pdfs, problems = build_volume(files)
        write(files, pdfs)
        print('\n'.join(notes + [f'assembled {len(files)} files and {len(pdfs)} PDFs']))
    else:
        mode = load_json(ROOT / 'assembled/manifest.json')['build']
        if mode != 'release' and not args.draft:
            raise Problem('this is a draft assembly; use --draft to check it')
        files, _ = assembly(mode, receipts=args.receipts)
        if mode == 'release':
            volume = load_json(ROOT / 'volume.json')
            check_release(volume, load_parts(volume), load_json(ROOT / 'released.json'))
        no_leftovers(files)
        tracked = tracked_pdfs(part_files(files))
        pdfs, problems = build_volume(files, receipts=args.receipts)
        stale = [name for name, text in files.items()
                 if not (ROOT / name).is_file() or (ROOT / name).read_text() != text]
        if stale:
            raise Problem(f'stale generated files: {stale}')
        if differ := [f'{name}.pdf' for name in pdfs if pdfs[name] != tracked[name]]:
            raise Problem(f'the rebuilt PDF differs from {", ".join(differ)}')
    if problems:
        raise Problem('\n'.join(problems))
    print(args.command, 'passed')


if __name__ == '__main__':
    try:
        main()
    except Problem as problem:
        sys.exit(f'build: {problem}')

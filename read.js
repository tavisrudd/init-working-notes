/* The reader of a chapter: read.html?c=PART/SLUG#LABEL

It fetches the published TeX of the chapter, assembled/PART/SLUG.tex, and typesets it here. The number
of the chapter and its neighbours come from assembled/front/PART/chapters.tex. Nothing is prepared
when a chapter is released. convert() is pure text to HTML, and lists in `errors` what it does not know. */
(() => {
'use strict';

const SYNTHESIS = 'syntheses-and-compressions';
const PAGES = 'https://tavisrudd.github.io/init-working-notes/';
const THEOREMS = {theorem: 'Theorem', proposition: 'Proposition', lemma: 'Lemma', corollary: 'Corollary',
  conjecture: 'Conjecture', definition: 'Definition', remark: 'Remark', example: 'Example'};
const UPRIGHT = new Set(['definition', 'remark', 'example']);
const DISPLAY = /^(equation|align|gather|multline)\*?$/;
const ACCENTS = {"'": '\u0301', '`': '\u0300', '^': '\u0302', '"': '\u0308', '~': '\u0303', '=': '\u0304', '.': '\u0307',
  v: '\u030c', c: '\u0327', H: '\u030b', u: '\u0306', k: '\u0328', r: '\u030a', d: '\u0323', b: '\u0331'};
const LETTERS = {l: 'ł', L: 'Ł', o: 'ø', O: 'Ø', ss: 'ß', ae: 'æ', AE: 'Æ', oe: 'œ', OE: 'Œ', aa: 'å', AA: 'Å', i: 'ı', j: 'ȷ',
  dh: 'ð', DH: 'Ð', dj: 'đ', DJ: 'Đ', th: 'þ', TH: 'Þ', S: '§', P: '¶', dots: '…', ldots: '…', textdegree: '°',
  textbackslash: '\\', texttwosuperior: '²', textendash: '–', textemdash: '—', quad: '\u2003', qquad: '\u2003\u2003',
  ' ': ' ', '\n': ' ', ',': '\u2009', ';': '\u2005', ':': '\u2005', '!': '', '/': '', '-': '\u00ad', '@': '',
  '$': '$', '%': '%', '&': '&amp;', '#': '#', '_': '_', '{': '{', '}': '}'};
const STYLES = {emph: 'em', textit: 'em', textbf: 'strong', texttt: 'code', textsc: 'span class="sc"', textup: 'span class="up"',
  textrm: 'span class="up"', textnormal: 'span class="up"', mbox: 'span', text: 'span', rlap: 'span'};
const SWITCHES = {em: 'em', it: 'em', itshape: 'em', bf: 'strong', bfseries: 'strong', tt: 'code', ttfamily: 'code',
  rm: '', upshape: '', small: '', footnotesize: '', scriptsize: '', normalsize: ''};
// Commands that print nothing here, with the number of arguments to drop.
const SILENT = {noindent: 0, centering: 0, raggedright: 0, smallskip: 0, medskip: 0, bigskip: 0, leavevmode: 0, allowbreak: 0,
  nopagebreak: 0, newpage: 0, clearpage: 0, pagebreak: 0, linebreak: 0, hfill: 0, arraybackslash: 0, relax: 0, qedhere: 0, qed: 0,
  begingroup: 0, endgroup: 0, newblock: 0, microtypesetup: 1, setlength: 2, hspace: 1, vspace: 1, evidence: 1, uses: 1,
  proves: 1, ReaderPartOf: 1, ReaderCites: 1, ReaderFocus: 1, ReaderPlate: 1, ReaderInteractive: 1, ReaderFormerly: 1,
  ReaderScope: 2, ReaderScopeEnd: 0};
const BASE_MACROS = {'\\Q': '\\mathbb Q', '\\R': '\\mathbb R', '\\C': '\\mathbb C', '\\Z': '\\mathbb Z', '\\E': '\\mathbb E',
  '\\dd': '\\mathrm d', '\\ii': '\\mathrm i', '\\ensuremath': '#1'};
const PAR = {par: true};

const escapeHtml = s => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
// A % in a web address is no comment.
const stripComments = s => s.replace(/\\(?:url|path|href\s*)\{[^}\n]*\}|(^|[^\\])%[^\n]*(?:\n[ \t]*|$)/gm,
  (all, before) => before === undefined ? all : before);
const roman = n => ['', 'i', 'ii', 'iii', 'iv', 'v', 'vi', 'vii', 'viii', 'ix', 'x', 'xi', 'xii', 'xiii', 'xiv', 'xv', 'xvi'][n] || String(n);
const alph = n => String.fromCharCode(96 + n);

/* The end of a balanced group that opens at `at`. */
function groupEnd(s, at, open = '{', close = '}') {
  let depth = 0;
  for (let i = at; i < s.length; i++) {
    const c = s[i];
    if (c === '\\') i++;
    else if (open !== '{' && c === '{') i = groupEnd(s, i);
    else if (c === open) depth++;
    else if (c === close && --depth === 0) return i;
  }
  return s.length;
}

/* Split at separators that stand outside every group and environment. `match(s, i)` gives the length of one at i, or 0. */
function splitTop(s, match) {
  const parts = [], marks = [];
  let depth = 0, start = 0;
  for (let i = 0; i < s.length; i++) {
    const n = depth === 0 ? match(s, i) : 0;
    if (n) {
      parts.push(s.slice(start, i)); marks.push(s.slice(i, i + n));
      i += n - 1; start = i + 1;
    } else if (s[i] === '\\') {
      if (s.startsWith('\\begin{', i)) depth++;
      else if (s.startsWith('\\end{', i)) depth--;
      i++;
    } else if (s[i] === '{') i = groupEnd(s, i);
  }
  parts.push(s.slice(start));
  return {parts, marks};
}
const rowBreak = (s, i) => s.startsWith('\\\\', i) ? /^\\\\\*?(?:\s*\[[^\]]*\])?/.exec(s.slice(i, i + 40))[0].length : 0;
const itemBreak = (s, i) => /^\\item(?![a-zA-Z])/.test(s.slice(i, i + 6)) ? 5 : 0;

/* chapter: {code, part, slug, siblings: {slug: code}} */
function convert(source, chapter, katex) {
  const synthesis = chapter.part === SYNTHESIS;
  const prefix = synthesis || !chapter.code ? '' : chapter.code + '.';
  const errors = [], labels = {}, bib = {}, toc = [], notes = [], maths = [], macros = {...BASE_MACROS};
  const count = {section: 0, subsection: 0, theorem: 0, equation: 0, figure: 0, table: 0, box: 0, bib: 0};
  const sep = chapter.slug + '--';
  const local = label => label.replace(sep, '');
  let title = '', current = {num: '', box: ''}, figureText = '', figureLink = '', lists = [];

  const problem = text => { if (!errors.includes(text)) errors.push(text); };
  const box = () => 'box-' + (++count.box);
  const thesection = () => prefix + count.section;
  const step = name => `${thesection()}.${++count[name]}`;
  // Numbers and formulas may point forward, so both wait until the whole text has been read.
  const hold = (kind, value) => { maths.push([kind, value]); return `\uE000${maths.length - 1}\uE001`; };
  const setLabel = raw => {
    const label = local(raw.trim());
    if (labels[label]) problem('label twice: ' + label);
    labels[label] = {...current};
    return `<a class="anchor" id="${escapeHtml(label)}"></a>`;
  };

  /* Displays. A number is given to each row that LaTeX would number. */
  function display(env, body) {
    const starred = env.endsWith('*'), name = env.replace('*', '');
    const id = box(), anchors = [];
    const labelled = (row, numbered) => {
      const off = !numbered || /\\(?:notag|nonumber)(?![a-zA-Z])/.test(row);
      const num = off ? '' : step('equation');
      const saved = current;
      if (num) current = {num, box: id, kind: 'equation'};
      row = row.replace(/\\label\s*\{([^}]*)\}/g, (_, l) => { anchors.push(setLabel(l)); return ''; })
        .replace(/\\(?:notag|nonumber)(?![a-zA-Z])/g, '');
      current = saved;
      return row + (num ? `\\tag{${num}}` : '');
    };
    let tex;
    if (name === 'equation') tex = labelled(body, !starred);
    else {
      const {parts} = splitTop(body, rowBreak);
      if (parts.length > 1 && !parts[parts.length - 1].trim()) parts.pop();
      const rows = name === 'multline'
        ? parts.map((row, i) => i < parts.length - 1 ? labelled(row, false) : row).map((row, i, all) => i === all.length - 1 ? labelled(row, !starred) : row)
        : parts.map(row => labelled(row, !starred));
      const target = name === 'align' ? 'align*' : 'gather*';
      tex = `\\begin{${target}}${rows.join('\\\\')}\\end{${target}}`;
    }
    return `<div class="display" id="${id}">${anchors.join('')}${hold('display', tex)}</div>`;
  }

  /* Pieces are strings of inline HTML, {html} for blocks, and PAR. */
  const inlineOf = pieces => pieces.map(p => p === PAR ? ' ' : p.html ?? p).join('');
  function blocksOf(pieces) {
    let out = '', run = '';
    const flush = () => {
      if (run.trim()) out += /^(?:\s*<a class="anchor"[^>]*><\/a>)+\s*$/.test(run) ? run.trim() : `<p>${run.trim()}</p>\n`;
      run = '';
    };
    for (const p of pieces) {
      if (p === PAR) flush();
      else if (typeof p === 'string') run += p;
      else { flush(); out += p.html + '\n'; }
    }
    flush();
    return out;
  }
  const inline = s => inlineOf(parse(s));
  const block = s => blocksOf(parse(s));
  /* Put a run-in heading at the start of the first paragraph. */
  const runIn = (head, html) => {
    const lead = /^(?:<a class="anchor"[^>]*><\/a>)*/.exec(html)[0], rest = html.slice(lead.length);
    return lead + (rest.startsWith('<p>') ? `<p>${head} ${rest.slice(3)}` : `<p>${head}</p>\n${rest}`);
  };

  function list(env, body, options) {
    const format = /label=((?:\{[^}]*\{[^}]*\}[^}]*\}|\\textup\{[^}]*\}|[^,])*)/.exec(options)?.[1];
    let n = Number(/start=(\d+)/.exec(options)?.[1] ?? 1) - 1;
    const depth = lists.filter(l => l === 'enumerate').length;
    const {parts} = splitTop(body, itemBreak);
    const counter = /\\setcounter\{enumi+\}\{(\d+)\}/.exec(parts[0]);
    if (counter) n = Number(counter[1]);
    lists.push(env);
    const saved = current;
    const items = parts.slice(1).map(raw => {
      let text = raw, mark;
      const own = /^\s*\[/.exec(raw);
      if (own) {
        const end = groupEnd(raw, own[0].length - 1, '[', ']');
        mark = inline(raw.slice(own[0].length, end)); text = raw.slice(end + 1);
      } else if (env === 'enumerate') {
        n++;
        const shown = format
          ? inline(format.replace(/\\arabic\*/g, n).replace(/\\roman\*/g, roman(n)).replace(/\\alph\*/g, alph(n)))
          : [`${n}.`, `(${alph(n)})`, `${roman(n)}.`][depth] ?? `${n}.`;
        mark = shown;
        const bare = format ? shown : [String(n), alph(n), roman(n)][depth] ?? String(n);
        current = {num: (depth && !format ? saved.num : '') + bare, box: saved.box, kind: 'item'};
      } else mark = env === 'description' ? '' : '•';
      return `<li><span class="mark">${mark}</span><div>${block(text)}</div></li>`;
    });
    current = saved;
    lists.pop();
    return `<ul class="list ${env}">${items.join('\n')}</ul>`;
  }

  function columns(spec) {
    const out = [];
    for (let i = 0; i < spec.length; i++) {
      const c = spec[i];
      if ('@><!'.includes(c) || 'pmb'.includes(c)) {
        const at = spec.indexOf('{', i);
        i = groupEnd(spec, at);
        if ('pmb'.includes(c)) out.push('l');
      } else if (c === '*') {
        const a = spec.indexOf('{', i), b = groupEnd(spec, a), d = spec.indexOf('{', b), e = groupEnd(spec, d);
        for (let k = 0; k < Number(spec.slice(a + 1, b)); k++) out.push(...columns(spec.slice(d + 1, e)));
        i = e;
      } else if ('lcr'.includes(c)) out.push(c);
      else if (c === 'X') out.push('l');
    }
    return out;
  }

  function tabular(spec, body) {
    const aligns = columns(spec), rows = splitTop(body, rowBreak).parts;
    const rule = /^\s*\\(?:(toprule|midrule|bottomrule|hline|addlinespace)(?:\s*\[[^\]]*\])?|cmidrule\s*(?:\((?:[^()]|\{[^}]*\})*\))?\s*\{[^}]*\})/;
    let head = [], out = [], sawTop = false;
    for (let row of rows) {
      let ruled = '', m;
      while ((m = rule.exec(row))) {
        row = row.slice(m[0].length);
        if (m[1] === 'toprule') sawTop = true;
        else if (m[1] === 'midrule' && sawTop && !head.length) { head = out; out = []; }
        else if (m[1] === 'midrule' || m[1] === 'hline') ruled = ' class="ruled"';
      }
      if (!row.trim()) continue;
      let col = 0;
      const cells = splitTop(row, (s, i) => s[i] === '&' ? 1 : 0).parts.map(cell => {
        const multi = /^\s*\\multicolumn\s*\{(\d+)\}\s*\{/.exec(cell);
        let align = aligns[col] ?? 'l', span = 1;
        if (multi) {
          const end = groupEnd(cell, multi[0].length - 1), at = cell.indexOf('{', end);
          span = Number(multi[1]); align = columns(cell.slice(multi[0].length, end))[0] ?? align;
          cell = cell.slice(at + 1, groupEnd(cell, at));
        }
        col += span;
        return `<td class="${align}"${span > 1 ? ` colspan="${span}"` : ''}>${inline(cell).trim()}</td>`;
      });
      out.push(`<tr${ruled}>${cells.join('')}</tr>`);
    }
    return `<div class="scroll"><table class="tabular">${head.length ? `<thead>${head.join('')}</thead>` : ''}<tbody>${out.join('\n')}</tbody></table></div>`;
  }

  function bibliography(body) {
    const {parts, marks} = splitTop(body, (s, i) => /^\\bibitem(?:\[[^\]]*\])?\{[^}]*\}/.exec(s.slice(i, i + 300))?.[0].length ?? 0);
    const items = marks.map((mark, i) => {
      const key = local(/\{([^}]*)\}$/.exec(mark)[1]);
      bib[key] = ++count.bib;
      return `<li id="bib-${escapeHtml(key)}"><span class="mark">[${count.bib}]</span><div>${inline(parts[i + 1]).trim()}</div></li>`;
    });
    toc.push({level: 1, num: '', html: 'References', id: 'references'});
    return `<section class="references"><h2 id="references">References</h2><ul class="list">${items.join('\n')}</ul></section>`;
  }

  function environment(name, body) {
    let options = '';
    const takeOption = () => {
      const m = /^\s*\[/.exec(body);
      if (!m) return '';
      const end = groupEnd(body, m[0].length - 1, '[', ']'), value = body.slice(m[0].length, end);
      body = body.slice(end + 1);
      return value;
    };
    const takeGroup = () => {
      const at = body.indexOf('{'), end = groupEnd(body, at), value = body.slice(at + 1, end);
      body = body.slice(end + 1);
      return value;
    };
    if (DISPLAY.test(name)) return {html: display(name, body)};
    if (THEOREMS[name]) {
      const note = takeOption(), num = step('theorem'), id = box(), saved = current;
      current = {num, box: id, kind: name};
      const text = block(body);
      const head = `<span class="head"><b>${THEOREMS[name]} ${num}</b>${note ? ` (${inline(note)})` : ''}.</span>`;
      current = saved;
      if (name === 'theorem') toc.push({level: 3, num: `Theorem ${num}`, html: note ? inline(note) : '', id});
      return {html: `<div class="theorem ${name}${UPRIGHT.has(name) ? ' upright' : ''}" id="${id}" data-dest="theorem.${num}">${runIn(head, text)}</div>`};
    }
    switch (name) {
      case 'proof': {
        const note = takeOption(), symbol = macros['\\qedsymbol'];
        const text = block(body), sign = macros['\\qedsymbol'] !== symbol ? inline(macros['\\qedsymbol']) : '∎';
        if (symbol === undefined) delete macros['\\qedsymbol']; else macros['\\qedsymbol'] = symbol;
        const html = runIn(`<em class="head">${note ? inline(note) : 'Proof'}.</em>`, text).trimEnd();
        const end = `<span class="qed" title="End of proof">${sign}</span>`;
        return {html: `<div class="proof">${html.endsWith('</p>') ? html.slice(0, -4) + end + '</p>' : html + end}</div>`};
      }
      case 'enumerate': case 'itemize': case 'description':
        options = takeOption();
        return {html: list(name, body, options)};
      case 'tabular': {
        takeOption();
        return {html: tabular(takeGroup(), body)};
      }
      case 'table': case 'figure': {
        takeOption();
        const id = box(), saved = current, link = figureLink;
        const num = String(++count[name]);
        current = {num, box: id, kind: name}; figureLink = count.section ? `section.${thesection()}` : '';
        const html = block(body);
        current = saved; figureLink = link;
        return {html: `<figure class="${name}" id="${id}">${html}</figure>`};
      }
      case 'tikzpicture': {
        const text = figureText;
        figureText = '';
        return {html: `<div class="drawing"><a data-pdf="${count.section ? `section.${thesection()}` : ''}">Drawing: open this section in the PDF ↗</a>${text ? `<p>${text}</p>` : ''}</div>`};
      }
      case 'thebibliography':
        takeGroup();
        return {html: bibliography(body)};
      case 'abstract':
        return {html: `<div class="chapter-abstract"><div class="eyebrow">Abstract</div>${block(body)}</div>`};
      case 'quote':
        return {html: `<blockquote>${block(body)}</blockquote>`};
      case 'minipage':
        takeOption(); takeGroup();
        return {html: block(body)};
      case 'center': case 'samepage':
        return {html: `<div class="${name}">${block(body)}</div>`};
    }
    problem('environment ' + name);
    return {html: block(body)};
  }

  function reference(raw, parens) {
    const label = local(raw.trim());
    return hold('ref', {label, parens});
  }

  function parse(s) {
    const out = [], closers = [];
    let i = 0, m;
    const skip = () => { while (/\s/.test(s[i] ?? '')) i++; };
    const arg = () => {
      skip();
      if (s[i] === '{') { const end = groupEnd(s, i), value = s.slice(i + 1, end); i = end + 1; return value; }
      if (s[i] === '\\') { const t = /^\\(?:[a-zA-Z]+|[^])/.exec(s.slice(i, i + 40))[0]; i += t.length; return t; }
      return s[i++] ?? '';
    };
    const option = () => {
      const at = i;
      skip();
      if (s[i] !== '[') { i = at; return null; }
      const end = groupEnd(s, i, '[', ']'), value = s.slice(i + 1, end);
      i = end + 1;
      return value;
    };
    const math = (tex, kind) => out.push(kind === 'display' ? {html: `<div class="display">${hold('display', tex)}</div>`} : hold('inline', tex));

    while (i < s.length) {
      const c = s[i];
      if (c === '\n' && (m = /^\n[ \t]*\n\s*/.exec(s.slice(i, i + 400)))) { out.push(PAR); i += m[0].length; continue; }
      if (c === '$') {
        const wide = s[i + 1] === '$', from = i + (wide ? 2 : 1);
        let j = from;
        while (j < s.length && s[j] !== '$') j = s[j] === '\\' ? j + 2 : s[j] === '{' ? groupEnd(s, j) + 1 : j + 1;
        math(s.slice(from, j), wide ? 'display' : 'inline');
        i = j + (wide ? 2 : 1);
        continue;
      }
      if (c === '{') {
        const end = groupEnd(s, i), pieces = parse(s.slice(i + 1, end));
        i = end + 1;
        if (pieces.some(p => typeof p !== 'string')) out.push(...pieces); else out.push(pieces.join(''));
        continue;
      }
      if (c === '~') { out.push('&nbsp;'); i++; continue; }
      if (c === '-' && (m = /^--+/.exec(s.slice(i, i + 4)))) { out.push(m[0].length === 2 ? '–' : '—'); i += m[0].length; continue; }
      if (c === '`') { const two = s[i + 1] === '`'; out.push(two ? '“' : '‘'); i += two ? 2 : 1; continue; }
      if (c === "'") { const two = s[i + 1] === "'"; out.push(two ? '”' : '’'); i += two ? 2 : 1; continue; }
      if (c !== '\\') {
        m = /^(?:[^\\${}~`'\n-]|\n(?![ \t]*\n)|-(?!-))+/.exec(s.slice(i));
        if (!m) { i++; continue; }
        out.push(escapeHtml(m[0])); i += m[0].length;
        continue;
      }

      const name = (/^[a-zA-Z]+/.exec(s.slice(i + 1, i + 60)) ?? [s[i + 1] ?? ''])[0];
      i += 1 + name.length;
      const word = /^[a-zA-Z]/.test(name);
      if (name === '(' || name === '[') {
        const end = s.indexOf(name === '(' ? '\\)' : '\\]', i), stop = end < 0 ? s.length : end;
        math(s.slice(i, stop), name === '(' ? 'inline' : 'display');
        i = stop + 2;
        continue;
      }
      if (name === '\\') { if (s[i] === '*') i++; option(); out.push('<br>'); continue; }
      if (ACCENTS[name] && !(word && macros['\\' + name])) {
        const base = arg(), text = base === '\\i' ? 'i' : base === '\\j' ? 'j' : inline(base);
        out.push((text.slice(0, 1) + ACCENTS[name]).normalize('NFC') + text.slice(1));
        continue;
      }
      if (word && s[i] === '*' && /^(?:sub)*section$/.test(name)) { i++; heading(name, arg(), true, out); continue; }
      if (/^(?:sub)*section$/.test(name)) { option(); heading(name, arg(), false, out); continue; }
      if (macros['\\' + name] !== undefined && !(name in LETTERS && !word)) {
        // A macro of the chapter in running text: words, or a symbol that belongs to a formula.
        const body = macros['\\' + name], n = Math.max(0, ...[...body.matchAll(/#(\d)/g)].map(x => Number(x[1])));
        const values = Array.from({length: n}, arg);
        out.push(...parse(body.replace(/#(\d)/g, (_, k) => values[k - 1])));
        continue;
      }
      if (name in LETTERS) { if (word) skip(); out.push(LETTERS[name]); continue; }
      if (name in STYLES) {
        const pieces = parse(arg()), tag = STYLES[name];
        if (pieces.some(p => typeof p !== 'string' && p !== PAR)) out.push(...pieces);
        else out.push(`<${tag}>${inlineOf(pieces)}</${tag.split(' ')[0]}>`);
        continue;
      }
      if (name in SWITCHES) {
        skip();
        if (SWITCHES[name]) { out.push(`<${SWITCHES[name]}>`); closers.unshift(`</${SWITCHES[name]}>`); }
        continue;
      }
      if (name in SILENT) { if (name === 'linebreak' || name === 'pagebreak') option(); if (s[i] === '*') i++; for (let k = SILENT[name]; k; k--) arg(); continue; }

      switch (name) {
        case 'begin': {
          const env = arg(), open = `\\begin{${env}}`, close = `\\end{${env}}`;
          let depth = 1, j = i;
          while (depth) {
            const a = s.indexOf(open, j), b = s.indexOf(close, j);
            if (b < 0) { problem('unclosed ' + env); j = s.length + close.length; break; }
            if (a >= 0 && a < b) { depth++; j = a + open.length; } else { depth--; j = b + close.length; }
          }
          out.push(environment(env, s.slice(i, j - close.length)));
          i = j;
          break;
        }
        case 'label': out.push(setLabel(arg())); break;
        case 'ref': out.push(reference(arg(), false)); break;
        case 'eqref': out.push(reference(arg(), true)); break;
        case 'cite': {
          const note = option(), keys = arg().split(',').map(k => local(k.trim()));
          out.push(hold('cite', {keys, note: note === null ? '' : inline(note)}));
          break;
        }
        case 'href': {
          const url = arg().replace(/\\([#%&_~])/g, '$1').trim(), text = inline(arg());
          out.push(`<a href="${escapeHtml(url)}">${text}</a>`);
          break;
        }
        case 'url': { const url = arg().replace(/\\([#%&_~])/g, '$1').trim(); out.push(`<a class="url" href="${escapeHtml(url)}">${escapeHtml(url)}</a>`); break; }
        case 'path': out.push(`<span class="url">${escapeHtml(arg().replace(/\\([#%&_])/g, '$1'))}</span>`); break;
        case 'par': out.push(PAR); break;
        case 'qedsymbol': out.push('∎'); break;
        case 'newline': out.push('<br>'); break;
        case 'part': title = inline(arg()); current = {num: chapter.code, box: 'title', kind: 'part'}; break;
        case 'paragraph': out.push(PAR, `<b class="run">${inline(arg())}</b> `); break;
        case 'caption': {
          option();
          const kind = current.kind === 'table' ? 'Table' : 'Figure';
          out.push({html: `<figcaption><b>${kind} ${current.num}.</b> ${inline(arg())}</figcaption>`});
          break;
        }
        case 'footnote': {
          const n = notes.push('') ;
          notes[n - 1] = block(arg());
          out.push(`<sup><a class="note" id="noteref-${n}" href="#note-${n}">${n}</a></sup>`);
          break;
        }
        case 'ReaderFigure': figureText = inline(arg()); break;
        case 'texorpdfstring': { const shown = arg(); arg(); out.push(...parse(shown)); break; }
        case 'resizebox': arg(); arg(); out.push(...parse(arg())); break;
        case 'setcounter': arg(); arg(); break;
        case 'newcommand': case 'renewcommand': case 'providecommand': {
          if (s[i] === '*') i++;
          const macro = arg().trim(); option();
          if (option() !== null) problem('macro with a default argument: ' + macro);
          macros[macro] = arg();
          break;
        }
        case 'ifcsname': {
          const end = s.indexOf('\\endcsname', i), key = s.slice(i, end).trim(), fi = s.indexOf('\\fi', end);
          const [yes, no = ''] = s.slice(end + 10, fi).split('\\else');
          out.push(...parse(chapter.siblings?.[key.replace('r@part:', '')] ? yes : no));
          i = fi + 3;
          break;
        }
        case 'ifdim': { const fi = s.indexOf('\\fi', i); i = fi < 0 ? s.length : fi + 3; break; }
        default:
          // A symbol outside dollars, as in the body of a macro such as \mathbb P.
          problem('command \\' + name);
      }
    }
    if (closers.length) out.push(closers.join(''));
    return out;
  }

  function heading(name, raw, starred, out) {
    const level = name === 'section' ? 1 : name === 'subsection' ? 2 : 3, id = box();
    let num = '';
    if (!starred) {
      if (level === 1) { count.section++; count.subsection = count.theorem = count.equation = 0; num = thesection(); }
      else num = `${thesection()}.${++count.subsection}`;
      current = {num, box: id, kind: name};
    }
    const html = inline(raw);
    toc.push({level, num, html, id});
    out.push({html: `<h${level + 1} id="${id}">${num ? `<span class="num">${num}</span> ` : ''}${html}</h${level + 1}>`});
  }

  /* Formulas and references, now that every number is known. */
  const cache = new Map();
  const refHtml = ({label, parens}) => {
    const wrap = text => parens ? `(${text})` : text;
    const other = /^part:(.+)$/.exec(label);
    if (other && other[1] !== chapter.slug && chapter.siblings?.[other[1]])
      return `<a href="read.html?c=${chapter.part}/${other[1]}">${wrap(chapter.siblings[other[1]])}</a>`;
    if (!labels[label]) { problem('reference to ' + label); return wrap('?'); }
    return `<a class="ref" href="#${escapeHtml(label)}">${wrap(labels[label].num)}</a>`;
  };
  /* A column span of an array: the cell, then the empty columns that it covers. */
  function spans(tex) {
    for (let m; (m = /\\multicolumn\s*\{(\d+)\}\s*\{/.exec(tex));) {
      const end = groupEnd(tex, m.index + m[0].length - 1), at = tex.indexOf('{', end + 1), close = groupEnd(tex, at);
      tex = tex.slice(0, m.index) + tex.slice(at + 1, close) + '&'.repeat(m[1] - 1) + tex.slice(close + 1);
    }
    return tex;
  }
  function typeset(tex, displayMode) {
    const words = /^\s*\\parbox\s*\{[^}]*\}\s*\{/.exec(tex);
    if (words) {
      const end = groupEnd(tex, words[0].length - 1), num = /\\tag\{([^}]*)\}/.exec(tex.slice(end));
      return `<p class="words">${settle(inline(tex.slice(words[0].length, end)))}${num ? ` <span class="number">(${num[1]})</span>` : ''}</p>`;
    }
    const key = (displayMode ? 'D' : 'I') + tex;
    if (cache.has(key)) return cache.get(key);
    const ready = spans(tex)
      .replace(/\\(?:uses|proves|evidence|ReaderFocus|ReaderCites|label)\s*\{[^}]*\}/g, '')
      .replace(/\\(eq)?ref\s*\{([^}]*)\}/g, (_, eq, raw) => {
        const label = local(raw.trim());
        if (!labels[label]) { problem('reference to ' + label); return '?'; }
        const text = labels[label].num.replace(/<[^>]*>/g, '');
        return `\\href{#${label}}{\\text{${eq ? `(${text})` : text}}}`;
      })
      .replace(/\\cite\s*(?:\[([^\]]*)\])?\s*\{([^}]*)\}/g, (_, note, keys) =>
        `\\text{[${keys.split(',').map(k => bib[local(k.trim())] ?? '?').join(', ')}${note ? ', ' + note : ''}]}`)
      .replace(/\\begin\{psmallmatrix\}/g, '\\left(\\begin{smallmatrix}').replace(/\\end\{psmallmatrix\}/g, '\\end{smallmatrix}\\right)')
      .replace(/\\emph(?![a-zA-Z])/g, '\\textit')
      .replace(/\\qedhere(?![a-zA-Z])/g, '')
      .replace(/\\lhook\s*\\joinrel\s*\\longrightarrow/g, '\\hookrightarrow')
      .replace(/\\(?:toprule|midrule|bottomrule)(?![a-zA-Z])/g, '\\hline')
      .replace(/(\\begin\{array\}\s*\{)((?:[^{}]|\{[^{}]*\})*)\}/g, (_, open, spec) => open + spec.replace(/[@!]\{[^{}]*\}/g, '') + '}')
      .replace(/\\renewcommand\s*\{?\\arraystretch\}?/g, '\\def\\arraystretch')
      .replace(/\n\s*\n/g, '\n');
    let html;
    try {
      html = katex.renderToString(ready, {displayMode, macros: {...macros}, strict: false, throwOnError: true,
        trust: context => context.command === '\\href' && context.url.startsWith('#')});
    } catch (error) {
      problem('formula: ' + String(error.message).slice(0, 160) + ' in ' + ready.trim().slice(0, 100));
      html = `<code class="bad">${escapeHtml(tex)}</code>`;
    }
    cache.set(key, html);
    return html;
  }
  const settle = html => html.replace(/\uE000(\d+)\uE001/g, (_, k) => {
    const [kind, value] = maths[k];
    if (kind === 'ref') return refHtml(value);
    if (kind === 'cite') return `<span class="cite">[${value.keys.map(key => {
      if (!bib[key]) problem('citation of ' + key);
      return `<a class="ref" href="#bib-${escapeHtml(key)}">${bib[key] ?? '?'}</a>`;
    }).join(', ')}${value.note ? ', ' + settle(value.note) : ''}]</span>`;
    return typeset(value, kind === 'display');
  });

  const body = block(stripComments(source));
  const footnotes = notes.length ? `<section class="notes"><h2>Notes</h2><ul class="list">${notes.map((html, k) =>
    `<li id="note-${k + 1}"><span class="mark"><a href="#noteref-${k + 1}">${k + 1}</a></span><div>${html}</div></li>`).join('')}</ul></section>` : '';
  const words = Object.values(THEOREMS).join('|') + '|Section|Table|Figure|Chapter|Equation';
  const html = settle(body + footnotes)
    .replace(new RegExp(`\\b((?:${words})&nbsp;)(<a (?:class="ref" )?href="[^"]*">)`, 'g'), '$2$1');
  for (const [, l] of Object.entries(labels)) l.num = settle(String(l.num));
  return {title: settle(title), html, toc: toc.map(t => ({...t, html: settle(t.html)})), labels, bib, errors, formulas: cache.size};
}

/* ---- The files of the volume ---- */

async function text(path) {
  const response = await fetch(path);
  if (!response.ok) throw new Error(`${path}: ${response.status}`);
  return response.text();
}
const orders = {};
/* {letter, title, slugs, siblings} of a part, from the list of its chapters. */
function order(part) {
  return orders[part] ??= text(`assembled/front/${part}/chapters.tex`).then(tex => {
    const [, letter, title] = /\\VolumePart\{([A-Z])\}\{([^}]*)\}/.exec(tex);
    const slugs = [...tex.matchAll(/\\input\{assembled\/[\w-]+\/([\w-]+)\}/g)].map(m => m[1]);
    return {letter, title, slugs, siblings: Object.fromEntries(slugs.map((slug, i) => [slug, letter + (i + 1)]))};
  });
}
async function load(part, slug, katex) {
  const [volume, source] = await Promise.all([order(part), text(`assembled/${part}/${slug}.tex`)]);
  const chapter = {part, slug, code: volume.siblings[slug], siblings: volume.siblings};
  if (!chapter.code) throw new Error(`${slug} is not a chapter of ${part}`);
  return {chapter, volume, result: convert(source, chapter, katex)};
}

window.TexReader = {convert, order, load, text, SYNTHESIS};

/* ---- The page ---- */

const article = document.querySelector('#chapter');
if (!article) return;
const $ = selector => document.querySelector(selector);

async function show() {
  const [, part, slug] = /^([a-z0-9-]+)\/([a-z0-9-]+)$/.exec(new URLSearchParams(location.search).get('c') ?? '') ?? [];
  if (!slug) throw new Error('This address names no chapter.');
  const {chapter, volume, result} = await load(part, slug, window.katex);
  const pdf = part === SYNTHESIS ? `preprints/${slug}.pdf` : `${part}.pdf`;
  const dest = name => pdf + (name ? `#nameddest=${name}` : '');
  const plain = document.createElement('div');
  plain.innerHTML = result.title;
  plain.querySelectorAll('.katex-html').forEach(e => e.remove());
  document.title = `${chapter.code} · ${plain.textContent}`;
  $('#part').textContent = `Part ${volume.letter}. ${volume.title} · Chapter ${chapter.code}`;
  $('#title').innerHTML = result.title;
  $('#pdf').href = dest(part === SYNTHESIS ? '' : `part.${chapter.code}`);
  $('#tex').href = `assembled/${part}/${slug}.tex`;
  $('#table').href = `theorems.html#${slug}`;
  $('#actions').hidden = false;
  article.innerHTML = result.html;
  article.querySelectorAll('[data-pdf]').forEach(a => { a.href = dest(a.dataset.pdf); });
  $('#toc').innerHTML = result.toc.map(t => `<a class="level-${t.level}" href="#${t.id}">${t.num ? `<span class="num">${t.num}</span> ` : ''}${t.html}</a>`).join('');
  $('#contents').open = matchMedia('(min-width: 1001px)').matches;
  $('#contents').hidden = false;
  if (result.errors.length) console.warn('read.js:', result.errors);

  const at = volume.slugs.indexOf(slug), near = [[at - 1, '← '], [at + 1, '']];
  $('#near').innerHTML = near.map(([k, arrow]) => volume.slugs[k]
    ? `<a href="read.html?c=${part}/${volume.slugs[k]}">${arrow}Chapter ${volume.letter}${k + 1}${arrow ? '' : ' →'}</a>` : '<span></span>').join('');
  previews();
  jump();
  addEventListener('hashchange', jump);
  follow();
  otherChapters();
  disclosure();
}

/* Labels sit inside what they name: go to the whole statement, heading or display. */
function target(hash) {
  const mark = document.getElementById(decodeURIComponent(hash.replace(/^#/, '')));
  return mark?.classList.contains('anchor') ? mark.closest('.theorem,.display,figure,li') ?? headingOf(mark) : mark;
}
function headingOf(mark) {
  const before = mark.previousElementSibling;
  return before && /^H[2-4]$/.test(before.tagName) ? before : mark.parentElement.tagName === 'P' && mark.parentElement.firstElementChild === mark
    && /^H[2-4]$/.test(mark.parentElement.previousElementSibling?.tagName ?? '') ? mark.parentElement.previousElementSibling : mark;
}
function jump() {
  document.querySelector('.reached')?.classList.remove('reached');
  const found = location.hash.length > 1 && target(location.hash);
  if (!found) return;
  found.scrollIntoView();
  found.classList.add('reached');
}

/* Mark the current section in the contents. */
function follow() {
  const links = new Map([...document.querySelectorAll('#toc a')].map(a => [a.getAttribute('href').slice(1), a]));
  const places = [...links.keys()].map(id => document.getElementById(id)).filter(e => e && /^H[23]$/.test(e.tagName));
  let waiting = false;
  const update = () => {
    waiting = false;
    let now = null;
    for (const e of places) { if (e.getBoundingClientRect().top > 140) break; now = e; }
    document.querySelector('#toc .now')?.classList.remove('now');
    if (now) links.get(now.id).classList.add('now');
  };
  addEventListener('scroll', () => { if (!waiting) { waiting = true; requestAnimationFrame(update); } }, {passive: true});
  update();
}

/* The TeX links chapters of other parts to their PDF. Send these to the reader. */
async function otherChapters() {
  for (const a of article.querySelectorAll(`a[href^="${PAGES}"]`)) {
    const path = a.getAttribute('href').slice(PAGES.length);
    const preprint = /^preprints\/([\w-]+)\.pdf$/.exec(path), numbered = /^([\w-]+)\.pdf#nameddest=part\.([A-Z]\d+)$/.exec(path);
    if (preprint) a.href = `read.html?c=${SYNTHESIS}/${preprint[1]}`;
    else if (numbered) {
      const {slugs} = await order(numbered[1]).catch(() => ({slugs: []}));
      const slug = slugs[Number(numbered[2].slice(1)) - 1];
      if (slug) a.href = `read.html?c=${numbered[1]}/${slug}`;
    }
  }
}

async function disclosure() {
  const source = await text('disclosure.tex').catch(() => '');
  if (source) $('#disclosure').innerHTML = convert(source, {code: '', part: '', slug: ''}, window.katex).html.replace(/ id="[^"]*"/g, '');
}

/* Rest on a reference to see what it names. */
function previews() {
  const desktop = matchMedia('(hover: hover) and (pointer: fine) and (min-width: 800px)');
  const tip = document.createElement('aside');
  tip.id = 'paper-preview'; tip.className = 'reader-preview'; tip.hidden = true;
  tip.setAttribute('role', 'tooltip');
  document.body.append(tip);
  let timer, current;
  const close = () => { clearTimeout(timer); current = null; tip.hidden = true; };
  const open = link => {
    const found = target(link.getAttribute('href'));
    if (!found) return;
    const copy = found.cloneNode(true);
    copy.classList.remove('reached');
    copy.querySelectorAll('[id]').forEach(e => e.removeAttribute('id'));
    copy.removeAttribute('id');
    tip.replaceChildren(copy);
    tip.style.maxHeight = ''; tip.hidden = false;
    const at = link.getBoundingClientRect(), below = innerHeight - at.bottom - 24, above = at.top - 24;
    const under = below >= tip.offsetHeight || below >= above;
    tip.style.maxHeight = Math.max(160, under ? below : above) + 'px';
    tip.style.top = Math.max(16, under ? at.bottom + 8 : at.top - 8 - tip.offsetHeight) + 'px';
    tip.style.left = Math.max(16, Math.min(at.left, document.documentElement.clientWidth - tip.offsetWidth - 16)) + 'px';
  };
  document.addEventListener('mouseover', event => {
    if (!desktop.matches) return;
    if (tip.contains(event.target)) { clearTimeout(timer); return; }
    const link = event.target.closest?.('#chapter a[href^="#"]');
    if (link && link === current) { clearTimeout(timer); return; }
    clearTimeout(timer);
    if (link) timer = setTimeout(() => { current = link; open(link); }, 180);
    else if (!tip.hidden) timer = setTimeout(close, 220);
  });
  addEventListener('scroll', close, {passive: true});
  addEventListener('keydown', event => { if (event.key === 'Escape') close(); });
  tip.addEventListener('click', event => { if (event.target.closest('a')) close(); });
}

addEventListener('DOMContentLoaded', () => show().catch(error => {
  $('#title').textContent = 'This chapter could not be opened';
  article.innerHTML = `<p>${escapeHtml(error.message)}</p><p><a href="./">See all chapters</a>, with a PDF of each part.</p>`;
}));
})();

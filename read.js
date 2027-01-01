/* The reader of a chapter: read.html?c=PART/SLUG#LABEL

It fetches the published TeX of the chapter, assembled/PART/SLUG.tex, and typesets it here. The number
of the chapter and its neighbours come from assembled/front/PART/chapters.tex. Nothing is prepared
when a chapter is released. convert() is pure text to HTML, and lists in `errors` what it does not know.
The meanings of the symbols come from chapters/PART/SLUG/symbols.tex, and tikz.js draws the figures. */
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
  begingroup: 0, endgroup: 0, newblock: 0, microtypesetup: 1, setlength: 2, hspace: 1, vspace: 1, evidence: 1, ReaderPlate: 1, ReaderInteractive: 1, ReaderFormerly: 1,
  ReaderScope: 2, ReaderScopeEnd: 0};
const BASE_MACROS = {'\\Q': '\\mathbb Q', '\\R': '\\mathbb R', '\\C': '\\mathbb C', '\\Z': '\\mathbb Z', '\\E': '\\mathbb E',
  '\\dd': '\\mathrm d', '\\ii': '\\mathrm i', '\\ensuremath': '#1'};
const PAR = {par: true};

const escapeHtml = s => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
// Only web addresses become links.
const webLink = (url, text, cls = '') => /^https?:\/\//i.test(url) ? `<a${cls} href="${escapeHtml(url)}">${text}</a>` : text;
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

/* What a formula holds besides symbols: names set upright, control words, environments with their columns, lengths.
   These rules, and those of decorate() below, are those of the main Reader (papers/site/readers/notation.js). */
const PLAIN = new RegExp('^(?:' + [
  '\\\\begin\\{array\\}(?:\\[[^\\]]*\\])?\\{(?:[^{}]|\\{[^{}]*\\})*\\}', '\\\\(?:begin|end|tag|hspace|vspace|phantom|href|color)\\*?\\{[^{}]*\\}',
  '\\\\(?:text(?:up|it|bf|rm|sf|tt|normal)?|[mh]box|operatorname\\*?|math(?:rm|bb|cal|sf|bf|frak|it|tt|scr))(?:\\{(?:[^{}]|\\{[^{}]*\\})*\\}|\\s+[A-Za-z])',
  '\\\\genfrac(?:\\\\[^a-zA-Z]|\\{[^{}]*\\}|[^a-zA-Z{\\\\]){2}\\{[^{}]*\\}',
  '\\\\(?:m?kern|m?skip|hskip|raisebox|rule)\\s*-?[0-9.]+\\s*[a-z]{2}', '\\\\\\\\\\[[^\\]]*\\]', '\\\\def\\\\arraystretch\\s*\\{[^{}]*\\}', '\\\\rm\\s+[A-Za-z]+',
  '\\\\[a-zA-Z]+', '\\\\[^a-zA-Z]'].join('|') + ')');
const ON_OPERATOR = /(?:\\(?:otimes|oplus|boxtimes|times|cong|simeq|sim|sum|prod|int|bigoplus)|\||\\operatorname\{[a-zA-Z]+\}(?:\^(?:[0-9]|\{[0-9]+\}))?)_$/;

/* Mark each symbol of a formula that has a meaning here. forms: Map of spelling to number, longest first. */
function decorate(source, forms) {
  let tex = '';
  for (let i = 0; i < source.length;) {
    const rest = source.slice(i);
    let form;
    for (const f of forms.keys()) {
      // A subscript belongs to the name before it, unless it stands on an operator as in \sum_d.
      if (!rest.startsWith(f) || source[i - 1] === '_' && !ON_OPERATOR.test(source.slice(0, i))) continue;
      const after = rest[f.length] ?? '';
      // The d of a differential such as dx is not a symbol.
      if (f === 'd' && /[a-zA-Z]/.test(after) && (source.includes('\\int') || source.slice(0, i).endsWith('\\,'))) continue;
      if (after !== '_' && !(/\\[a-zA-Z]+$/.test(f) && /[a-zA-Z]/.test(after))) { form = f; break; }
    }
    if (form) {
      // Attach both scripts to the same base, as in C_6^2. In f(X) the argument keeps its own meaning.
      const power = form.includes('_') ? /^\^(?:\{[^{}]*\}|[0-9])/.exec(rest.slice(form.length))?.[0] ?? '' : '';
      const call = /^(.+)\(([a-zA-Z]+)\)$/.exec(form);
      const token = call && [...call[2]].every(letter => forms.has(letter)) ? call[1] : form + power;
      tex += `{\\htmlData{symbol=${forms.get(form)}}{${token}}}`;
      i += token.length;
    } else {
      const token = PLAIN.exec(rest)?.[0] ?? rest[0];
      tex += token; i += token.length;
    }
  }
  return tex;
}

/* The entries of symbols.tex: [{scope, forms, title, kind, meaning, limits, source}], and the scopes that share them. */
function readSymbols(text) {
  const symbols = [], byName = new Map(), uses = [], found = /\\Reader(Symbol|Alias|Use)(?![a-zA-Z])/g;
  text = stripComments(text);
  for (let m; (m = found.exec(text));) {
    const values = [];
    let i = m.index + m[0].length;
    for (let k = m[1] === 'Symbol' ? 7 : 3; k; k--) {
      while (/\s/.test(text[i] ?? '')) i++;
      if (text[i] !== '{') break;
      const end = groupEnd(text, i);
      values.push(text.slice(i + 1, end).trim()); i = end + 1;
    }
    found.lastIndex = i;
    const spelling = s => s.replace(/^\$([^]*)\$$/, '$1');
    if (m[1] === 'Symbol') {
      const [scope, form, title, kind, meaning, limits, source] = values;
      byName.set(scope + ' ' + spelling(form), symbols.length);
      symbols.push({scope, forms: [spelling(form)], title, kind, meaning, limits, source: source || scope});
    } else if (m[1] === 'Alias') {
      const entry = symbols[byName.get(values[0] + ' ' + spelling(values[1]))];
      entry?.forms.push(...splitTop(values[2], (s, k) => s[k] === ',' ? 1 : 0).parts.map(s => spelling(s.trim())));
    } else uses.push({scope: values[0], from: values[1], form: spelling(values[2])});
  }
  const places = new Map(), put = (scope, form, k) => { if (!places.has(scope)) places.set(scope, new Map()); if (form) places.get(scope).set(form, k); };
  symbols.forEach((entry, k) => entry.forms.forEach(form => put(entry.scope, form, k)));
  for (const {scope, from, form} of uses) {
    const k = byName.get(from + ' ' + form);
    if (k !== undefined) symbols[k].forms.forEach(f => put(scope, f, k));
  }
  return {symbols, places};
}

/* chapter: {code, part, slug, siblings: {slug: code}} */
function convert(source, chapter, katex, symbolSource = '', lazy = false) {
  const synthesis = chapter.part === SYNTHESIS;
  const prefix = synthesis || !chapter.code ? '' : chapter.code + '.';
  const errors = [], labels = {}, bib = {}, toc = [], notes = [], maths = [], macros = {...BASE_MACROS};
  const count = {section: 0, subsection: 0, theorem: 0, equation: 0, figure: 0, table: 0, box: 0, bib: 0};
  const sep = chapter.slug + '--';
  const local = label => label.replace(sep, '');
  let title = '', current = {num: '', box: ''}, figureText = '', figureLink = '', lists = [];
  const {symbols, places} = readSymbols(symbolSource), drawings = [];
  // Where a formula stands, from its section inwards. Each place gathers the names that symbols.tex can use for it.
  const opening = {names: [], proofOf: []};
  let chain = [opening], statement = null, firstSection = null;
  const within = place => { const outer = chain; chain = [...chain, place]; return () => { chain = outer; }; };
  const namesOf = place => [...place.names, ...place.proofOf.flatMap(p => typeof p === 'string' ? ['proof-' + p] : p.names.map(n => 'proof-' + n))];

  const problem = text => { if (!errors.includes(text)) errors.push(text); };
  const box = () => 'box-' + (++count.box);
  const thesection = () => prefix + count.section;
  const step = name => `${thesection()}.${++count[name]}`;
  // Numbers and formulas may point forward, so both wait until the whole text has been read.
  const hold = (kind, value) => { maths.push([kind, value, chain]); return `\uE000${maths.length - 1}\uE001`; };
  const setLabel = raw => {
    const label = local(raw.trim());
    if (labels[label]) problem('label twice: ' + label);
    labels[label] = {...current};
    chain[chain.length - 1].names.push(label);
    if (!inProof) owner = {label, proof: false};
    return `<a class="anchor" id="${escapeHtml(label)}"></a>`;
  };
  // The links of the results, from the macros of reader-annotations.tex. Each belongs to the last label before it,
  // or to the proof that it stands in or after. What a statement names is its context, and what a proof names it uses.
  const links = {}, titles = {};
  let owner = null, inProof = false, waits = false;
  function annotate(macro, raw) {
    const keys = raw.split(',').map(key => local(key.trim())).filter(Boolean);
    if (macro === 'proves') { owner = {label: keys[0], proof: true}; return; }
    if (!owner?.label || !keys.length) return;
    const node = links[owner.label] ??= {uses: [], context: [], sources: [], partOf: '', focus: ''};
    if (macro === 'ReaderPartOf') node.partOf = keys[0];
    else if (macro === 'ReaderFocus') node.focus = keys[0];
    else {
      const list = macro === 'ReaderCites' ? node.sources : THEOREMS[labels[owner.label]?.kind] && !owner.proof ? node.context : node.uses;
      for (const key of keys) if (key !== owner.label && !list.includes(key)) list.push(key);
    }
  }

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
      const place = {names: [], proofOf: []}, leave = within(place);
      const text = block(body);
      leave();
      statement = place;
      if (!inProof) owner = place.names.length ? {label: place.names[0], proof: false} : null;
      if (note) titles[id] = inline(note);
      const head =`<span class="head"><b>${place.names.length ? `<a class="self" href="#${escapeHtml(place.names[0])}">${THEOREMS[name]} ${num}</a>` : `${THEOREMS[name]} ${num}`}</b>${note ? ` (${inline(note)})` : ''}.</span>`;
      current = saved;
      if (name === 'theorem') toc.push({level: 3, num: `Theorem ${num}`, html: note ? inline(note) : '', id});
      return {html: `<div class="theorem ${name}${UPRIGHT.has(name) ? ' upright' : ''}" id="${id}" data-dest="theorem.${num}">${runIn(head, text)}</div>`};
    }
    switch (name) {
      case 'proof': {
        const note = takeOption(), symbol = macros['\\qedsymbol'];
        const named = [...(note + ' ' + (/\\proves\s*\{[^}]*\}/.exec(body)?.[0] ?? '')).matchAll(/\\(?:ref|proves)\s*\{([^}]*)\}/g)].map(m => local(m[1].trim()));
        const leave = within({names: [], proofOf: named.length ? named : statement ? [statement] : []});
        const outer = inProof, proved = named[0] ?? statement?.names[0];
        owner = proved ? {label: proved, proof: true} : null;
        inProof = true;
        const text = block(body), sign = macros['\\qedsymbol'] !== symbol ? inline(macros['\\qedsymbol']) : '∎';
        if (symbol === undefined) delete macros['\\qedsymbol']; else macros['\\qedsymbol'] = symbol;
        leave();
        inProof = outer;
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
        const text = figureText, here = chain;
        figureText = '';
        // The page draws it, since the size of a text is known only there.
        drawings.push({source: body, text, dest: count.section ? `section.${thesection()}` : '',
          label: tex => { const outer = chain; chain = here; const html = settle(inline(tex)); chain = outer; return html; }});
        return {html: `<div class="tikz" data-drawing="${drawings.length - 1}"></div>`};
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
        case 'uses': case 'proves': case 'ReaderCites': case 'ReaderFocus': case 'ReaderPartOf': annotate(name, arg()); break;
        case 'ref': out.push(reference(arg(), false)); break;
        case 'eqref': out.push(reference(arg(), true)); break;
        case 'cite': {
          const note = option(), keys = arg().split(',').map(k => local(k.trim()));
          out.push(hold('cite', {keys, note: note === null ? '' : inline(note)}));
          break;
        }
        case 'href': {
          const url = arg().replace(/\\([#%&_~])/g, '$1').trim(), text = inline(arg());
          out.push(webLink(url, text));
          break;
        }
        case 'url': { const url = arg().replace(/\\([#%&_~])/g, '$1').trim(); out.push(webLink(url, escapeHtml(url), ' class="url"')); break; }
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
    const place = {names: [], proofOf: [], heading: id};
    if (level === 1) { chain = [place]; firstSection ??= place; } else if (level === 2) chain = [chain[0], place];
    const html = inline(raw);
    toc.push({level, num, html, id});
    titles[id] = html;
    owner = null;
    out.push({html: `<h${level + 1} id="${id}">${num ? `<span class="num">${num}</span> ` : ''}${html}</h${level + 1}>`});
  }

  /* Formulas and references, now that every number is known. */
  const unmarked = [], cache = new Map(), known = new Map();
  /* The spellings with a meaning at a place, the innermost first in force and the longest first in the search. */
  function formsAt(where) {
    if (!known.has(where)) {
      const all = new Map();
      // The abstract uses the notation of the introduction.
      for (const place of where[0] === opening && firstSection ? [firstSection, ...where] : where)
        for (const name of namesOf(place)) for (const [form, k] of places.get(name) ?? []) all.set(form, k);
      known.set(where, new Map([...all].sort((a, b) => b[0].length - a[0].length)));
    }
    return known.get(where);
  }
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
  function typeset(tex, displayMode, where = []) {
    const words = /^\s*\\parbox\s*\{[^}]*\}\s*\{/.exec(tex);
    if (words) {
      chain = where;
      const end = groupEnd(tex, words[0].length - 1), num = /\\tag\{([^}]*)\}/.exec(tex.slice(end));
      return `<p class="words">${settle(inline(tex.slice(words[0].length, end)))}${num ? ` <span class="number">(${num[1]})</span>` : ''}</p>`;
    }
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
    const forms = symbols.length ? formsAt(where) : null, marked = forms?.size ? decorate(ready, forms) : ready;
    const key = (displayMode ? 'D' : 'I') + marked;
    if (cache.has(key)) return cache.get(key);
    const render = source => katex.renderToString(source, {displayMode, macros: {...macros}, strict: false, throwOnError: true,
      trust: context => context.command === '\\href' && context.url.startsWith('#')
        || context.command === '\\htmlData' && Object.keys(context.attributes).length === 1 && /^\d+$/.test(context.attributes['data-symbol'])});
    let html;
    try {
      try { html = render(marked); } catch (error) { if (marked === ready) throw error; html = render(ready); unmarked.push(ready.trim().slice(0, 100)); }
    } catch (error) {
      problem('formula: ' + String(error.message).slice(0, 160) + ' in ' + ready.trim().slice(0, 100));
      html = `<code class="bad">${escapeHtml(tex)}</code>`;
    }
    cache.set(key, html);
    return html;
  }
  const settle = html => html.replace(/\uE000(\d+)\uE001/g, (_, k) => {
    const [kind, value, where] = maths[k];
    if (kind === 'ref') return refHtml(value);
    if (kind === 'cite') return `<span class="cite">[${value.keys.map(key => {
      if (!bib[key]) problem('citation of ' + key);
      return `<a class="ref" href="#bib-${escapeHtml(key)}">${bib[key] ?? '?'}</a>`;
    }).join(', ')}${value.note ? ', ' + settle(value.note) : ''}]</span>`;
    // The page typesets a formula of the text when it comes near the screen. Until then its TeX holds the place.
    if (waits) return `<span class="tex" data-formula="${k}">${escapeHtml(value)}</span>`;
    return typeset(value, kind === 'display', where);
  });
  const formula = k => typeset(maths[k][1], maths[k][0] === 'display', maths[k][2]);

  const body = block(stripComments(source));
  const footnotes = notes.length ? `<section class="notes"><h2>Notes</h2><ul class="list">${notes.map((html, k) =>
    `<li id="note-${k + 1}"><span class="mark"><a href="#noteref-${k + 1}">${k + 1}</a></span><div>${html}</div></li>`).join('')}</ul></section>` : '';
  const words = Object.values(THEOREMS).join('|') + '|Section|Table|Figure|Chapter|Equation';
  waits = lazy;
  const html = settle(body + footnotes)
    .replace(new RegExp(`\\b((?:${words})&nbsp;)(<a (?:class="ref" )?href="[^"]*">)`, 'g'), '$2$1');
  waits = false;
  for (const [, l] of Object.entries(labels)) l.num = settle(String(l.num));
  // The section in which each name of a place stands, for the list of the notation.
  const sectionOf = {};
  for (const [, , where] of maths) for (const place of where) for (const name of namesOf(place)) sectionOf[name] ??= where[0].heading ?? '';
  // Some limits are a formula without dollars, as in 1\le i\le 3.
  const isFormula = s => /\\[a-zA-Z]/.test(s) && !/\$|\\\(/.test(s) && !/[a-zA-Z]{3}/.test(s.replace(/\\[a-zA-Z]+(?:\{[a-zA-Z]*\})?/g, ''));
  const phrase = s => settle(inline(isFormula(s) ? `$${s}$` : s));
  const meaning = (entry, k) => ({title: entry.title, kind: phrase(entry.kind), meaning: phrase(entry.meaning), limits: phrase(entry.limits),
    form: typeset(entry.forms[0], false), source: entry.source, origin: originOf(entry.source), frame: originOf(entry.scope).replace(/^./, c => c.toUpperCase()), section: sectionOf[entry.scope] ?? null, scope: entry.scope, id: k});
  function originOf(label) {
    const l = labels[label.replace(/^proof-/, '')];
    if (!l) return '';
    return (label.startsWith('proof-') ? 'proof of ' : '') + (THEOREMS[l.kind] ?? ({equation: 'Equation', figure: 'Figure', table: 'Table', item: 'item'}[l.kind] ?? 'Section')) + ' ' + l.num;
  }
  const lost = [...places.keys()].filter(name => !(name in sectionOf));
  chain = [];
  for (const id of Object.keys(titles)) titles[id] = settle(titles[id]);
  // Keep the links whose two ends are here.
  for (const [from, node] of Object.entries(links)) {
    if (!labels[from]) { problem('links of ' + from); delete links[from]; continue; }
    for (const key of [...node.uses, ...node.context, node.partOf, node.focus]) if (key && !labels[key]) problem(`link from ${from} to ${key}`);
    // The bibliography holds only the sources that the text cites, so a source named in an annotation can be missing.
    node.uses = node.uses.filter(key => labels[key]); node.context = node.context.filter(key => labels[key]); node.sources = node.sources.filter(key => bib[key]);
  }
  // A title in the contents stands in a link, which cannot hold another link.
  const entries = toc.map(t => ({...t, html: settle(t.html).replace(/<\/?a(?=[\s>])[^>]*>/gi, '')}));
  return {formula, macros, links, titles, title: settle(title), html, toc: entries, labels, bib, errors, formulas: cache.size, drawings, unmarked, lost,
    symbols, define: k => meaning(symbols[k], k), sectionOf, inline: tex => settle(inline(tex))};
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
/* With `lazy`, the formulas of the text wait for result.formula(). */
async function load(part, slug, katex, lazy = false) {
  const [volume, source, symbolSource] = await Promise.all([order(part), text(`assembled/${part}/${slug}.tex`),
    text(`chapters/${part}/${slug}/symbols.tex`).catch(() => '')]);
  const chapter = {part, slug, code: volume.siblings[slug], siblings: volume.siblings};
  if (!chapter.code) throw new Error(`${slug} is not a chapter of ${part}`);
  return {chapter, volume, result: convert(source, chapter, katex, symbolSource, lazy)};
}

window.TexReader = {convert, order, load, text, SYNTHESIS};

/* ---- The page ---- */

const article = document.querySelector('#chapter');
if (!article) return;
const $ = selector => document.querySelector(selector);

async function show() {
  const [, part, slug] = /^([a-z0-9-]+)\/([a-z0-9-]+)$/.exec(new URLSearchParams(location.search).get('c') ?? '') ?? [];
  if (!slug) throw new Error('This address names no chapter.');
  const {chapter, volume, result} = await load(part, slug, window.katex, true);
  const pdf = part === SYNTHESIS ? `preprints/${slug}.pdf` : `${part}.pdf`;
  const dest = name => pdf + (name ? `#nameddest=${name}` : '');
  const plain = document.createElement('div');
  plain.innerHTML = result.title;
  plain.querySelectorAll('.katex-html').forEach(e => e.remove());
  document.title = `${chapter.code} · ${plain.textContent}`;
  $('#part').textContent = `Part ${volume.letter}. ${volume.title} · Chapter ${chapter.code}`;
  $('#title').innerHTML = $('#running-title').innerHTML = result.title;
  // As in the main Reader, the title in the head leads to the entry page.
  Object.assign($('.overview'), {href: `chapter/${slug}/`, title: 'The page of this chapter'});
  $('#pdf').href = dest(part === SYNTHESIS ? '' : `part.${chapter.code}`);
  $('#tex').href = `assembled/${part}/${slug}.tex`;
  $('#table').href = `theorems.html#${slug}`;
  $('#actions').hidden = false;
  article.innerHTML = result.html;
  formulas.start(result);
  // An address names a label, which stays when the chapter changes. A heading without one has only its place.
  const labelOf = Object.fromEntries(Object.entries(result.labels).reverse().map(([label, l]) => [l.box, label]));
  for (const heading of article.querySelectorAll('h2[id], h3[id], h4[id]')) {
    const a = document.createElement('a');
    a.className = 'permalink';
    a.href = '#' + (labelOf[heading.id] ?? heading.id);
    a.title = 'Permalink to ' + heading.textContent;
    a.setAttribute('aria-label', a.title);
    a.textContent = '#';
    heading.prepend(a);
  }
  $('#contents-links').innerHTML = `<a class="level-1" href="#title" data-id="title">Title and abstract</a>` + result.toc.map(t =>
    `<a class="level-${t.level}" href="#${escapeHtml(labelOf[t.id] ?? t.id)}" data-id="${t.id}">${t.num ? `<span class="num">${t.num}</span> ` : ''}${t.html}</a>`).join('');
  $('#bar').hidden = false;
  menus();
  panes();
  if (result.errors.length) console.warn('read.js:', result.errors);

  const at = volume.slugs.indexOf(slug), near = [[at - 1, '← '], [at + 1, '']];
  $('#near').innerHTML = near.map(([k, arrow]) => volume.slugs[k]
    ? `<a href="read.html?c=${part}/${volume.slugs[k]}">${arrow}Chapter ${volume.letter}${k + 1}${arrow ? '' : ' →'}</a>` : '<span></span>').join('');
  reading.pane = companion(result);
  previews(result);
  navigation(drawAll(result, dest));
  follow();
  otherChapters();
  disclosure();
}

/* Labels sit inside what they name: go to the whole statement, heading or display. */
function target(hash) {
  const mark = document.getElementById(decodeURIComponent(hash.replace(/^#/, '')).replace(/^proof-/, ''));
  return mark?.classList.contains('anchor') ? mark.closest('.theorem,.display,figure,li') ?? headingOf(mark) : mark;
}
function headingOf(mark) {
  const before = mark.previousElementSibling;
  return before && /^H[2-4]$/.test(before.tagName) ? before : mark.parentElement.tagName === 'P' && mark.parentElement.firstElementChild === mark
    && /^H[2-4]$/.test(mark.parentElement.previousElementSibling?.tagName ?? '') ? mark.parentElement.previousElementSibling : mark;
}

/* ---- The panes: the chapter and its companion, side by side or stacked, with the divider of the main Reader
   (papers/site/readers/desk.js). Each pane scrolls by itself. ---- */

const store = (key, value) => { try { if (value === undefined) return localStorage.getItem('working-notes:' + key); localStorage.setItem('working-notes:' + key, value); } catch {} return null; };
const small = matchMedia('(max-width:720px)');
const view = {layout() {}, hasCompanion: () => $('#desk').dataset.layout !== 'paper'};

function panes() {
  const desk = $('#desk'), paper = $('#paper'), divider = $('#divider'), toggle = $('#toggleStack'), swap = $('#swap');
  const buttons = [...document.querySelectorAll('.layouts [data-layout]')];
  const clamp = n => Math.max(25, Math.min(75, Math.round(n)));
  const saved = key => { const n = parseFloat(store(key)); return Number.isFinite(n) ? clamp(n) : null; };
  // side: the width of the companion in percent. stack: the height of the chapter.
  let side = saved('width'), stack = saved('height'), place = null, drag = null, grip = null;
  const reversed = () => desk.classList.contains('reverse');

  // Keep the paragraph at the top in place when the lines break anew.
  function remember() {
    place = null;
    if (!paper.clientWidth) return;
    const edge = paper.getBoundingClientRect().top;
    const el = [...article.children, ...document.querySelectorAll('#disclosure,#near')].find(e => e.getBoundingClientRect().bottom > edge + 40);
    if (el && paper.scrollTop > 0) place = {el, delta: el.getBoundingClientRect().top - edge};
  }
  function keep() { if (place && paper.clientWidth) paper.scrollTop += place.el.getBoundingClientRect().top - paper.getBoundingClientRect().top - place.delta; }
  function split() {
    const value = desk.dataset.layout === 'stack' ? stack : side === null ? null : reversed() ? side : 100 - side;
    if (value === null) desk.style.removeProperty('--split'); else desk.style.setProperty('--split', value + '%');
    divider.setAttribute('aria-valuenow', value ?? (small.matches ? 50 : 55));
  }
  function layout(which, save = true) {
    remember();
    desk.dataset.layout = small.matches && which === 'side' ? 'stack' : which;
    split();
    const open = desk.dataset.layout !== 'paper', bar = open ? $('#companion .tools') : $('#bar');
    if (toggle.parentNode !== bar) bar.append(toggle);
    toggle.setAttribute('aria-expanded', String(open));
    toggle.title = (open ? 'Hide' : 'Show') + ' companion stack';
    toggle.setAttribute('aria-label', toggle.title);
    divider.setAttribute('aria-orientation', desk.dataset.layout === 'stack' ? 'horizontal' : 'vertical');
    for (const b of buttons) b.setAttribute('aria-pressed', String(b.dataset.layout === desk.dataset.layout));
    swap.hidden = ['paper', 'notes'].includes(desk.dataset.layout);
    grip(!swap.hidden);
    keep();
    if (open) reading.pane?.follow();
    if (save) store('layout', desk.dataset.layout);
  }
  function divide(n) {
    const wraps = desk.dataset.layout === 'side', value = clamp(n);
    if (wraps) remember();
    if (wraps) { side = reversed() ? value : 100 - value; store('width', side); } else { stack = value; store('height', stack); }
    split();
    if (wraps) keep();
  }
  for (const b of buttons) b.onclick = () => layout(b.dataset.layout);
  swap.onclick = () => { desk.classList.toggle('reverse'); split(); store('reverse', reversed() ? 'on' : 'off'); };
  toggle.onclick = () => layout(desk.dataset.layout === 'paper' ? 'stack' : 'paper');
  small.addEventListener('change', () => layout(desk.dataset.layout, false));

  // Measure from the first contact, so that taking hold of the handle never moves it.
  divider.title = 'Drag to resize. Tap for more chapter, more companion, or equal panes.';
  function begin(point, id) {
    const vertical = desk.dataset.layout === 'stack';
    drag = {id, axis: vertical ? 'clientY' : 'clientX', size: vertical ? desk.clientHeight : desk.clientWidth,
      start: vertical ? point.clientY : point.clientX, value: Number(divider.getAttribute('aria-valuenow')), moved: false};
  }
  function move(point, touch) {
    const delta = point[drag.axis] - drag.start;
    if (!drag.moved && touch && Math.abs(delta) < 6) return;
    drag.moved = true;
    divide(drag.value + 100 * delta / drag.size);
  }
  function finish(touch) {
    if (!drag.moved && touch) { const more = reversed() ? 35 : 65; divide(drag.value === 50 ? more : drag.value === more ? 100 - more : 50); }
    drag = null;
  }
  divider.onpointerdown = event => {
    if (!event.isPrimary || event.button !== 0 || drag) return;
    begin(event, event.pointerId);
    if (event.pointerType !== 'touch') { event.preventDefault(); divider.setPointerCapture(event.pointerId); }
  };
  divider.onpointermove = event => { if (drag?.id === event.pointerId) move(event, event.pointerType === 'touch'); };
  divider.onpointerup = event => { if (drag?.id === event.pointerId) finish(event.pointerType === 'touch'); };
  divider.onpointercancel = divider.onlostpointercapture = event => { if (drag?.id === event.pointerId) drag = null; };
  // Touch events stay on the handle when a browser cancels the pointer. Only the handle stops the scrolling, and only while
  // it is on the screen: a browser waits for such a handler before it scrolls.
  const touch = {};
  touch.touchstart = event => {
    if (event.touches.length !== 1) { drag = null; return; }
    event.preventDefault();
    begin(event.touches[0], 'touch');
  };
  touch.touchmove = event => { if (drag?.id === 'touch') { event.preventDefault(); move(event.touches[0], true); } };
  touch.touchend = event => { if (drag?.id === 'touch') { move(event.changedTouches[0], true); finish(true); } };
  touch.touchcancel = () => { drag = null; };
  grip = on => { for (const [type, call] of Object.entries(touch)) if (on) divider.addEventListener(type, call, {passive: false}); else divider.removeEventListener(type, call); };
  divider.ondblclick = event => { if (!event.sourceCapabilities?.firesTouchEvents) divide(50); };
  divider.onkeydown = event => {
    if (!event.key.startsWith('Arrow')) return;
    event.preventDefault();
    divide(Number(divider.getAttribute('aria-valuenow')) + (['ArrowUp', 'ArrowLeft'].includes(event.key) ? -3 : 3));
  };

  desk.classList.toggle('reverse', store('reverse') === 'on');
  const last = store('layout');
  layout(['side', 'stack', 'paper', 'notes'].includes(last) ? last : small.matches ? 'stack' : 'side', false);
  $('.layouts').hidden = false;
  view.layout = layout;
}

/* ---- Formulas. A long chapter has many thousands, so each block is typeset when it comes near the screen, as in the
   main Reader (typeset() in papers/site/readers/desk.js). A block far from the screen gets its TeX back, at the same
   height, so that the page stays small and its end scrolls as fast as its start.
   Each change of the page costs a layout, however small it is. So the page changes seldom and by many blocks at a time,
   if possible while nothing scrolls. KaTeX does not touch the page, and runs ahead in short slices. ---- */
const formulas = {
  units: [], waiting: new Set(), sources: new WeakMap(), observer: null, result: null, printing: false,
  index: new Map(), typeset: new Map(), at: 0, warming: false,
  unitOf: tex => tex.closest('p,.display,tr,figcaption,h2,h3,h4,li') ?? tex.parentElement,
  start(result) {
    this.result = result;
    this.units = [...new Set([...article.querySelectorAll('.tex')].map(this.unitOf))];
    this.waiting = new Set(this.units);
    this.units.forEach((unit, k) => this.index.set(unit, k));
    this.order = this.units.flatMap((unit, at) => [...unit.querySelectorAll('.tex')].map(tex => ({at, k: tex.dataset.formula})));
    const paper = $('#paper');
    this.observer = new IntersectionObserver(entries => this.set(this.reach(entries.filter(e => e.isIntersecting).map(e => e.target), 3200)), {root: paper, rootMargin: '2000px 0px'});
    this.set(this.units.slice(0, 30));
    for (const unit of this.waiting) this.observer.observe(unit);
    addEventListener('beforeprint', () => { this.printing = true; this.set(this.units); });
    addEventListener('afterprint', () => { this.printing = false; this.park(); });
    // The fonts and the width of the pane decide which displays are too wide, and the width decides the heights.
    const all = () => this.fit([...article.querySelectorAll('.display')]);
    let width = paper.clientWidth;
    new ResizeObserver(() => {
      const now = paper.clientWidth;
      if (now && now !== width) { width = now; turning = true; requestAnimationFrame(() => turn()); }
    }).observe(paper);
    // Turning a phone breaks all lines anew. Go back to the block that was at the top when the scrolling last stopped.
    let place = null, timer = 0, turning = false;
    const offset = unit => unit.getBoundingClientRect().top - paper.getBoundingClientRect().top;
    paper.addEventListener('scroll', () => {
      // Between a turn and its correction the text stands elsewhere.
      if (turning || paper.clientWidth !== width) return;
      place = null;
      this.scrolled = performance.now();
      clearTimeout(timer);
      timer = setTimeout(() => {
        if (turning || paper.clientWidth !== width) return;
        const edge = paper.getBoundingClientRect().top, unit = paper.scrollTop ? this.units.find(unit => unit.getBoundingClientRect().bottom > edge) : null;
        place = unit ? {unit, delta: offset(unit)} : null;
        this.rest();
      }, 150);
    }, {passive: true});
    const turn = () => {
      turning = false;
      clearTimeout(timer);
      for (const unit of article.querySelectorAll('.parked')) unit.style.height = '';
      all();
      if (!place || !paper.clientHeight) return;
      const {unit, delta} = place, hold = () => { paper.scrollTop += offset(unit) - Math.max(delta, 40 - unit.getBoundingClientRect().height); };
      hold();
      this.around(unit);
      hold();
    };
    // A font that comes with its first formula moves the text around it. So every font of the chapter comes now. WebKit
    // does not say when a font has arrived, either.
    const used = [...article.querySelectorAll('.tex')].map(tex => tex.textContent).join(' ') + Object.values(result.macros).join(' ');
    const fonts = ['16px KaTeX_Main', 'bold 16px KaTeX_Main', 'italic 16px KaTeX_Math', '16px KaTeX_AMS', ...[1, 2, 3, 4].map(n => `16px KaTeX_Size${n}`)];
    for (const [command, ...names] of [[/\\(mathcal|cal)\b/, '16px KaTeX_Caligraphic', 'bold 16px KaTeX_Caligraphic'], [/\\(mathfrak|frak)\b/, '16px KaTeX_Fraktur', 'bold 16px KaTeX_Fraktur'],
      [/\\mathscr\b/, '16px KaTeX_Script'], [/\\(mathsf|textsf|sf)\b/, '16px KaTeX_SansSerif', 'bold 16px KaTeX_SansSerif', 'italic 16px KaTeX_SansSerif'],
      [/\\(mathtt|texttt|tt)\b/, '16px KaTeX_Typewriter'], [/\\(boldsymbol|bm|pmb)\b/, 'italic bold 16px KaTeX_Math'], [/\\(mathit|textit|it|emph)\b/, 'italic 16px KaTeX_Main']]) if (command.test(used)) fonts.push(...names);
    Promise.all(fonts.map(font => document.fonts.load(font).catch(() => {}))).then(() => requestAnimationFrame(all));
    document.fonts.ready.then(all);
    // The first screens below are ready before the reader starts to scroll.
    setTimeout(() => this.rest(), 500);
  },
  /* These blocks, and the waiting ones before and after them that are less than so many pixels from the screen. */
  reach(units, pixels) {
    if (!units.length) return units;
    const box = $('#paper').getBoundingClientRect(), numbers = units.map(unit => this.index.get(unit)), found = new Set(units);
    for (const [from, step] of [[Math.max(...numbers), 1], [Math.min(...numbers), -1]]) {
      for (let k = from + step; this.units[k]; k += step) {
        const r = this.units[k].getBoundingClientRect();
        if (r.top > box.bottom + pixels || r.bottom < box.top - pixels) break;
        found.add(this.units[k]);
      }
    }
    return [...found];
  },
  /* Nothing scrolls: typeset the next screens, give the TeX back far away, and add the MathML. The steps are short, and stop
     when the scrolling goes on, so that no flick waits for them. */
  rest() {
    const paper = $('#paper'), ticket = this.ticket = {};
    const near = pixels => {
      const edge = paper.getBoundingClientRect().top, first = this.units.find(unit => unit.getBoundingClientRect().bottom > edge);
      if (first) { this.at = this.index.get(first); this.set(this.reach([first], pixels)); }
    };
    const whole = () => {
      const box = paper.getBoundingClientRect();
      for (const unit of this.units.filter(unit => { const r = unit.getBoundingClientRect(); return !this.waiting.has(unit) && r.bottom > box.top - 800 && r.top < box.bottom + 800; })) this.complete(unit);
    };
    const steps = [() => near(1500), whole, () => near(2500), () => near(3500), () => near(5000), () => this.park(), () => this.warm()];
    const next = () => {
      if (ticket !== this.ticket || !steps.length || !paper.clientHeight) return;
      const wait = this.scrolled + 400 - performance.now();
      if (this.scrolled && wait > 0) { setTimeout(next, wait); return; }
      steps.shift()();
      setTimeout(next, 40);
    };
    next();
  },
  /* Let KaTeX make the formulas of the chapter, the next ones first, a few milliseconds at a time. formula() keeps them, so
     that setting a block is only a change of the page. */
  warm() {
    if (this.warming) return;
    this.warming = true;
    const slice = () => {
      const start = performance.now(), calm = start - this.scrolled > 200;
      while (performance.now() - start < (calm ? 8 : 4)) {
        const k = this.unmade();
        if (k === undefined) { this.warming = false; return; }
        this.make(k);
      }
      setTimeout(slice, calm ? 8 : 24);
    };
    setTimeout(slice);
  },
  /* The next formula after the place of the reader, then the ones before it. */
  unmade() {
    const n = this.order.length;
    if (this.cursorAt !== this.at) { this.cursorAt = this.at; this.cursor = 0; this.from = Math.max(0, this.order.findIndex(x => x.at >= this.at)); }
    for (; this.cursor < n; this.cursor++) { const {k} = this.order[(this.from + this.cursor) % n]; if (!this.made.has(k)) return k; }
  },
  order: [], cursor: 0, cursorAt: -1, from: 0, scrolled: 0,
  /* A formula in two halves: what one sees, and the MathML that screen readers read. */
  make(k) {
    if (!this.made.has(k)) {
      const html = this.result.formula(k), read = /<span class="katex-mathml">[\s\S]*?<\/math><\/span>/g;
      this.made.set(k, {seen: html.replace(read, ''), read: html.match(read) ?? []});
    }
    return this.made.get(k);
  },
  made: new Map(),
  /* Add the MathML, which takes no room. It doubles the work of a layout, so it waits until nothing scrolls. */
  complete(element) {
    for (const set of element.matches('.set') ? [element] : element.querySelectorAll('.set:not(.whole)')) {
      const {read} = this.make(set.dataset.formula);
      set.querySelectorAll('.katex').forEach((katex, n) => { if (read[n]) katex.insertAdjacentHTML('afterbegin', read[n]); });
      set.classList.add('whole');
    }
  },
  /* Let a display scroll sideways only if it is wider than the text. Read all widths before the first change. */
  fit(displays) {
    const set = displays.filter(display => !display.closest('.parked')), wide = set.map(display => display.scrollWidth > display.clientWidth + 1);
    set.forEach((display, k) => { if (display.classList.contains('wide') !== wide[k]) display.classList.toggle('wide', wide[k]); });
  },
  /* When blocks above the screen change height, keep the first visible block where it is. */
  steady(change, above = true) {
    const paper = $('#paper'), edge = paper.getBoundingClientRect().top;
    const anchor = paper.scrollTop && above ? this.units.find(unit => unit.getBoundingClientRect().bottom > edge) : null, offset = anchor?.getBoundingClientRect().top;
    change();
    // On iOS even the same value would stop a scroll that runs on by itself.
    const moved = anchor ? anchor.getBoundingClientRect().top - offset : 0;
    if (Math.abs(moved) >= 1) paper.scrollTop += moved;
  },
  set(units) {
    const batch = units.filter(unit => this.waiting.has(unit));
    if (!batch.length) return;
    // Someone who never stops scrolling must not fill the page either. Both changes share one layout.
    let size = 0;
    for (const n of this.typeset.values()) size += n;
    if (size > 800) this.park(5000);
    const edge = $('#paper').getBoundingClientRect().top;
    this.steady(() => {
      for (const unit of batch) {
        this.observer.unobserve(unit);
        this.waiting.delete(unit);
        for (const tex of unit.querySelectorAll('.tex')) {
          this.sources.set(tex, tex.textContent);
          tex.innerHTML = this.make(tex.dataset.formula).seen;
          tex.className = 'set';
        }
        if (unit.classList.contains('parked')) { unit.classList.remove('parked'); unit.style.height = ''; }
      }
      this.fit(batch.flatMap(unit => unit.matches('.display') ? [unit] : [...unit.querySelectorAll('.display')]));
    }, batch.some(unit => unit.getBoundingClientRect().top < edge));
    for (const unit of batch) if (this.parks(unit)) this.typeset.set(unit, unit.querySelectorAll('.set').length);
    this.at = Math.max(...batch.map(unit => this.index.get(unit)));
    this.warm();
  },
  /* A cell shares its height and width with others, and a block around others changes with them. These stay typeset. */
  parks: unit => unit.matches('p,.display,li') && !unit.closest('table') && !unit.querySelector('p,.display,li,table,figure,.tikz'),
  park(pixels = 8000) {
    const paper = $('#paper'), box = paper.getBoundingClientRect(), selection = getSelection();
    if (this.printing || !paper.clientHeight) return;
    const batch = [...this.typeset.keys()].filter(unit => {
      const r = unit.getBoundingClientRect();
      return (r.top > box.bottom + pixels || r.bottom < box.top - pixels) && !unit.contains(document.activeElement) && (selection.isCollapsed || !selection.containsNode(unit, true));
    });
    // Read all heights before the first change.
    const heights = batch.map(unit => unit.getBoundingClientRect().height);
    batch.forEach((unit, k) => {
      this.typeset.delete(unit);
      unit.style.height = heights[k] + 'px';
      unit.classList.add('parked');
      for (const set of unit.querySelectorAll('.set')) { set.textContent = this.sources.get(set); set.className = 'tex'; }
      this.waiting.add(unit);
      this.observer.observe(unit);

    });
  },
  /* Everything in an element, before it is copied. */
  inside(element) { this.set([...new Set([...element.querySelectorAll('.tex')].map(this.unitOf))]); this.complete(element); },
  /* What will be on the screen when an element stands at the top. */
  around(element) {
    const at = this.units.findIndex(unit => unit === element || element.contains(unit) || element.compareDocumentPosition(unit) & Node.DOCUMENT_POSITION_FOLLOWING);
    if (at >= 0) this.set(this.units.slice(Math.max(0, at - 6), at + 40));
  },
};

/* ---- Navigation. Links do here what they do in the main Reader (papers/site/readers/desk.js). ---- */

const beside = () => view.layout(small.matches ? 'stack' : 'side', false);
// The line that a heading crosses when its section becomes the current one.
const readingLine = () => { const paper = $('#paper'); return paper.getBoundingClientRect().top + Math.min(125, paper.clientHeight * .29); };

// held: the place that was opened. The pane stays on it until the reader moves the text.
const reading = {pane: null, held: null, destination: null, hidePreview() {}};

function jumpTo(id) {
  const found = target('#' + id);
  if (!found) return;
  if ($('#desk').dataset.layout === 'notes') beside();
  const paper = $('#paper');
  formulas.around(found);
  paper.scrollTop = found.id === 'title' ? 0 : paper.scrollTop + found.getBoundingClientRect().top - paper.getBoundingClientRect().top - 20;
  reading.destination = id;
  hold(id);
}
function hold(id) {
  const el = id && target('#' + id), label = el && reading.pane.labelAt(el);
  reading.held = label ? {id, el, label} : null;
  reading.pane.follow();
}
// A place is a block and its distance from the top. Pixels from the start change as formulas above are typeset.
const blocksOf = () => [...document.querySelectorAll('#paper main > :not(#chapter,#disclosure), #chapter > *, #chapter .proof > *, #chapter .references li, #disclosure > *')];
function placeNow() {
  const paper = $('#paper'), edge = paper.getBoundingClientRect().top;
  if (!paper.clientHeight || !paper.scrollTop) return {block: -1, delta: 0};
  const blocks = blocksOf(), block = blocks.findIndex(e => e.getBoundingClientRect().bottom > edge && e.getBoundingClientRect().height);
  return {block, delta: block < 0 ? 0 : Math.round(blocks[block].getBoundingClientRect().top - edge)};
}
function takePlace({block, delta}) {
  const paper = $('#paper'), element = blocksOf()[block];
  if (!element) { paper.scrollTop = 0; return; }
  formulas.around(element);
  paper.scrollTop += element.getBoundingClientRect().top - paper.getBoundingClientRect().top - delta;
}
const snapshot = () => ({reader: true, place: placeNow(), held: reading.held?.id ?? '', pane: reading.pane.save()});
/* Each step can be undone with the Back button: the place in the text and what the pane shows. */
function visit(action) {
  const before = snapshot();
  reading.destination = null;
  action();
  const address = new URL(location.href);
  if (reading.destination !== null) address.hash = reading.destination === 'title' ? '' : reading.destination;
  const after = snapshot();
  if (address.href === location.href && JSON.stringify(before) === JSON.stringify(after)) return;
  history.replaceState(before, '', location.href);
  history.pushState(after, '', address);
}
function restore(state) {
  reading.hidePreview();
  takePlace(state.place ?? {block: -1});
  reading.pane.restore(state.pane);
  hold(state.held);
}
function navigation(drawn) {
  history.scrollRestoration = 'manual';
  const first = history.state;
  const start = () => { if (first?.reader) restore(first); else if (location.hash.length > 1) jumpTo(decodeURIComponent(location.hash.slice(1))); };
  start();
  // Fonts and drawings move the text when they arrive. Take the place again, unless the reader has moved on.
  let moved = false;
  for (const type of ['wheel', 'touchstart', 'keydown', 'pointerdown', 'popstate']) addEventListener(type, () => { moved = true; }, {capture: true, once: true, passive: true});
  Promise.all([drawn, document.fonts.ready]).then(() => { if (!moved) start(); });
  addEventListener('popstate', event => { if (event.state?.reader) restore(event.state); });
  addEventListener('hashchange', () => { if (!history.state?.reader && location.hash.length > 1) jumpTo(decodeURIComponent(location.hash.slice(1))); });
  addEventListener('pagehide', () => history.replaceState(snapshot(), '', location.href));

  const release = () => { reading.held = null; };
  const paper = $('#paper');
  paper.addEventListener('wheel', event => { if (event.deltaY && !event.ctrlKey) release(); }, {passive: true});
  paper.addEventListener('touchmove', release, {passive: true});
  // The scroll bar belongs to the pane itself. A click in the text scrolls nothing.
  paper.addEventListener('pointerdown', event => { if (event.target === paper) release(); });
  addEventListener('keydown', event => {
    if (['ArrowUp', 'ArrowDown', 'PageUp', 'PageDown', 'Home', 'End', ' '].includes(event.key) && !event.target.closest?.('#companion,.contents-menu,input,select,button')) release();
  });

  document.addEventListener('click', event => {
    if (event.defaultPrevented || event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
    const a = event.target.closest('a'), symbol = !a && event.target.closest('#chapter [data-symbol]');
    if (symbol && !getSelection().toString()) { reading.hidePreview(); visit(() => reading.pane.symbol(Number(symbol.dataset.symbol))); return; }
    if (!a) return;
    reading.hidePreview();
    const href = a.getAttribute('href') ?? '';
    if (href[0] !== '#' || href.length < 2) return;
    const id = decodeURIComponent(href.slice(1));
    if (!target('#' + id)) return;
    event.preventDefault();
    if (a.closest('#contents-links')) $('#contents').focus({preventScroll: true});
    // The number of a statement opens its connections. Other references in the text open beside it, and the text stays.
    // Links in a display, in the pane and in the menus go to the place itself.
    const inText = a.closest('#chapter') && !a.closest('.display') && !a.matches('.permalink,.note,[href^="#noteref-"]');
    if (!inText) visit(() => jumpTo(id));
    else if (a.matches('.self')) visit(() => { jumpTo(id); reading.pane.tab('links'); });
    else visit(() => reading.pane.reference(id));
  });
}

/* The section that is on the screen, for the bar and the list of the notation. */
const follower = {id: '', call: []};
function follow() {
  const links = new Map([...document.querySelectorAll('#contents-list a')].map(a => [a.dataset.id, a]));
  const places = [...links.keys()].map(id => document.getElementById(id)).filter(e => e && /^H[1-3]$/.test(e.tagName));
  let waiting = false;
  const update = () => {
    waiting = false;
    let now = places[0], section = '';
    if (!$('#paper').clientHeight) return;
    const line = readingLine();
    for (const e of places) { if (e.getBoundingClientRect().top > line) break; now = e; if (e.tagName === 'H2') section = e.id; }
    if (now.id !== follower.at) {
      follower.at = now.id;
      document.querySelector('#contents-list [aria-current]')?.removeAttribute('aria-current');
      const link = links.get(now.id);
      link.setAttribute('aria-current', 'true');
      $('#here').innerHTML = link.innerHTML;
    }
    if (section !== follower.id) { follower.id = section; follower.call.forEach(f => f(section)); }
  };
  $('#paper').addEventListener('scroll', () => { if (!waiting) { waiting = true; requestAnimationFrame(update); } }, {passive: true});
  update();
}

/* The contents drop down from the bar. */
function menus() {
  // The timings and the keys are those of the main Reader (papers/site/readers/search_menu.js).
  const area = $('.contents-menu'), button = $('#contents'), menu = $('#contents-list'), links = $('#contents-links'), filter = $('#contents-filter');
  const mouse = matchMedia('(hover: hover) and (pointer: fine)');
  const rows = [...links.children].map(el => ({el, words: el.textContent.toLowerCase(), level: Number(/level-(\d)/.exec(el.className)[1])}));
  const visible = () => rows.map(row => row.el).filter(el => !el.hidden);
  let matches = [], openTimer, closeTimer, hovered = false;
  function search() {
    const query = filter.value.trim().toLowerCase(), parents = [];
    matches = [];
    for (const {el, words, level} of rows) {
      parents.length = level;
      el.hidden = !!query && !words.includes(query);
      // A match keeps the headings above it in view.
      if (!el.hidden) { parents.forEach(parent => { parent.hidden = false; }); matches.push(el); }
      parents[level] = el;
    }
    $('#contents-empty').hidden = visible().length > 0;
    links.scrollTop = 0;
  }
  function open(typing = false) {
    clearTimeout(openTimer); clearTimeout(closeTimer);
    hovered = false;
    menu.hidden = false;
    button.setAttribute('aria-expanded', 'true');
    links.style.maxHeight = Math.max(160, innerHeight - links.getBoundingClientRect().top - 26) + 'px';
    const current = links.querySelector('[aria-current]:not([hidden])');
    links.scrollTop = current ? current.offsetTop - links.clientHeight / 3 : 0;
    if (typing) filter.focus({preventScroll: true});
  }
  function close() {
    clearTimeout(openTimer); clearTimeout(closeTimer);
    menu.hidden = true;
    button.setAttribute('aria-expanded', 'false');
    if (filter.value) { filter.value = ''; search(); }
  }
  filter.oninput = search;
  // A click on a menu that hovering opened keeps it open and starts the search.
  button.onclick = event => { if (menu.hidden || hovered) open(event.pointerType !== 'touch' && mouse.matches); else close(); };
  area.onpointerenter = event => {
    clearTimeout(closeTimer);
    if (mouse.matches && event.pointerType === 'mouse' && menu.hidden) openTimer = setTimeout(() => { open(); hovered = true; }, 120);
  };
  area.onpointerleave = event => {
    clearTimeout(openTimer);
    if (event.pointerType === 'mouse' && !menu.contains(document.activeElement)) closeTimer = setTimeout(close, 550);
  };
  links.addEventListener('click', event => { if (event.target.closest('a') && !event.ctrlKey && !event.metaKey && !event.shiftKey) close(); });
  area.addEventListener('focusout', event => { if (event.relatedTarget && !area.contains(event.relatedTarget)) close(); });
  document.addEventListener('pointerdown', event => { if (!area.contains(event.target)) close(); });
  document.addEventListener('keydown', event => {
    if (event.defaultPrevented || event.isComposing || event.ctrlKey || event.metaKey || event.altKey) return;
    if (event.key === 'Escape') {
      if (!menu.hidden) { event.preventDefault(); close(); button.focus({preventScroll: true}); }
      return;
    }
    if (!event.shiftKey && (event.key === '/' || event.key === 't') && !event.target.closest?.('input,textarea,select')) { event.preventDefault(); open(true); return; }
    if (!area.contains(event.target)) return;
    const selected = links.querySelector('[aria-current]:not([hidden])'), first = filter.value.trim() ? matches[0] : selected;
    if (event.target === filter && event.key === 'Enter') { event.preventDefault(); (first ?? visible()[0])?.click(); return; }
    if (!['ArrowDown', 'ArrowUp', 'Home', 'End'].includes(event.key) || event.target === filter && ['Home', 'End'].includes(event.key)) return;
    event.preventDefault();
    if (menu.hidden) open();
    const all = visible(), at = all.indexOf(document.activeElement), step = event.key === 'ArrowDown' ? 1 : -1;
    const next = event.key === 'Home' ? all[0] : event.key === 'End' ? all.at(-1) : at < 0 ? first ?? all[0] : all[(at + step + all.length) % all.length];
    next?.focus();
  });
}

/* The meaning of a symbol. Every part of it is HTML that convert() made, except the title. */
function card(entry, full = true) {
  const box = document.createElement('div');
  box.className = 'definition';
  box.innerHTML = (full ? `<h3>${entry.form} <span></span></h3>` : '') + `<p class="kind">${entry.kind}</p><p>${entry.meaning}</p>`
    + (entry.limits ? `<p class="limits">${entry.limits}</p>` : '') + (entry.origin ? `<p class="origin"><a href="#${escapeHtml(entry.source.replace(/^proof-/, ''))}">See ${escapeHtml(entry.origin)}</a></p>` : '');
  if (full) box.querySelector('h3 > span:last-child').textContent = entry.title;
  return box;
}

/* The pane beside the text, or over it on a small screen, with the tabs of the main Reader. */
function companion(result) {
  const pane = $('#companion'), scroller = $('#companion-scroll'), tabs = [...pane.querySelectorAll('[data-tab]')];
  // mode: the open tab. back: the tab to which a reference returns.
  let mode = 'links', back = 'links';
  const tab = name => {
    mode = name;
    if (name !== 'reference') back = name;
    for (const b of tabs) { b.setAttribute('aria-pressed', String(b.dataset.tab === name)); $('#' + b.dataset.tab).hidden = b.dataset.tab !== name; }
    scroller.scrollTop = 0;
  };
  let quiet = false;
  const reveal = name => { if (!quiet && !view.hasCompanion()) beside(); tab(name); };
  const list = notation(result), web = connections(result, {
    reveal, back: () => ({words: `← Back to ${back === 'links' ? 'Connections' : 'Notation'}`, tab: () => tab(back), run: () => visit(() => { tab(back); web.follow(); })}),
  });
  for (const b of tabs) b.onclick = () => visit(() => {
    if (b.dataset.tab === 'reference') web.again(); else { tab(b.dataset.tab); store('tab', b.dataset.tab); web.follow(); }
  });
  tab(store('tab') === 'notation' ? 'notation' : 'links');
  return {
    ...web, tab: reveal,
    // A symbol opens in the list of the notation if that is on the screen, and by itself otherwise.
    symbol(k) { if (!view.hasCompanion() || mode !== 'notation' || !list.reveal(k, scroller)) web.symbol(k); },
    save: () => ({mode, back, top: scroller.scrollTop, ...web.save()}),
    // Going back changes what the pane shows and leaves the layout alone.
    restore(state) { quiet = true; web.restore(state); quiet = false; tab(state.back); tab(state.mode); scroller.scrollTop = state.top; },
  };
}

const KINDS = {equation: 'Equation', figure: 'Figure', table: 'Table', item: 'Item', part: 'Chapter'};
/* What a link names: its number, its title and a copy of what stands there. */
function describe(id, result) {
  const found = target('#' + id);
  if (!found) return null;
  const clone = e => {
    formulas.inside(e);
    const copy = e.cloneNode(true);
    for (const x of copy.querySelectorAll('.permalink')) x.remove();
    for (const x of [copy, ...copy.querySelectorAll('[id]')]) x.removeAttribute('id');
    return copy;
  };
  const own = Object.values(result.labels).find(l => l.box === (found.closest('.theorem,.display,figure') ?? found).id) ?? result.labels[id];
  let label = '', title = result.titles[found.id] ?? '', copy = [clone(found)];
  if (/^H[2-4]$/.test(found.tagName)) {
    const num = found.querySelector(':scope > .num')?.textContent;
    label = num ? 'Section ' + num : '';
    // A section opens with its first paragraph.
    let next = found.nextElementSibling;
    while (next?.matches('h2,h3,h4,.anchor')) next = next.nextElementSibling;
    copy = next ? [clone(next)] : [];
  } else if (found.matches('.theorem')) {
    label = found.querySelector('.head b').textContent;
    copy[0].querySelector('.head').remove();
  } else if (id.startsWith('bib-')) {
    label = `[${result.bib[id.slice(4)]}]`;
    copy = [...copy[0].querySelector(':scope > div').childNodes];
  } else if (found.matches('.display')) label = own ? `Equation (${own.num})` : 'From the chapter';
  else if (found.matches('figure')) label = own ? `${KINDS[own.kind]} ${own.num}` : 'From the chapter';
  else if (/^note-/.test(id)) label = 'Note ' + id.slice(5);
  else label = own && own.kind in KINDS ? `${KINDS[own.kind]} ${own.num}` : 'From the chapter';
  const box = document.createElement('div');
  box.className = 'citation-copy';
  box.append(...copy);
  return {found, label, title, copy: box};
}

/* What each result uses and what uses it, and where each place is cited. */
function connections(result, {reveal, back}) {
  const {labels, links, titles} = result;
  const isResult = label => label in labels && labels[label].kind in THEOREMS;
  const wordOf = label => THEOREMS[labels[label].kind] ?? KINDS[labels[label].kind] ?? 'Section';
  // The places of the text in their order: each result or heading, by the first label that names it.
  const places = [], byBox = new Map(), cited = new Map();
  for (const [label, l] of Object.entries(labels)) if (!byBox.has(l.box) && (isResult(label) || /section$/.test(l.kind))) byBox.set(l.box, label);
  let here = null;
  for (const e of article.querySelectorAll('.theorem, h2, h3, h4, a.ref')) {
    if (!e.matches('a.ref')) { here = byBox.get(e.id) ?? null; if (here) places.push({label: here, el: e}); continue; }
    const id = decodeURIComponent(e.getAttribute('href').slice(1));
    if (!cited.has(id)) cited.set(id, []);
    if (here && here !== id && !cited.get(id).includes(here)) cited.get(id).push(here);
  }
  const from = (label, kind) => Object.keys(links).filter(key => links[key][kind].includes(label));

  const element = (tag, className, html = '') => { const e = document.createElement(tag); e.className = className; e.innerHTML = html; return e; };
  const name = label => {
    const l = labels[label], title = titles[l.box] ?? '';
    return isResult(label) || !/section$/.test(l.kind) ? `<b>${wordOf(label)} ${l.num}</b>${title ? ' ' + title : ''}` : `<b>${l.num}</b> ${title}`;
  };
  const place = label => element('a', '', name(label));
  const link = label => { const a = place(label); a.href = '#' + label; return a; };
  // A source by its number and the start of its entry.
  const source = key => {
    formulas.inside(document.getElementById('bib-' + key));
    const entry = document.getElementById('bib-' + key).querySelector('div').cloneNode(true), a = element('a', 'source', `<b>[${result.bib[key]}]</b> `);
    entry.querySelectorAll('.katex-mathml').forEach(e => e.remove());
    const words = entry.textContent.trim().replace(/\s+/g, ' ');
    a.append(words.length > 110 ? words.slice(0, 108).replace(/\s\S*$/, '') + ' …' : words);
    a.href = '#bib-' + key;
    return a;
  };
  const relations = rows => {
    const list = element('dl', 'relations');
    for (const [word, about, items] of rows) {
      if (!items.length) continue;
      const dt = element('dt', ''), dd = element('dd', '');
      dt.textContent = word; dt.title = about;
      dd.append(...items);
      list.append(dt, dd);
    }
    return list;
  };
  const head = (html, ...actions) => {
    const box = element('div', 'pane-head', `<h2>${html}</h2>`);
    if (actions.length) { const row = element('div', 'pane-actions'); row.append(...actions); box.append(row); }
    return box;
  };
  const action = (words, run) => { const b = element('button', ''); b.textContent = words; b.onclick = run; return b; };
  const backAction = () => { const {words, run} = back(); return action(words, run); };
  // The number in a heading of the pane leads to the place in the text.
  const linked = (id, label, title) => `${label ? `<a href="#${escapeHtml(id)}" title="Find this in the chapter">${escapeHtml(label)}</a> ` : ''}${title}`;
  const sectionName = label => isResult(label) ? `${wordOf(label)} ${labels[label].num}` : labels[label].num;
  const resultsIn = label => {
    const at = places.findIndex(p => p.label === label), level = Number(places[at]?.el.tagName[1]), found = [];
    for (const p of places.slice(at + 1)) { if (/^H\d$/.test(p.el.tagName)) { if (Number(p.el.tagName[1]) <= level) break; } else found.push(p.label); }
    return found;
  };

  let shown;
  function show(label) {
    if (label === shown) return;
    shown = label;
    const box = $('#links');
    if (!label) {
      const main = Object.keys(labels).filter(key => labels[key].kind === 'theorem' && byBox.get(labels[key].box) === key);
      box.replaceChildren(head('Overview'), relations([['Main results', 'The theorems of this chapter', main.map(link)],
        ['Sections', 'The sections of this chapter', places.filter(p => p.el.tagName === 'H2').map(p => link(p.label))]]));
      return;
    }
    const node = links[label] ?? {uses: [], context: [], sources: [], partOf: '', focus: ''};
    const passed = action('Where it is cited →', () => visit(() => reference(label)));
    const rows = isResult(label)
      ? [['Uses', 'What the proof uses', node.uses.map(link)], ['Used by', 'What uses this', from(label, 'uses').map(link)],
        ['Context', 'What the statement refers to', node.context.map(link)], ['Context for', 'Results whose statements refer to this', from(label, 'context').map(link)],
        ['Proved in', 'Sections that are part of the proof', Object.keys(links).filter(key => links[key].partOf === label).map(link)],
        ['Sources', 'Works that this relies on', node.sources.map(source)]]
      : [['Main result', 'The result to read beside this section', node.focus in labels ? [link(node.focus)] : []], ['Part of', 'The result that this section helps to prove', node.partOf in labels ? [link(node.partOf)] : []],
        ['Results', 'Results stated there', resultsIn(label).map(link)], ['Uses', 'What this section uses', node.uses.map(link)],
        ['Used by', 'What uses this section', [...new Set([...from(label, 'uses'), ...from(label, 'context')])].map(link)], ['Sources', 'Works that this relies on', node.sources.map(source)]];
    const list = relations(rows);
    box.replaceChildren(head(linked(label, sectionName(label), titles[labels[label].box] ?? ''), ...cited.get(label)?.length ? [passed] : []), list.childElementCount ? list : element('p', 'notation-note', 'No connections are recorded here.'));
  }

  // What the Reference tab shows: the id of a place, or the number of a symbol.
  let current = null;
  function symbol(k) {
    current = k;
    const entry = result.define(k), body = card(entry, false), source = entry.source.replace(/^proof-/, '');
    body.querySelector('.origin')?.remove();
    const origin = entry.origin ? element('a', '', escapeHtml(entry.origin[0].toUpperCase() + entry.origin.slice(1))) : null;
    if (origin) origin.href = '#' + source;
    const heading = head(`${entry.form} <span></span>`, backAction(), ...origin ? [action(`Go to ${entry.origin} →`, () => visit(() => { tabBack(); jumpTo(source); }))] : []);
    heading.querySelector('h2 > span:last-child').textContent = entry.title;
    const frame = element('span', '', escapeHtml(entry.frame));
    $('#reference').replaceChildren(heading, body, relations([['Defined in', 'Where the chapter introduces it', origin ? [origin] : []],
      ['Scope', 'Where it has this meaning', entry.frame ? [frame] : []]]));
    reveal('reference');
  }
  const tabBack = () => back().tab();
  function reference(id) {
    const what = describe(id, result);
    if (!what) return;
    current = id;
    const {found, label, title, copy} = what;
    const isSource = id.startsWith('bib-'), key = id.slice(4), labelled = labelAt(found);
    const actions = [backAction(), action(isSource ? 'Go to bibliography →' : 'Go to passage →', () => visit(() => { tabBack(); jumpTo(id); }))];
    if (labelled) actions.push(action('See connections →', () => visit(() => { reading.held = {id, el: found, label: labelled}; follow(); reveal('links'); })));
    let section = null;
    for (const p of places) { if (!(p.el.compareDocumentPosition(found) & Node.DOCUMENT_POSITION_FOLLOWING)) break; if (p.el.tagName === 'H2') section = p.label; }
    const relying = isSource ? from(key, 'sources') : [], others = (cited.get(id) ?? []).filter(label => !relying.includes(label));
    $('#reference').replaceChildren(head(linked(id, label, title), ...actions), copy,
      relations([['In', 'Where it stands', !isSource && section && section !== id ? [link(section)] : []], ['Cited by', 'What relies on this source', relying.map(link)],
        [relying.length ? 'Also in' : 'Cited in', 'Places that refer to it', others.map(link)]]));
    reveal('reference');
  }
  // The result or the section that a place belongs to.
  function labelAt(el) {
    const box = el.closest('.theorem') ?? (/^H[2-4]$/.test(el.tagName) ? el : null);
    return (box && byBox.get(box.id)) ?? null;
  }

  // The result or section at the top of the text, or the one that was opened while it is in view.
  const follow = () => {
    const box = $('#paper').getBoundingClientRect(), line = readingLine();
    // Nobody sees the connections while the companion is hidden. The layout calls this again when it comes back.
    if (!box.height || !view.hasCompanion()) return;
    if (reading.held) { const r = reading.held.el.getBoundingClientRect(); if (r.bottom < box.top || r.top > box.bottom) reading.held = null; }
    let now = reading.held?.label ?? null;
    if (!now) for (const p of places) { if (p.el.getBoundingClientRect().top > line) break; now = p.label; }
    show(now);
  };
  let waiting = false;
  $('#paper').addEventListener('scroll', () => { if (!waiting) { waiting = true; requestAnimationFrame(() => { waiting = false; follow(); }); } }, {passive: true});
  follow();
  const open = what => { if (typeof what === 'number') symbol(what); else if (what) reference(what); };
  return {
    follow, labelAt, reference, symbol,
    // The Reference tab shows its last subject, or else what the connections are about.
    again() { if (current ?? shown) open(current ?? shown); else reveal('reference'); },
    save: () => ({current}),
    restore(state) { current = null; open(state.current); },
  };
}

/* The notation of the section on the screen. */
function notation(result) {
  const body = $('#notation-list');
  const entries = result.symbols.map((s, k) => ({k, section: result.sectionOf[s.scope] ?? null, title: s.title}));
  const mark = k => { for (const e of article.querySelectorAll('.matching')) e.classList.remove('matching'); if (k !== null) for (const e of article.querySelectorAll(`[data-symbol="${k}"]`)) e.classList.add('matching'); };
  function fill(section) {
    if (section) formulas.inside(document.getElementById(section));
    const heading = section ? document.getElementById(section).cloneNode(true) : null;
    heading?.querySelector('.permalink')?.remove();
    $('#notation-title').innerHTML = heading ? heading.innerHTML : 'Abstract';
    // The abstract uses the notation of the first section.
    const first = section || document.querySelector('#chapter h2')?.id;
    body.replaceChildren(...entries.filter(e => e.section === first).map(e => {
      const row = document.createElement('details'), head = document.createElement('summary'), entry = result.define(e.k);
      head.innerHTML = `<span class="form">${entry.form}</span><span></span>`;
      head.lastChild.textContent = entry.title;
      row.dataset.entry = e.k;
      row.append(head);
      row.ontoggle = () => { if (row.open && row.children.length < 2) row.append(card(entry, false)); };
      row.onpointerenter = () => mark(e.k);
      row.onpointerleave = () => mark(null);
      return row;
    }));
    if (!body.childElementCount) body.textContent = 'No notation is listed for this section.';
  }
  follower.call.push(fill);
  fill('');
  return {
    /* Open the entry of a symbol in the list, if the list of this section has it. */
    reveal(k, scroller) {
      const row = body.querySelector(`[data-entry="${k}"]`);
      if (!row) return false;
      row.open = true;
      scroller.scrollTop += row.getBoundingClientRect().top - scroller.getBoundingClientRect().top - 20;
      return true;
    },
  };
}

/* Draw the figures. One that tikz.js does not know links to the PDF. */
async function drawAll(result, dest) {
  const hosts = [...article.querySelectorAll('.tikz')];
  if (!hosts.length) return;
  // The boxes of the nodes follow the size of their texts, so the fonts come first.
  await Promise.all(['16px "STIX Two Text"', '16px KaTeX_Main', 'italic 16px KaTeX_Math', '16px KaTeX_Size1'].map(f => document.fonts.load(f).catch(() => {})));
  for (const host of hosts) {
    const drawing = result.drawings[host.dataset.drawing];
    try {
      window.TexTikz.draw(host, drawing.source, drawing.label);
      host.setAttribute('role', 'img');
      const words = document.createElement('div');
      words.innerHTML = drawing.text;
      host.setAttribute('aria-label', words.textContent.trim() || 'Drawing');
      window.TexTikz.fit(host);
      // Fitting changes the height of the place, so it waits for the next frame.
      new ResizeObserver(() => requestAnimationFrame(() => window.TexTikz.fit(host))).observe(host.parentElement);
    } catch (error) {
      console.warn('read.js:', error.message);
      host.className = 'drawing';
      host.innerHTML = `<a href="${escapeHtml(dest(drawing.dest))}">Drawing: open this section in the PDF ↗</a>${drawing.text ? `<p>${result.inline(drawing.text)}</p>` : ''}`;
    }
  }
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

/* Rest on a reference or a symbol to see what it names, or reach it with the keyboard. */
function previews(result) {
  const desktop = matchMedia('(hover: hover) and (pointer: fine) and (min-width: 800px)');
  const tip = document.createElement('aside');
  tip.id = 'paper-preview'; tip.className = 'reader-preview'; tip.hidden = true;
  tip.setAttribute('role', 'tooltip');
  document.body.append(tip);
  let timer, current;
  const close = () => { clearTimeout(timer); current = null; tip.hidden = true; };
  reading.hidePreview = close;
  const open = link => {
    if (!$('#contents-list').hidden) return;
    if (link.dataset.symbol) tip.replaceChildren(card(result.define(Number(link.dataset.symbol))));
    else {
      const what = describe(decodeURIComponent(link.getAttribute('href').slice(1)), result);
      // A link to the statement that it stands in shows nothing new.
      if (!what || what.found.contains(link)) return;
      const heading = document.createElement('small');
      heading.innerHTML = [escapeHtml(what.label), what.title].filter(Boolean).join(' · ');
      what.copy.inert = true;
      tip.replaceChildren(heading, what.copy);
    }
    tip.classList.toggle('symbol-card', !!link.dataset.symbol);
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
    const link = event.target.closest?.(':is(#chapter, #companion) :is(a[href^="#"]:not(.permalink, .self), [data-symbol])');
    if (link && link === current) { clearTimeout(timer); return; }
    clearTimeout(timer);
    if (link) timer = setTimeout(() => { current = link; open(link); }, 180);
    else if (!tip.hidden) timer = setTimeout(close, 220);
  });
  // Both panes scroll by themselves, so listen on the way down.
  $('#desk').addEventListener('scroll', event => { if (event.target !== $('#contents-links')) close(); }, {passive: true, capture: true});
  addEventListener('keydown', event => { if (event.key === 'Escape') close(); });
  document.addEventListener('pointerdown', event => { if (!tip.contains(event.target)) close(); });
  article.addEventListener('focusin', event => { if (desktop.matches && event.target.matches('a[href^="#"]:focus-visible')) { current = event.target; open(event.target); } });
  article.addEventListener('focusout', close);
}

addEventListener('DOMContentLoaded', () => show().catch(error => {
  $('#title').textContent = 'This chapter could not be opened';
  article.innerHTML = `<p>${escapeHtml(error.message)}</p><p><a href="./">See all chapters</a>, with a PDF of each part.</p>`;
}));
})();

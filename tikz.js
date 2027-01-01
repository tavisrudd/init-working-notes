/* The drawings of the chapters: TikZ to SVG in the browser, for the part of TikZ that the chapters use.

TexTikz.draw(host, source, label) draws into an element of the page. label(tex) gives the HTML of a text.
The lines are SVG and the texts are HTML above them, both measured in TeX points. It never guesses: a command
or an option that it does not know throws an Error, and the page then links to the PDF. */
window.TexTikz = (() => {
'use strict';

const POINT = 1.55;          // CSS pixels for a TeX point, so that 11pt is the size of the text around a drawing
const UNITS = {pt: 1, cm: 28.45274, mm: 2.845274, in: 72.27, bp: 1.00375, em: 10.95, ex: 4.71, sp: 1 / 65536};
const FONTS = {tiny: 6, scriptsize: 8, footnotesize: 9, small: 10, normalsize: 10.95, large: 12, Large: 14.4};
const WIDTHS = {'ultra thin': .1, 'very thin': .2, thin: .4, semithick: .6, thick: .8, 'very thick': 1.2, 'ultra thick': 1.6};
const DASHES = {solid: null, dashed: [3, 3], 'densely dashed': [3, 2], 'loosely dashed': [3, 6], dotted: ['w', 2],
  'densely dotted': ['w', 1], 'loosely dotted': ['w', 4], 'dash dot': [3, 2, 'w', 2], 'dash pattern': null};
const PLACES = {above: [0, 1, 'south'], below: [0, -1, 'north'], left: [-1, 0, 'east'], right: [1, 0, 'west'],
  'above left': [-1, 1, 'south east'], 'above right': [1, 1, 'south west'], 'below left': [-1, -1, 'north east'],
  'below right': [1, -1, 'north west']};
const ANCHORS = {center: null, north: 90, south: -90, east: 0, west: 180, 'north east': 45, 'north west': 135,
  'south east': -45, 'south west': -135};
const COLORS = {black: 'var(--ink)', white: 'var(--paper)', blue: 'var(--blue)', red: 'var(--rust)', orange: 'var(--ochre)',
  gray: 'color-mix(in srgb,var(--ink) 50%,var(--paper))'};
const rad = Math.PI / 180;
const fail = what => { throw new Error('TikZ: ' + what); };
let serial = 0;

/* ---- Text ---- */

function closing(s, at) {
  const pairs = {'{': '}', '[': ']', '(': ')'}, open = s[at], close = pairs[open];
  let depth = 0;
  for (let i = at; i < s.length; i++) {
    if (s[i] === '\\') i++;
    else if (s[i] === '{' && open !== '{') i = closing(s, i);
    else if (s[i] === open) depth++;
    else if (s[i] === close && --depth === 0) return i;
  }
  return fail('unclosed ' + open);
}
function split(s, mark) {
  const parts = [];
  let start = 0;
  for (let i = 0; i < s.length; i++) {
    if (s[i] === '\\') i++;
    else if ('{[('.includes(s[i])) i = closing(s, i);
    else if (s[i] === mark) { parts.push(s.slice(start, i)); start = i + 1; }
  }
  parts.push(s.slice(start));
  return parts;
}
const bare = s => { s = s.trim(); while (s[0] === '{' && closing(s, 0) === s.length - 1) s = s.slice(1, -1).trim(); return s; };
/* Put a value in for a macro. As in TeX, the macro swallows the spaces after it, and a list keeps its braces. */
const put = (s, name, value) => s.replace(new RegExp('(\\bin\\s*)?\\\\' + name + '(?![a-zA-Z])\\s*', 'g'), (all, list, at) =>
  list ? `${list}{${value}}` : (/\\[a-zA-Z]+$/.test(s.slice(Math.max(0, at - 40), at)) && /^[a-zA-Z]/.test(value) ? ' ' : '') + value);

/* ---- Arithmetic: numbers, and lengths in points marked by `length` ---- */

const FUNCTIONS = {sin: x => Math.sin(x * rad), cos: x => Math.cos(x * rad), tan: x => Math.tan(x * rad), exp: Math.exp, ln: Math.log,
  sqrt: Math.sqrt, abs: Math.abs, min: Math.min, max: Math.max, mod: (a, b) => a % b, int: Math.trunc, round: Math.round,
  floor: Math.floor, ceil: Math.ceil, ifthenelse: (a, b, c) => a ? b : c, pow: Math.pow};
function evaluate(source) {
  const s = source.replace(/[{}\s]/g, '');
  let i = 0, length = false;
  const take = text => s.startsWith(text, i) && (i += text.length, true);
  function atom() {
    if (take('(')) { const v = choice(); if (!take(')')) fail('arithmetic ' + source); return unit(v); }
    if (take('-')) return -power();
    if (take('+')) return power();
    let m = /^(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?/.exec(s.slice(i));
    if (m) { i += m[0].length; return unit(Number(m[0])); }
    m = /^[a-z]+/.exec(s.slice(i));
    if (!m) fail('arithmetic ' + source);
    i += m[0].length;
    if (m[0] === 'pi') return Math.PI;
    if (m[0] === 'e') return Math.E;
    if (!Object.hasOwn(FUNCTIONS, m[0]) || !take('(')) fail('function ' + m[0]);
    const values = [choice()];
    while (take(',')) values.push(choice());
    if (!take(')')) fail('arithmetic ' + source);
    return FUNCTIONS[m[0]](...values);
  }
  function unit(v) {
    const m = /^(?:pt|cm|mm|in|bp|em|ex|sp)(?![a-z(])/.exec(s.slice(i));
    if (!m) return v;
    i += 2; length = true;
    return v * UNITS[m[0]];
  }
  function power() { const v = atom(); return take('^') ? v ** power() : v; }
  function signed() { if (take('-')) return -signed(); if (take('+')) return signed(); return power(); }
  function product() {
    let v = signed();
    for (;;) if (take('*')) v *= signed(); else if (take('/')) v /= signed(); else return v;
  }
  function sum() {
    let v = product();
    for (;;) if (take('+')) v += product(); else if (take('-')) v -= product(); else return v;
  }
  function test() {
    const v = sum();
    for (const [mark, f] of [['==', (a, b) => a === b], ['!=', (a, b) => a !== b], ['<=', (a, b) => a <= b], ['>=', (a, b) => a >= b],
      ['<', (a, b) => a < b], ['>', (a, b) => a > b]]) if (take(mark)) return Number(f(v, sum()));
    return v;
  }
  function choice() {
    const v = test();
    if (!take('?')) return v;
    const a = choice();
    if (!take(':')) fail('arithmetic ' + source);
    const b = choice();
    return v ? a : b;
  }
  const value = choice();
  if (i < s.length || !Number.isFinite(value)) fail('arithmetic ' + source);
  return {value, length};
}
const number = s => evaluate(s).value;
const dimension = s => evaluate(s).value;    // a bare number is in points
const shown = v => String(Number(v.toFixed(5)));

/* The values of a \foreach list, with its dots written out. */
function listed(source) {
  const items = split(source, ',').map(s => s.trim()), out = [];
  items.forEach((item, k) => {
    if (item !== '...') { out.push(item); return; }
    const last = number(items[k + 1]), from = number(out[out.length - 1]);
    const step = k > 1 ? from - number(out[out.length - 2]) : Math.sign(last - from) || 1;
    for (let n = 1; n < 1000; n++) {
      const v = from + n * step;
      if (step > 0 ? v > last - Math.abs(step) * 1e-3 : v < last + Math.abs(step) * 1e-3) break;
      out.push(shown(v));
    }
  });
  return out;
}

function color(spec) {
  const [first, ...rest] = spec.trim().split('!');
  let c = Object.hasOwn(COLORS, first) ? COLORS[first] : fail('colour ' + spec);
  for (let i = 0; i < rest.length; i += 2) {
    const share = Number(rest[i]), other = rest[i + 1] ?? 'white';
    if (!(share >= 0 && share <= 100) || !Object.hasOwn(COLORS, other)) fail('colour ' + spec);
    c = `color-mix(in srgb,${c} ${share}%,${COLORS[other]})`;
  }
  return c;
}
const isColor = s => /^[a-z]+(?:![\d.]+(?:![a-z]+)?)*$/.test(s) && Object.hasOwn(COLORS, s.split('!')[0]);

/* ---- Geometry in points, y upwards ---- */

const times = (m, n) => [m[0] * n[0] + m[2] * n[1], m[1] * n[0] + m[3] * n[1], m[0] * n[2] + m[2] * n[3], m[1] * n[2] + m[3] * n[3],
  m[0] * n[4] + m[2] * n[5] + m[4], m[1] * n[4] + m[3] * n[5] + m[5]];
const apply = (m, [x, y]) => [m[0] * x + m[2] * y + m[4], m[1] * x + m[3] * y + m[5]];
const linear = (m, [x, y]) => [m[0] * x + m[2] * y, m[1] * x + m[3] * y];
const plus = (a, b, k = 1) => [a[0] + k * b[0], a[1] + k * b[1]];
const angle = (a, b) => Math.atan2(b[1] - a[1], b[0] - a[0]) / rad;
const polar = (a, r) => [r * Math.cos(a * rad), r * Math.sin(a * rad)];
const between = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
const onCurve = ([a, b, c, d], t) => {
  const p = between(a, b, t), q = between(b, c, t), r = between(c, d, t), u = between(p, q, t), v = between(q, r, t);
  return {point: between(u, v, t), slope: angle(u, v), left: [a, p, u, between(u, v, t)], right: [between(u, v, t), v, r, d]};
};

/* The point where a ray at an angle leaves a node. */
function border(node, a) {
  if (!node.shape) return node.at;
  const [ux, uy] = polar(a - node.rotate, 1);
  const r = node.shape === 'circle' ? node.w : Math.min(node.w / (Math.abs(ux) || 1e-9), node.h / (Math.abs(uy) || 1e-9));
  return plus(node.at, polar(a, r));
}
function anchorOf(node, name) {
  if (!name || name === 'center') return node.at;
  if (!node.shape) return node.at;
  if (/^-?[\d.]+$/.test(name)) return border(node, Number(name));
  if (['base', 'mid', 'base east', 'base west', 'mid east', 'mid west'].includes(name)) {
    const dy = name.startsWith('base') ? node.base : node.base + .43 * node.size / 2;
    return plus(node.at, [name.endsWith('east') ? node.w : name.endsWith('west') ? -node.w : 0, dy]);
  }
  if (!Object.hasOwn(ANCHORS, name)) fail('anchor ' + name);
  const a = ANCHORS[name];
  if (node.shape === 'circle') return border(node, a + node.rotate);
  const d = [name.includes('east') ? node.w : name.includes('west') ? -node.w : 0, name.includes('north') ? node.h : name.includes('south') ? -node.h : 0];
  return plus(node.at, linear([Math.cos(node.rotate * rad), Math.sin(node.rotate * rad), -Math.sin(node.rotate * rad), Math.cos(node.rotate * rad)], d));
}

/* ---- The interpreter ---- */

function draw(host, source, label) {
  const shapes = [], defs = [], texts = [], names = {}, id = 'tikz-' + (++serial);
  const limits = [Infinity, Infinity, -Infinity, -Infinity];
  const board = document.createElement('div');
  board.className = 'tikz-board';
  host.replaceChildren(board);
  let steps = 0;

  const grow = (p, pad = 0) => {
    limits[0] = Math.min(limits[0], p[0] - pad); limits[1] = Math.min(limits[1], p[1] - pad);
    limits[2] = Math.max(limits[2], p[0] + pad); limits[3] = Math.max(limits[3], p[1] + pad);
  };
  const base = () => ({m: [1, 0, 0, 1, 0, 0], x: [UNITS.cm, 0], y: [0, UNITS.cm], styles: {}, every: [], color: COLORS.black, line: null, area: null,
    width: .4, dash: null, size: FONTS.normalsize, italic: false, bold: false, tip: 'to', arrows: ['', ''], corners: 0, clip: '', cap: 'butt', join: 'miter',
    shorten: [0, 0]});
  const copy = s => ({...s, styles: {...s.styles}, every: [...s.every]});
  // What an option asks for on one path or node, apart from the state that a scope hands on.
  const wishes = () => ({draw: false, fill: false, double: 0, shape: 'rectangle', sep: null, min: [0, 0], place: null, shift: [], pos: null, sloped: false,
    labels: [], align: '', text: null, bend: null, out: null, in: null, loose: 1, domain: [-5, 5], samples: 25, variable: 'x', smooth: false, radius: null,
    step: null, before: [], turn: 0, anchor: null, sepUnit: false});

  function font(s, value) {
    for (const [, name] of value.matchAll(/\\([a-zA-Z]+)/g)) {
      if (Object.hasOwn(FONTS, name)) s.size = FONTS[name];
      else if (name === 'itshape' || name === 'em') s.italic = true;
      else if (name === 'bfseries' || name === 'bf') s.bold = true;
      else if (!['normalfont', 'rmfamily', 'sffamily', 'upshape'].includes(name)) fail('font ' + value);
    }
  }

  /* Options change the state s and the wishes w. */
  function options(text, s, w, isNode = false) {
    for (const raw of split(text, ',')) {
      const item = raw.trim();
      if (!item) continue;
      const at = item.search(/[=]/), key = (at < 0 ? item : item.slice(0, at)).trim().replace(/\s+/g, ' ');
      const value = at < 0 ? null : bare(item.slice(at + 1));
      if (key.endsWith('/.style') || key.endsWith('/.append style')) {
        const name = key.replace(/\/\.(?:append )?style$/, '');
        if (name === 'every node') s.every = key.includes('append') ? [...s.every, value] : [value];
        else s.styles[name] = value;
        continue;
      }
      if (value === null && Object.hasOwn(s.styles, key)) { options(s.styles[key], s, w, isNode); continue; }
      if (Object.hasOwn(WIDTHS, key)) { s.width = WIDTHS[key]; continue; }
      if (Object.hasOwn(DASHES, key) && value === null) { s.dash = DASHES[key]; continue; }
      if (Object.hasOwn(PLACES, key)) { w.place = {way: PLACES[key], by: value === null ? 0 : dimension(value)}; w.anchor = null; continue; }
      const arrows = /^(<|stealth|latex|)-(>|stealth|latex|)$/.exec(key);
      if (arrows && value === null) { s.arrows = [arrows[1], arrows[2]]; continue; }
      if (value === null && isColor(key)) { s.color = color(key); s.line = s.area = null; continue; }
      const move = m => { if (isNode) w.shift.push(m); else s.m = times(s.m, m); };
      switch (key) {
        case 'draw': w.draw = value !== 'none'; if (value && value !== 'none') s.line = color(value); break;
        case 'fill': w.fill = value !== 'none'; if (value && value !== 'none') s.area = color(value); break;
        case 'color': s.color = color(value); s.line = s.area = null; break;
        case 'text': w.text = color(value); break;
        case 'line width': s.width = dimension(value); break;
        case 'line cap': s.cap = value === 'rect' ? 'square' : value; if (!['butt', 'round', 'square'].includes(s.cap)) fail('line cap'); break;
        case 'line join': s.join = value; if (!['miter', 'round', 'bevel'].includes(value)) fail('line join'); break;
        case 'font': font(s, value); break;
        case '>': if (!['stealth', 'latex', 'to'].includes(value)) fail('arrow ' + value); s.tip = value; break;
        case 'double': w.double ||= .6; break;
        case 'double distance': w.double = dimension(value); break;
        case 'rounded corners': s.corners = value === null ? 4 : dimension(value); break;
        case 'sharp corners': s.corners = 0; break;
        case 'shorten <': s.shorten = [dimension(value), s.shorten[1]]; break;
        case 'shorten >': s.shorten = [s.shorten[0], dimension(value)]; break;
        case 'scale': case 'xscale': case 'yscale': {
          const k = number(value);
          move([key === 'yscale' ? 1 : k, 0, 0, key === 'xscale' ? 1 : k, 0, 0]);
          break;
        }
        case 'xshift': move([1, 0, 0, 1, dimension(value), 0]); break;
        case 'yshift': move([1, 0, 0, 1, 0, dimension(value)]); break;
        case 'shift': { const p = coordinate(value.replace(/^\(|\)$/g, ''), {...s, m: [1, 0, 0, 1, 0, 0]}).at; move([1, 0, 0, 1, ...p]); break; }
        case 'rotate': {
          const a = number(value);
          if (isNode) w.turn = a; else move([...polar(a, 1), -Math.sin(a * rad), Math.cos(a * rad), 0, 0]);
          break;
        }
        case 'rotate around': {
          const [a, p] = split(value, ':'), at = coordinate(p.trim().slice(1, -1), {...s, m: [1, 0, 0, 1, 0, 0]}).at, t = number(a);
          move(times(times([1, 0, 0, 1, ...at], [...polar(t, 1), -Math.sin(t * rad), Math.cos(t * rad), 0, 0]), [1, 0, 0, 1, -at[0], -at[1]]));
          break;
        }
        case 'x': case 'y': {
          const v = value[0] === '(' ? coordinate(value.slice(1, -1), {...s, m: [1, 0, 0, 1, 0, 0]}).at : null, d = v ? null : evaluate(value);
          const size = v ?? (key === 'x' ? [d.length ? d.value : d.value * UNITS.cm, 0] : [0, d.length ? d.value : d.value * UNITS.cm]);
          s[key] = size;
          break;
        }
        case 'circle': case 'rectangle': w.shape = key; break;
        case 'radius': w.radius = evaluate(value); break;
        case 'inner sep': w.sep = dimension(value); break;
        case 'outer sep': break;
        case 'minimum size': w.min = [dimension(value), dimension(value)]; break;
        case 'minimum width': w.min = [dimension(value), w.min[1]]; break;
        case 'minimum height': w.min = [w.min[0], dimension(value)]; break;
        case 'anchor': w.anchor = value; w.place = null; break;
        case 'align': w.align = value; if (!['left', 'center', 'right'].includes(value)) fail('align'); break;
        case 'label': w.labels.push(value); break;
        case 'pos': w.pos = number(value); break;
        case 'midway': w.pos = .5; break;
        case 'near start': w.pos = .25; break;
        case 'near end': w.pos = .75; break;
        case 'at start': w.pos = 0; break;
        case 'at end': w.pos = 1; break;
        case 'sloped': w.sloped = true; break;
        case 'bend left': w.bend = value === null ? 30 : number(value); break;
        case 'bend right': w.bend = value === null ? -30 : -number(value); break;
        case 'out': w.out = number(value); break;
        case 'in': w.in = number(value); break;
        case 'looseness': w.loose = number(value); break;
        case 'domain': w.domain = split(value, ':').map(number); break;
        case 'samples': w.samples = number(value); if (!(w.samples > 0 && w.samples <= 1000)) fail('samples'); break;
        case 'variable': w.variable = value.replace('\\', ''); break;
        case 'smooth': w.smooth = true; break;
        case 'step': w.step = evaluate(value); break;
        case 'preaction': w.before.push(value); break;
        case 'baseline': break;
        default: fail('option ' + item.slice(0, 60));
      }
    }
  }

  /* A coordinate without its parentheses, in points on the board. */
  function coordinate(text, s) {
    text = text.trim();
    if (text[0] === '[') {
      const end = closing(text, 0), local = copy(s);
      options(text.slice(1, end), local, wishes());
      return coordinate(text.slice(end + 1), local);
    }
    const pair = split(text, ',');
    if (pair.length === 2) {
      const [a, b] = pair.map(evaluate);
      const p = [a.length ? a.value : a.value * s.x[0], a.length ? 0 : a.value * s.x[1]], q = [b.length ? 0 : b.value * s.y[0], b.length ? b.value : b.value * s.y[1]];
      return {at: apply(s.m, plus(p, q)), local: plus(p, q)};
    }
    const round = split(text, ':');
    if (round.length === 2) {
      const a = number(round[0]), r = evaluate(round[1]), [c, d] = polar(a, r.value);
      const local = r.length ? [c, d] : [c * s.x[0] + d * s.y[0], c * s.x[1] + d * s.y[1]];
      return {at: apply(s.m, local), local};
    }
    if (Object.hasOwn(names, text)) return {at: names[text].at, node: names[text]};
    const dot = text.lastIndexOf('.'), name = text.slice(0, dot);
    if (dot > 0 && Object.hasOwn(names, name)) return {at: anchorOf(names[name], text.slice(dot + 1).trim())};
    return fail('coordinate ' + text);
  }

  /* ---- Drawing ---- */

  const xy = p => `${(p[0] * POINT).toFixed(2)} ${(-p[1] * POINT).toFixed(2)}`;
  const wide = w => (w * POINT).toFixed(2);
  const push = (s, markup) => shapes.push(s.clip ? `<g clip-path="url(#${s.clip})">${markup}</g>` : markup);

  /* Segments: {move: p}, {line: p}, {curve: [a, b, p]}, {close: true} */
  function pathData(segments, corners) {
    let d = '', start = null, now = null;
    segments.forEach((seg, k) => {
      if (seg.move) { d += `M${xy(seg.move)}`; start = now = seg.move; return; }
      if (seg.curve) { d += `C${seg.curve.map(xy).join(' ')}`; now = seg.curve[2]; return; }
      const to = seg.close ? start : seg.line, next = segments[k + 1];
      const after = next?.line ?? (next?.close ? start : null);
      const follow = seg.close ? segments.slice(0, k).findLast(x => x.move)?.after : after;
      if (corners && follow && to) {
        const a = Math.hypot(to[0] - now[0], to[1] - now[1]), b = Math.hypot(follow[0] - to[0], follow[1] - to[1]), r = Math.min(corners, a / 2, b / 2);
        if (r > 0.01) {
          const p = between(to, now, r / a), q = between(to, follow, r / b);
          d += `L${xy(p)}Q${xy(to)} ${xy(q)}`;
          now = to;
          if (seg.close) d += 'Z';
          return;
        }
      }
      d += seg.close ? 'Z' : `L${xy(to)}`;
      now = to;
    });
    return d;
  }
  /* A closed path with round corners starts after its first corner. */
  function rounded(segments, corners) {
    if (!corners) return segments;
    const out = segments.map(s => ({...s}));
    let first = -1;
    out.forEach((s, k) => {
      if (s.move) first = k;
      if (s.close && first >= 0 && out[first + 1]?.line) {
        const a = out[first].move, b = out[first + 1].line, r = Math.min(corners, Math.hypot(b[0] - a[0], b[1] - a[1]) / 2);
        out[first].after = b;
        out[first].corner = a;
        out[first].shifted = between(a, b, r / (Math.hypot(b[0] - a[0], b[1] - a[1]) || 1));
      }
    });
    return out;
  }
  function data(segments, corners) {
    const list = rounded(segments, corners);
    if (!corners) return pathData(list, 0);
    // Draw each closed subpath through its first corner.
    return pathData(list, corners).replace(/M([-\d.]+ [-\d.]+)/g, (all, at) => {
      const hit = list.find(s => s.shifted && xy(s.corner) === at);
      return hit ? `M${xy(hit.shifted)}` : all;
    });
  }

  function strokeOf(s, width = s.width, ink = s.line ?? s.color) {
    const dash = s.dash ? ` stroke-dasharray="${s.dash.map(v => wide(v === 'w' ? s.width : v)).join(' ')}"` : '';
    return `fill="none" style="stroke:${ink}" stroke-width="${wide(width)}" stroke-linecap="${s.cap}" stroke-linejoin="${s.join}"${dash}`;
  }

  /* An arrow tip at p that points in direction a. The length by which the line stops short of p comes back. */
  function tip(kind, s, p, a) {
    const d = .28 + .3 * s.width, ink = s.line ?? s.color, at = ([x, y]) => plus(p, linear([...polar(a, 1), -Math.sin(a * rad), Math.cos(a * rad)], [x, y]));
    const solid = path => push(s, `<path d="${path}Z" style="fill:${ink}"/>`);
    if (kind === 'stealth') { solid(`M${xy(at([0, 0]))}L${xy(at([-8 * d, 4 * d]))}L${xy(at([-5 * d, 0]))}L${xy(at([-8 * d, -4 * d]))}`); return 5 * d; }
    if (kind === 'latex') {
      solid(`M${xy(at([0, 0]))}C${xy(at([-2.67 * d, .5 * d]))} ${xy(at([-7 * d, 2 * d]))} ${xy(at([-10 * d, 3.75 * d]))}L${xy(at([-10 * d, -3.75 * d]))}C${xy(at([-7 * d, -2 * d]))} ${xy(at([-2.67 * d, -.5 * d]))} ${xy(at([0, 0]))}`);
      return 9 * d;
    }
    const e = s.width / 2;
    push(s, `<path d="M${xy(at([-3 * d - e, 4 * d]))}C${xy(at([-2.4 * d - e, 1.6 * d]))} ${xy(at([-1.1 * d - e, .5 * d]))} ${xy(at([-e, 0]))}C${xy(at([-1.1 * d - e, -.5 * d]))} ${xy(at([-2.4 * d - e, -1.6 * d]))} ${xy(at([-3 * d - e, -4 * d]))}" ${strokeOf({...s, dash: null, cap: 'round', join: 'round'})}/>`);
    return e;
  }
  /* Cut a length from one end of a path, for an arrow tip or `shorten`. */
  function trim(segments, length, atEnd) {
    if (!length) return segments;
    const out = segments.map(s => ({...s}));
    const k = atEnd ? out.length - 1 : 1, seg = out[k], from = pointBefore(out, k);
    if (!seg || seg.close || !from) return out;
    if (seg.line) {
      const l = Math.hypot(seg.line[0] - from[0], seg.line[1] - from[1]) || 1, t = Math.min(1, length / l);
      if (atEnd) seg.line = between(seg.line, from, t); else out[0].move = between(from, seg.line, t);
    } else {
      const c = [from, ...seg.curve];
      let sum = 0, t = 0;
      for (let q = atEnd ? c[3] : c[0]; sum < length && t < 1;) {
        t += .01;
        const p = onCurve(c, atEnd ? 1 - t : t).point;
        sum += Math.hypot(p[0] - q[0], p[1] - q[1]); q = p;
      }
      if (atEnd) seg.curve = onCurve(c, 1 - t).left.slice(1); else { const r = onCurve(c, t).right; out[0].move = r[0]; seg.curve = r.slice(1); }
    }
    return out;
  }
  const endOf = seg => seg.move ?? seg.line ?? seg.curve?.[2];
  function pointBefore(segments, k) { return k > 0 ? endOf(segments[k - 1]) : null; }
  function heading(segments, atEnd) {
    if (atEnd) {
      const k = segments.length - 1, seg = segments[k], from = pointBefore(segments, k);
      const near = seg.curve ? [seg.curve[1], seg.curve[0], from].find(p => Math.hypot(p[0] - seg.curve[2][0], p[1] - seg.curve[2][1]) > .01) : from;
      return angle(near, endOf(seg));
    }
    const seg = segments[1], from = segments[0].move;
    return angle(seg.curve ? seg.curve.find(p => Math.hypot(p[0] - from[0], p[1] - from[1]) > .01) : seg.line, from);
  }

  function paint(segments, s, w) {
    if (!segments.length) return;
    for (const before of w.before) {
      const t = copy(s), v = wishes();
      options(before, t, v);
      if (v.draw) push(t, `<path d="${data(segments, s.corners)}" ${strokeOf(t)}/>`);
      if (v.fill) push(t, `<path d="${data(segments, s.corners)}" style="fill:${t.area ?? t.color}"/>`);
    }
    if (!s.clip) {
      let from = null;
      for (const seg of segments) {
        const p = endOf(seg);
        if (seg.curve) for (let t = .1; t < 1; t += .1) grow(onCurve([from, ...seg.curve], t).point, w.draw ? s.width / 2 : 0);
        if (p) { grow(p, w.draw ? s.width / 2 : 0); from = p; }
      }
    }
    if (w.fill) push(s, `<path d="${data(segments, s.corners)}" fill-rule="nonzero" style="fill:${s.area ?? s.color}"/>`);
    if (!w.draw) return;
    let line = segments;
    const open = segments.length > 1 && !segments[segments.length - 1].close && segments[segments.length - 1].move === undefined;
    if (open) {
      line = trim(trim(line, s.shorten[0], false), s.shorten[1], true);
      const kinds = s.arrows.map(k => k === '<' || k === '>' ? s.tip : k);
      if (kinds[0]) { const a = heading(line, false), p = line[0].move; line = trim(line, tip(kinds[0], s, p, a), false); }
      if (kinds[1]) { const a = heading(line, true), p = endOf(line[line.length - 1]); line = trim(line, tip(kinds[1], s, p, a), true); }
    }
    const d = data(line, s.corners);
    if (w.double) {
      push(s, `<path d="${d}" ${strokeOf(s, 2 * s.width + w.double)}/>`);
      push(s, `<path d="${d}" ${strokeOf({...s, dash: null}, w.double, COLORS.white)}/>`);
    } else push(s, `<path d="${d}" ${strokeOf(s)}/>`);
  }

  /* ---- Texts. The box of a text in TeX hugs its letters, so measure these and not the line. ---- */

  const pen = document.createElement('canvas').getContext('2d');
  function inkOf(line) {
    let up = 0, down = 0;
    const walker = document.createTreeWalker(line, NodeFilter.SHOW_TEXT);
    for (let node; (node = walker.nextNode());) {
      if (!node.data.trim() || node.parentElement.closest('.katex')) continue;
      const style = getComputedStyle(node.parentElement);
      pen.font = `${style.fontStyle} ${style.fontWeight} ${style.fontSize} ${style.fontFamily}`;
      const m = pen.measureText(node.data);
      up = Math.max(up, m.actualBoundingBoxAscent); down = Math.max(down, m.actualBoundingBoxDescent);
    }
    for (const strut of line.querySelectorAll('.katex-html > .base > .strut')) {
      const size = parseFloat(getComputedStyle(strut).fontSize), depth = -(parseFloat(strut.style.verticalAlign) || 0);
      up = Math.max(up, (parseFloat(strut.style.height) - depth) * size); down = Math.max(down, depth * size);
    }
    return [up, down];
  }
  /* \ifcase 1 a\or b\or c\fi is b. */
  const chosen = tex => tex.replace(/\\ifcase\s*(\d+)\s*([^]*?)\\fi(?![a-zA-Z])/g, (_, n, cases) => cases.split(/\\or(?![a-zA-Z])\s*/)[Number(n)] ?? '');
  function write(tex, s, w) {
    let size = s.size;
    tex = chosen(tex);
    tex = tex.trim().replace(/^(?:\\(tiny|scriptsize|footnotesize|small|normalsize|large|Large)(?![a-zA-Z])\s*)+/, (_, name) => { size = FONTS[name]; return ''; });
    if (!tex) return {el: null, w: 0, up: 0, down: 0, size};
    const el = document.createElement('div');
    el.className = 'tikz-text';
    el.style.fontSize = size * POINT + 'px';
    el.style.color = w.text ?? s.color;
    if (s.italic) el.style.fontStyle = 'italic';
    if (s.bold) el.style.fontWeight = '600';
    if (w.align) el.style.textAlign = w.align;
    const breaks = [];
    let start = 0;
    for (let i = 0; i < tex.length; i++) {
      if (tex.startsWith('\\\\', i)) { breaks.push(tex.slice(start, i)); i += 1; start = i + 1; const gap = /^\s*\[[^\]]*\]/.exec(tex.slice(start)); if (gap) { start += gap[0].length; i = start - 1; } }
      else if (tex[i] === '\\') i++;
      else if (tex[i] === '{') i = closing(tex, i);
      else if (tex[i] === '$') { i++; while (i < tex.length && tex[i] !== '$') i += tex[i] === '\\' ? 2 : 1; }
    }
    breaks.push(tex.slice(start));
    for (const part of breaks) {
      const line = document.createElement('div');
      line.innerHTML = label(part.trim()) + '<i class="tikz-foot"></i>';
      el.append(line);
    }
    board.append(el);
    const box = el.getBoundingClientRect(), lines = [...el.children], foot = line => line.querySelector(':scope > .tikz-foot').getBoundingClientRect().bottom - box.top;
    const first = lines[0], last = lines[lines.length - 1];
    const top = foot(first) - inkOf(first)[0], end = foot(last) + inkOf(last)[1];
    return {el, w: box.width / POINT, up: (foot(last) - top) / POINT, down: (end - foot(last)) / POINT, top, size};
  }

  /* A node at a point of the board. Its centre depends on its size, its anchor and its place. */
  function node(name, at, text, s, w) {
    const t = write(text, s, w), sep = w.sep ?? t.size / 3, edge = s.width / 2;
    let hw = Math.max(t.w / 2 + sep, w.min[0] / 2), hh = Math.max((t.up + t.down) / 2 + sep, w.min[1] / 2);
    if (w.shape === 'circle') hw = hh = Math.max(Math.hypot(t.w / 2 + sep, (t.up + t.down) / 2 + sep), w.min[0] / 2, w.min[1] / 2);
    const turn = w.turn, item = {at: [0, 0], shape: w.shape, w: hw + edge, h: hh + edge, rotate: turn, base: t.down - (t.up + t.down) / 2, size: t.size};
    // Shifts in the options of a node follow the scale of the picture. The node itself keeps its size.
    let m = [s.m[0], s.m[1], s.m[2], s.m[3], ...at];
    for (const shift of w.shift) m = times(m, shift);
    let point = [m[4], m[5]], anchor = w.anchor ?? 'center';
    if (w.place) {
      const [dx, dy, name] = w.place.way, k = dx && dy ? Math.SQRT1_2 : 1;
      point = plus(point, linear(m, [dx * w.place.by * k, dy * w.place.by * k]));
      anchor = name;
    }
    const from = anchorOf(item, anchor);
    item.at = [point[0] - from[0], point[1] - from[1]];
    const c = item.at;
    const around = turn ? ` transform="rotate(${-turn} ${xy(c)})"` : '';
    const outline = w.shape === 'circle'
      ? extra => `<circle cx="${(c[0] * POINT).toFixed(2)}" cy="${(-c[1] * POINT).toFixed(2)}" r="${wide(hw)}" ${extra}/>`
      : extra => `<rect x="${((c[0] - hw) * POINT).toFixed(2)}" y="${((-c[1] - hh) * POINT).toFixed(2)}" width="${wide(2 * hw)}" height="${wide(2 * hh)}" rx="${wide(Math.min(s.corners, hw, hh))}"${around} ${extra}/>`;
    if (w.fill) push(s, outline(`style="fill:${s.area ?? s.color}"`));
    if (w.draw && w.double) { push(s, outline(strokeOf(s, 2 * s.width + w.double))); push(s, outline(strokeOf({...s, dash: null}, w.double, COLORS.white))); }
    else if (w.draw) push(s, outline(strokeOf(s)));
    if (!s.clip) for (const a of [[1, 1], [1, -1], [-1, 1], [-1, -1]])
      grow(turn ? plus(c, linear([...polar(turn, 1), -Math.sin(turn * rad), Math.cos(turn * rad)], [a[0] * item.w, a[1] * item.h])) : plus(c, [a[0] * item.w, a[1] * item.h]));
    if (t.el) texts.push({...t, at: c, turn});
    if (name) names[name] = item;
    for (const raw of w.labels) {
      let text = raw, own = '';
      if (text[0] === '[') { const end = closing(text, 0); own = text.slice(1, end); text = text.slice(end + 1); }
      const parts = split(text, ':'), where = parts.length > 1 ? parts[0].trim() : 'above', words = bare(parts.length > 1 ? parts.slice(1).join(':') : text);
      const a = Object.hasOwn(PLACES, where) ? Math.atan2(PLACES[where][1], PLACES[where][0]) / rad : number(where);
      const state = copy(s), v = wishes();
      for (const style of state.every) options(style, state, v, true);
      v.draw = v.fill = false; v.shape = 'rectangle';
      state.color = s.color; state.dash = null;
      const spot = Object.hasOwn(ANCHORS, where) || Object.hasOwn(PLACES, where) ? border(item, a) : border(item, a);
      const near = (((a % 360) + 360) % 360), step = Math.round(near / 45) % 8, exact = Math.abs(near - 90 * Math.round(near / 90)) < 5;
      v.anchor = exact ? ['west', 'south', 'east', 'north'][Math.round(near / 90) % 4] : ['south west', 'south east', 'north east', 'north west'][Math.floor(near / 90)];
      if (step < 0) fail('label');
      options(own, state, v, true);
      node('', spot, words, state, v);
    }
    return item;
  }

  /* ---- Paths ---- */

  function path(text, s, w) {
    const segments = [], waiting = [];
    // now: {at, node}, last: the segment that nodes stand on, anchor: the point that + starts from
    let i = 0, now = null, start = null, last = null, anchor = null;
    const skip = () => { while (/\s/.test(text[i] ?? '')) i++; };
    const word = v => { skip(); return text.startsWith(v, i) && !/[a-z]/i.test(/[a-z]$/i.test(v) ? text[i + v.length] ?? '' : '') && (i += v.length, true); };
    const group = open => { skip(); if (text[i] !== open) return null; const end = closing(text, i), v = text.slice(i + 1, end); i = end + 1; return v; };
    const place = () => {
      skip();
      const relative = text.startsWith('++', i) ? 2 : text[i] === '+' ? 1 : 0;
      i += relative;
      const inside = group('(');
      if (inside === null) fail('path at ' + text.slice(i, i + 30));
      if (!relative) { const p = coordinate(inside, s); anchor = p.at; return p; }
      const at = plus(anchor ?? now.at, coordinate(inside, {...s, m: [s.m[0], s.m[1], s.m[2], s.m[3], 0, 0]}).at);
      if (relative === 2) anchor = at;
      return {at};
    };
    const move = p => { if (!segments.length || endOf(segments[segments.length - 1]) !== p) segments.push({move: p}); start = p; };
    const begin = p => { const end = segments.length && endOf(segments[segments.length - 1]); if (!end || Math.hypot(end[0] - p[0], end[1] - p[1]) > 1e-6) segments.push({move: p}); };
    const settle = () => { for (const f of waiting.splice(0)) f(); };
    function lineTo(to) {
      const a = now.node ? border(now.node, angle(now.at, to.at)) : now.at, b = to.node ? border(to.node, angle(to.at, now.at)) : to.at;
      begin(a); segments.push({line: b});
      last = t => ({point: between(a, b, t), slope: angle(a, b)});
      now = to;
      settle();
    }
    function curveTo(c1, c2, to) {
      const a = now.node ? border(now.node, angle(now.at, c1)) : now.at, b = to.node ? border(to.node, angle(to.at, c2)) : to.at;
      begin(a); segments.push({curve: [c1, c2, b]});
      last = t => onCurve([a, c1, c2, b], t);
      now = to;
      settle();
    }
    function bent(from, to, v) {
      const straight = angle(from.at, to.at);
      const out = v.out ?? straight + (v.bend ?? 0), into = v.in ?? straight + 180 - (v.bend ?? 0);
      const a = from.node ? border(from.node, out) : from.at, b = to.node ? border(to.node, into) : to.at;
      const reach = .3915 * v.loose * Math.hypot(b[0] - a[0], b[1] - a[1]);
      return [a, plus(a, polar(out, reach)), plus(b, polar(into, reach)), b];
    }
    /* node[..] (name) at (..) {text}: on the path it waits for the segment it stands on. */
    function readNode(isPoint, along) {
      const state = copy({...s, arrows: ['', ''], corners: 0, shorten: [0, 0], line: null, area: null}), v = wishes();
      let name = '', at = null, words = '';
      const own = [];
      for (;;) {
        skip();
        if (text[i] === '[') own.push(group('['));
        else if (text[i] === '(') name = group('(').trim();
        else if (word('at')) { const inside = group('('); at = coordinate(inside, s).at; }
        else break;
      }
      if (!isPoint) { words = group('{'); if (words === null) fail('node without a text'); }
      if (!isPoint) for (const style of state.every) options(style, state, v, true);
      for (const o of own) options(o, state, v, true);
      const make = (spot, slope) => {
        if (isPoint) {
          let m = [s.m[0], s.m[1], s.m[2], s.m[3], ...spot];
          for (const shift of v.shift) m = times(m, shift);
          names[name] = {at: [m[4], m[5]], shape: '', rotate: 0};
          if (!s.clip) grow(names[name].at);
          if (v.labels.length) { const labels = v.labels; v.labels = labels; v.sep = 0; const kept = names[name]; node('', kept.at, '', {...state, width: 0}, v); }
        } else {
          if (v.sloped) { let a = slope ?? 0; if (a > 90) a -= 180; if (a <= -90) a += 180; v.turn = a; }
          node(name, spot, words, state, v);
        }
      };
      if (at) after.push(() => make(at, 0));
      else if (along) waiting.push(() => { const p = last(v.pos ?? .5); after.push(() => make(p.point, p.slope)); });
      else if (v.pos !== null && last) { const p = last(v.pos); after.push(() => make(p.point, p.slope)); }
      else { const spot = now ? now.at : apply(s.m, [0, 0]); if (isPoint || !now) make(spot, 0); else after.push(() => make(spot, 0)); }
      if (isPoint && after.length) after.pop()();
    }
    const after = [], edges = [];
    /* What may stand between an operation and its target. */
    const nodesAlong = () => { for (;;) { if (word('node')) readNode(false, true); else if (word('coordinate')) readNode(true, true); else return; } };

    for (;;) {
      if (++steps > 200000) fail('too long');
      skip();
      if (i >= text.length) break;
      if (text[i] === '[') { options(group('['), s, w); continue; }
      if (text[i] === '(' || text[i] === '+') { const p = place(); now = p; last = null; if (!p.node) move(p.at); else start = p.at; continue; }
      if (word('--')) {
        nodesAlong();
        if (word('cycle')) {
          const a = now.at, b = start;
          if (now.node) begin(a);
          segments.push({close: true});
          last = t => ({point: between(a, b, t), slope: angle(a, b)});
          now = {at: start}; anchor = start;
          settle();
        } else if (word('plot')) plot(true);
        else lineTo(place());
        continue;
      }
      if (word('|-') || (text.startsWith('-|', i) && (i += 2, i))) {
        const down = text.slice(i - 2, i) === '|-', to = place();
        const corner = {at: down ? [now.at[0], to.at[1]] : [to.at[0], now.at[1]]};
        lineTo(corner); lineTo(to);
        continue;
      }
      if (word('..')) {
        if (!word('controls')) fail('curve');
        const from = anchor ?? now.at, c1 = place(); let c2 = c1;
        anchor = from;
        if (word('and')) {
          skip();
          const relative = text[i] === '+' && text[i + 1] !== '+';
          if (relative) {
            i++;
            const offset = coordinate(group('('), {...s, m: [s.m[0], s.m[1], s.m[2], s.m[3], 0, 0]}).at;
            c2 = {offset};
          } else c2 = place();
        }
        anchor = from;
        if (!word('..')) fail('curve');
        nodesAlong();
        const to = place();
        curveTo(c1.at, c2.offset ? plus(to.at, c2.offset) : c2.at, to);
        continue;
      }
      if (word('rectangle')) {
        const a = now, b = place(), back = inverse(s.m), p = apply(back, a.at), q = apply(back, b.at);
        segments.push({move: a.at}, {line: apply(s.m, [p[0], q[1]])}, {line: b.at}, {line: apply(s.m, [q[0], p[1]])}, {close: true});
        last = t => ({point: between(a.at, b.at, t), slope: angle(a.at, b.at)});
        now = b;
        continue;
      }
      if (word('circle') || (text.startsWith('ellipse', i) && word('ellipse'))) {
        const own = group('['), v = wishes();
        if (own !== null) options(own, copy(s), v);
        const size = own === null || v.radius === null ? group('(') : null;
        const radii = size === null ? [v.radius ?? w.radius] : size.split(/\band\b/).map(evaluate);
        if (!radii[0]) fail('circle');
        const [r, q = r] = radii;
        const u = linear(s.m, r.length ? [r.value, 0] : [r.value * s.x[0], r.value * s.x[1]]), v2 = linear(s.m, q.length ? [0, q.value] : [q.value * s.y[0], q.value * s.y[1]]);
        ring(now.at, u, v2);
        continue;
      }
      if (word('parabola')) {
        // Each half is a parabola with its vertex at the bend.
        const back = inverse(s.m), bend = word('bend') ? place() : now, to = place();
        for (const [from, end, vertex] of [[now, bend, bend], [bend, to, bend]]) {
          const a = apply(back, from.at), b = apply(back, end.at), v = apply(back, vertex.at), q = [(a[0] + b[0]) / 2, v[1]];
          if (from === end) continue;
          segments.push({curve: [apply(s.m, between(a, q, 2 / 3)), apply(s.m, between(b, q, 2 / 3)), end.at]});
        }
        last = null; now = to;
        continue;
      }
      if (word('arc')) {
        const own = group('['), inside = own === null ? group('(') : fail('arc with options'), [a, b, r] = split(inside, ':');
        const from = number(a), to = number(b), [p, q = p] = r.split(/\band\b/).map(evaluate);
        const u = linear(s.m, p.length ? [p.value, 0] : [p.value * s.x[0], p.value * s.x[1]]), v = linear(s.m, q.length ? [0, q.value] : [q.value * s.y[0], q.value * s.y[1]]);
        const centre = plus(plus(now.at, u, -Math.cos(from * rad)), v, -Math.sin(from * rad));
        const spot = t => plus(plus(centre, u, Math.cos(t * rad)), v, Math.sin(t * rad)), n = Math.max(1, Math.ceil(Math.abs(to - from) / 45)), h = (to - from) / n;
        begin(now.at);
        for (let k = 0; k < n; k++) {
          const t0 = from + k * h, t1 = t0 + h, f = 4 / 3 * Math.tan(h * rad / 4), way = t => plus(plus([0, 0], u, -Math.sin(t * rad)), v, Math.cos(t * rad));
          segments.push({curve: [plus(spot(t0), way(t0), f), plus(spot(t1), way(t1), -f), spot(t1)]});
        }
        last = t => ({point: spot(from + t * (to - from)), slope: angle(spot(from + t * (to - from) - h / 50), spot(from + t * (to - from) + h / 50))});
        now = {at: spot(to)}; anchor = now.at;
        continue;
      }
      if (word('grid')) {
        const own = group('['), v = wishes();
        if (own !== null) options(own, copy(s), v);
        const step = v.step ?? w.step, back = inverse(s.m), a = apply(back, now.at), to = place(), b = apply(back, to.at);
        const dx = step ? (step.length ? step.value : step.value * s.x[0]) : UNITS.cm, dy = step ? (step.length ? step.value : step.value * s.y[1]) : UNITS.cm;
        const [x0, x1] = [a[0], b[0]].sort((p, q) => p - q), [y0, y1] = [a[1], b[1]].sort((p, q) => p - q);
        if ((x1 - x0) / dx > 500 || (y1 - y0) / dy > 500) fail('grid');
        for (let x = Math.ceil(x0 / dx - 1e-6) * dx; x <= x1 + 1e-3; x += dx) segments.push({move: apply(s.m, [x, y0])}, {line: apply(s.m, [x, y1])});
        for (let y = Math.ceil(y0 / dy - 1e-6) * dy; y <= y1 + 1e-3; y += dy) segments.push({move: apply(s.m, [x0, y])}, {line: apply(s.m, [x1, y])});
        now = to;
        continue;
      }
      if (word('to')) {
        const v = {...wishes(), bend: w.bend, out: w.out, in: w.in, loose: w.loose}, own = group('[');
        if (own !== null) options(own, s, v);
        nodesAlong();
        const to = place();
        if (v.bend === null && v.out === null && v.in === null) { lineTo(to); continue; }
        const [a, c1, c2, b] = bent(now, to, v);
        begin(a); segments.push({curve: [c1, c2, b]});
        last = t => onCurve([a, c1, c2, b], t);
        now = to;
        settle();
        continue;
      }
      if (word('edge')) {
        const state = copy(s), v = {...wishes(), bend: w.bend, out: w.out, in: w.in, loose: w.loose}, own = group('[');
        v.draw = true;
        if (own !== null) options(own, state, v);
        const from = now, kept = last;
        nodesAlong();
        const to = place(), c = bent(from, to, v), flat = v.bend === null && v.out === null && v.in === null;
        const line = flat ? [{move: from.node ? border(from.node, angle(from.at, to.at)) : from.at}, {line: to.node ? border(to.node, angle(to.at, from.at)) : to.at}]
          : [{move: c[0]}, {curve: c.slice(1)}];
        last = flat ? t => ({point: between(line[0].move, line[1].line, t), slope: angle(line[0].move, line[1].line)}) : t => onCurve(c, t);
        settle();
        last = kept;
        edges.push(() => paint(line, state, v));
        continue;
      }
      if (word('node')) { readNode(false, false); continue; }
      if (word('coordinate')) { readNode(true, false); continue; }
      if (word('plot')) { plot(false); continue; }
      if (text.startsWith('\\foreach', i)) {
        const {end, bodies} = loop(text, i);
        text = text.slice(0, i) + bodies.map(b => b.text).join(' ') + text.slice(end);
        continue;
      }
      fail('path at ' + text.slice(i, i + 40));
    }
    function ring(c, u, v) {
      const k = .5522848, at = (a, b) => plus(plus(c, u, a), v, b);
      segments.push({move: at(1, 0)}, {curve: [at(1, k), at(k, 1), at(0, 1)]}, {curve: [at(-k, 1), at(-1, k), at(-1, 0)]},
        {curve: [at(-1, -k), at(-k, -1), at(0, -1)]}, {curve: [at(k, -1), at(1, -k), at(1, 0)]}, {close: true});
    }
    function plot(joined) {
      const v = {...w}, own = group('['), points = [];
      if (own !== null) options(own, copy(s), v);
      if (word('coordinates')) {
        const inside = group('{');
        for (let k = 0; k < inside.length; k++) if (inside[k] === '(') { const end = closing(inside, k); points.push(coordinate(inside.slice(k + 1, end), s).at); k = end; }
      } else {
        const pair = group('(');
        for (let k = 0; k < v.samples; k++) {
          const x = v.domain[0] + (v.domain[1] - v.domain[0]) * k / (v.samples - 1);
          points.push(coordinate(put(pair, v.variable, `(${x.toFixed(9)})`), s).at);
        }
      }
      if (points.length < 2) fail('plot');
      if (joined) segments.push({line: points[0]}); else segments.push({move: points[0]});
      points.slice(1).forEach((p, k) => {
        if (!v.smooth) { segments.push({line: p}); return; }
        const a = points[k], before = points[k - 1] ?? a, next = points[k + 2] ?? p;
        segments.push({curve: [plus(a, plus(p, before, -1), 1 / 6), plus(p, plus(next, a, -1), -1 / 6), p]});
      });
      now = {at: points[points.length - 1]}; anchor = now.at;
      last = t => ({point: points[Math.round(t * (points.length - 1))], slope: 0});
    }
    return {segments, finish() { for (const f of edges) f(); for (const f of after) f(); }};
  }
  function inverse([a, b, c, d, e, f]) {
    const k = a * d - b * c;
    if (!k) fail('scale');
    return [d / k, -b / k, -c / k, a / k, (c * f - d * e) / k, (b * e - a * f) / k];
  }

  /* ---- Statements ---- */

  /* A \foreach at s[at]: its bodies with the values put in, and where it ends. */
  function loop(s, at) {
    const head = /^\\foreach\s*((?:\\[a-zA-Z]+\s*\/?\s*)+)(?:\[([^\]]*)\])?\s*in\s*/.exec(s.slice(at)) ?? fail('loop at ' + s.slice(at, at + 40));
    const vars = [...head[1].matchAll(/\\([a-zA-Z]+)/g)].map(m => m[1]);
    let count = null, first = 1;
    if (head[2]) {
      const m = /^\s*count\s*=\s*\\([a-zA-Z]+)(?:\s+from\s+(-?\d+))?\s*$/.exec(head[2]) ?? fail('loop option ' + head[2]);
      count = m[1]; first = Number(m[2] ?? 1);
    }
    let i = at + head[0].length;
    if (s[i] !== '{') fail('loop list');
    let end = closing(s, i);
    const values = listed(s.slice(i + 1, end));
    i = end + 1;
    while (/\s/.test(s[i] ?? '')) i++;
    let body;
    if (s[i] === '{') { end = closing(s, i); body = s.slice(i + 1, end); end++; }
    else { end = statementEnd(s, i); body = s.slice(i, end); }
    const bodies = values.map((value, k) => {
      const parts = split(value, '/').map(bare);
      let text = body;
      vars.forEach((name, j) => { text = put(text, name, parts[Math.min(j, parts.length - 1)]); });
      if (count) text = put(text, count, String(first + k));
      return {text};
    });
    return {end, bodies};
  }
  function statementEnd(s, i) {
    if (s.startsWith('\\foreach', i)) return loop(s, i).end;
    for (; i < s.length; i++) {
      if (s[i] === '\\') i++;
      else if ('{[('.includes(s[i])) i = closing(s, i);
      else if (s[i] === ';') return i + 1;
    }
    return fail('statement without an end');
  }

  function run(s, state) {
    let i = 0;
    const group = () => { while (/\s/.test(s[i] ?? '')) i++; if (s[i] !== '{') fail('argument'); const end = closing(s, i), v = s.slice(i + 1, end); i = end + 1; return v; };
    while (i < s.length) {
      if (++steps > 200000) fail('too long');
      if (/[\s;]/.test(s[i])) { i++; continue; }
      if (s[i] === '{') { const end = closing(s, i); run(s.slice(i + 1, end), copy(state)); i = end + 1; continue; }
      const name = /^\\([a-zA-Z]+)/.exec(s.slice(i, i + 40))?.[1] ?? fail('statement at ' + s.slice(i, i + 40));
      if (name === 'foreach') {
        const {end, bodies} = loop(s, i);
        for (const b of bodies) run(b.text, copy(state));
        i = end;
        continue;
      }
      const at = i;
      i += name.length + 1;
      if (name === 'begin') {
        const env = group();
        if (env !== 'scope') fail('environment ' + env);
        let depth = 1, j = i;
        for (const m of s.slice(i).matchAll(/\\(begin|end)\{scope\}/g)) { depth += m[1] === 'begin' ? 1 : -1; if (!depth) { j = i + m.index; break; } }
        if (depth) fail('scope');
        let body = s.slice(i, j);
        const inner = copy(state), own = /^\s*\[/.exec(body);
        if (own) { const end = closing(body, own[0].length - 1); options(body.slice(own[0].length, end), inner, wishes()); body = body.slice(end + 1); }
        run(body, inner);
        i = j + '\\end{scope}'.length;
        continue;
      }
      if (name === 'pgfmathsetmacro' || name === 'pgfmathtruncatemacro') {
        const target = bare(group()).slice(1), value = number(group());
        s = put(s.slice(i), target, name === 'pgfmathsetmacro' ? shown(value) : String(Math.trunc(value + (value < 0 ? -1e-9 : 1e-9)))); i = 0;
        continue;
      }
      if (name === 'def' || name === 'newcommand' || name === 'renewcommand') {
        const m = /^\s*(?:\{\\([a-zA-Z]+)\}|\\([a-zA-Z]+))\s*(?:\[(\d)\]|((?:#\d)*))\s*/.exec(s.slice(i)) ?? fail('definition');
        i += m[0].length;
        const body = group(), n = Number(m[3] ?? (m[4]?.length ?? 0) / 2);
        s = expand(s.slice(i), m[1] ?? m[2], n, body); i = 0;
        continue;
      }
      if (name === 'tikzset') { options(group(), state, wishes()); continue; }
      if (name === 'ifnum' || name === 'ifdim') {
        const m = /^\s*([^<>=]*)([<>=])\s*(-?[\d.]+(?:pt)?)\s?/.exec(s.slice(i)) ?? fail('condition');
        const a = number(m[1]), b = number(m[3]), yes = m[2] === '<' ? a < b : m[2] === '>' ? a > b : a === b;
        i += m[0].length;
        let depth = 1, other = -1, end = -1;
        for (const k of s.slice(i).matchAll(/\\(ifnum|ifdim|else|fi)(?![a-zA-Z])/g)) {
          if (k[1] === 'fi') { if (!--depth) { end = i + k.index; break; } } else if (k[1] === 'else') { if (depth === 1) other = i + k.index; } else depth++;
        }
        if (end < 0) fail('condition');
        run(yes ? s.slice(i, other < 0 ? end : other) : other < 0 ? '' : s.slice(other + 5, end), state);
        i = end + 3;
        continue;
      }
      if (['small', 'footnotesize', 'scriptsize', 'normalsize'].includes(name)) { state.size = FONTS[name]; continue; }
      if (!['draw', 'fill', 'filldraw', 'path', 'node', 'coordinate', 'clip'].includes(name)) fail('command \\' + name);
      const end = statementEnd(s, i), own = copy(state), w = wishes();
      w.draw = name === 'draw' || name === 'filldraw'; w.fill = name === 'fill' || name === 'filldraw';
      let text = s.slice(i, end - 1);
      if (name === 'node' || name === 'coordinate') text = name + ' ' + text;
      const {segments, finish} = path(text, own, w);
      if (name === 'clip') {
        const key = `${id}-clip-${defs.length}`;
        defs.push(`<clipPath id="${key}"><path d="${data(segments, 0)}"${state.clip ? ` clip-path="url(#${state.clip})"` : ''}/></clipPath>`);
        paint(segments, {...own, clip: ''}, wishes());
        state.clip = key;
      } else { paint(segments, own, w); finish(); }
      i = end;
      if (at === i) fail('statement');
    }
  }
  function expand(s, name, n, body) {
    const find = new RegExp('\\\\' + name + '(?![a-zA-Z])');
    for (let round = 0, m; (m = find.exec(s)); round++) {
      if (round > 2000) fail('macro ' + name);
      let i = m.index + m[0].length;
      const values = [];
      for (let k = 0; k < n; k++) { while (/\s/.test(s[i] ?? '')) i++; if (s[i] !== '{') fail('macro ' + name); const end = closing(s, i); values.push(s.slice(i + 1, end)); i = end + 1; }
      s = s.slice(0, m.index) + body.replace(/#(\d)/g, (_, k) => values[k - 1]) + s.slice(i);
    }
    return s;
  }

  const outer = /^\s*\\begin\{tikzpicture\}\s*([^]*)\\end\{tikzpicture\}\s*$/.exec(source);
  let body = outer ? outer[1] : source;
  const state = base(), own = /^\s*\[/.exec(body);
  if (own) { const end = closing(body, own[0].length - 1); options(body.slice(own[0].length, end), state, wishes()); body = body.slice(end + 1); }
  run(body, state);

  const [x0, y0, x1, y1] = limits;
  if (!(x1 > x0) || !(y1 > y0)) fail('empty drawing');
  const w = (x1 - x0) * POINT, h = (y1 - y0) * POINT;
  if (w > 4000 || h > 4000) fail('size');
  board.style.width = w + 'px';
  board.style.height = h + 'px';
  board.insertAdjacentHTML('afterbegin', `<svg aria-hidden="true" width="${w.toFixed(2)}" height="${h.toFixed(2)}" viewBox="${(x0 * POINT).toFixed(2)} ${(-y1 * POINT).toFixed(2)} ${w.toFixed(2)} ${h.toFixed(2)}">${defs.length ? `<defs>${defs.join('')}</defs>` : ''}${shapes.join('')}</svg>`);
  for (const t of texts) {
    // The middle of the letters stands on the centre of the node.
    const middle = t.top + (t.up + t.down) / 2 * POINT;
    t.el.style.left = ((t.at[0] - x0) * POINT - t.w * POINT / 2).toFixed(2) + 'px';
    t.el.style.top = ((y1 - t.at[1]) * POINT - middle).toFixed(2) + 'px';
    if (t.turn) { t.el.style.transformOrigin = `50% ${middle}px`; t.el.style.transform = `rotate(${-t.turn}deg)`; }
  }
  return {width: w, height: h};
}

/* Shrink a board that is wider than its place. */
function fit(host) {
  const board = host.querySelector('.tikz-board');
  if (!board) return;
  const k = Math.min(1, host.clientWidth / parseFloat(board.style.width));
  board.style.transform = k < 1 ? `scale(${k})` : '';
  host.style.height = parseFloat(board.style.height) * k + 'px';
}
return {draw, fit};
})();

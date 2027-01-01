const root = document.documentElement;
root.classList.add('js');
const darkMedia = matchMedia('(prefers-color-scheme: dark)');

function applyTheme() {
  root.dataset.theme = localStorage.theme || (darkMedia.matches ? 'carbon' : 'atlas');
  const control = document.querySelector('#theme');
  if (control) control.textContent = root.dataset.theme === 'atlas' ? '◐ Carbon' : '◑ Atlas';
}
applyTheme();
darkMedia.onchange = applyTheme;

const KATEX_OPTS = {
  delimiters: [
    {left: '$$', right: '$$', display: true},
    {left: '$', right: '$', display: false},
    {left: '\\(', right: '\\)', display: false},
    {left: '\\[', right: '\\]', display: true}
  ],
  macros: {
    '\\Q': '\\mathbb{Q}',
    '\\R': '\\mathbb{R}',
    '\\C': '\\mathbb{C}',
    '\\Z': '\\mathbb{Z}',
    '\\E': '\\mathbb{E}',
    '\\dd': '\\mathrm{d}',
    '\\ii': '\\mathrm{i}'
  },
  throwOnError: false
};

function renderMath(el) {
  if (window.renderMathInElement && el) {
    renderMathInElement(el, KATEX_OPTS);
  }
}

/* The address in the reader of a chapter, from the link to its PDF. */
function readerAddress(pdf, slug) {
  const part = pdf.startsWith('preprints/') ? 'syntheses-and-compressions' : /^([\w-]+)\.pdf/.exec(pdf)?.[1];
  return part && slug ? `read.html?c=${part}/${slug}` : '';
}
function readerLink(href, text) {
  const a = document.createElement('a');
  a.className = 'read-link';
  a.href = href;
  a.textContent = text;
  return a;
}
/* The pages are written with links to the PDF. Send the title of a chapter to its entry page, and keep the PDF for its preview. */
function toEntryPage(link, slug) {
  link.dataset.pdf = link.getAttribute('href');
  link.href = `chapter/${slug}/`;
}
function setupReaderLinks() {
  for (const row of document.querySelectorAll('.entry > a.row')) {
    const href = readerAddress(row.getAttribute('href'), row.dataset.slug);
    if (!href) continue;
    row.after(readerLink(href, 'Read →'));
    toEntryPage(row, row.dataset.slug);
  }
  for (const badge of document.querySelectorAll('a.ch-badge[data-slug]')) toEntryPage(badge, badge.dataset.slug);
  for (const body of document.querySelectorAll('.theorem-table tbody')) {
    const title = body.querySelector('th a');
    if (title) toEntryPage(title, body.id);
    for (const row of body.querySelectorAll('tr[data-kind]')) {
      const page = row.querySelector('.page');
      const href = readerAddress(page.getAttribute('href'), body.id);
      if (href) page.after(readerLink(`${href}#${row.id.slice(body.id.length + 2)}`, 'Read'));
    }
  }
}

/* The abstracts are TeX. Write the accents, quotes and dashes of the text as characters, and leave formulas to KaTeX. */
const MARKS = {"'": '\u0301', '`': '\u0300', '^': '\u0302', '"': '\u0308', '~': '\u0303', '=': '\u0304', '.': '\u0307',
  H: '\u030b', c: '\u0327', k: '\u0328', r: '\u030a', u: '\u0306', v: '\u030c'};
const LETTERS = {l: 'ł', L: 'Ł', o: 'ø', O: 'Ø', ss: 'ß', ae: 'æ', AE: 'Æ', aa: 'å', AA: 'Å', i: 'ı', S: '§'};
function plainText(tex) {
  const accent = (_, mark, letter) => (letter.replace(/^\\i$/, 'i') + MARKS[mark]).normalize('NFC');
  return tex.split(/(\$[^$]*\$|\\\([^]*?\\\)|\\\[[^]*?\\\])/).map((s, i) => i % 2 ? s : s
    .replace(/\\(['`^"~=.])\s*\{?(\\i|[a-zA-Z])\}?/g, accent)
    .replace(/\\([Hckruv])\s*\{(\\i|[a-zA-Z])\}/g, accent)
    .replace(/\\([Hckruv]) (\\i|[a-zA-Z])/g, accent)
    .replace(/\\(?:emph|texttt|textit|textbf|textup)\s*\{([^{}]*)\}/g, '$1')
    .replace(/\\allowbreak\s*/g, '')
    .replace(/\\(l|L|o|O|ss|ae|AE|aa|AA|i|S)(?![a-zA-Z])(?:\{\}|\s+)?/g, (_, name) => LETTERS[name])
    .replace(/``/g, '“').replace(/''/g, '”').replace(/---/g, '—').replace(/--/g, '–')
    .replace(/~|\\ /g, '\u00a0').replace(/\\([%&#_$])/g, '$1').replace(/[{}]/g, '')).join('');
}

addEventListener('DOMContentLoaded', () => {
  applyTheme();
  const themeBtn = document.querySelector('#theme');
  if (themeBtn) {
    themeBtn.onclick = () => {
      localStorage.theme = root.dataset.theme === 'atlas' ? 'carbon' : 'atlas';
      applyTheme();
    };
  }
  setupTheoremFilter();
  setupReaderLinks();
  setupHoverPreviews();
  setupChapterFilter();
  setupBoundsFilter();
});

function setupHoverPreviews() {
  const links = document.querySelectorAll('a[data-abstract], a[data-summary]');
  if (!links.length) return;
  const desktop = matchMedia('(hover: hover) and (pointer: fine) and (min-width: 800px) and (min-height: 540px)');
  const tip = document.createElement('aside');
  tip.id = 'paper-preview';
  tip.setAttribute('role', 'tooltip');
  tip.hidden = true;
  tip.innerHTML =
    '<div class="eyebrow"></div>' +
    '<div class="preview-title"></div>' +
    '<div class="abstract"></div>' +
    '<div class="meta"></div>' +
    '<div class="preview-links"></div>';
  document.body.append(tip);

  let current = null, pending = null, timer = null, pointerNow = undefined;
  let usingMouse = false, byFocus = false;
  addEventListener('pointerdown', () => { usingMouse = true; }, true);
  addEventListener('keydown', () => { usingMouse = false; }, true);

  function close() {
    clearTimeout(timer);
    pending = null;
    if (current) current.removeAttribute('aria-describedby');
    current = null;
    tip.hidden = true;
  }

  function show(link, pointerX) {
    if (!desktop.matches) return;
    const box = link.getBoundingClientRect();
    if (box.bottom < 0 || box.top > innerHeight) return close();

    const code = link.dataset.code || '';
    const part = link.dataset.part || '';
    const title = link.dataset.title || link.textContent.trim();
    const abstractText = link.dataset.abstract || link.dataset.summary || '';
    const keywords = link.dataset.keywords || '';

    tip.querySelector('.eyebrow').textContent = code && part ? `${code} · ${part}` : (code || part);
    tip.querySelector('.preview-title').textContent = title;

    const absBox = tip.querySelector('.abstract');
    absBox.replaceChildren();
    for (const para of abstractText.split(/\n\s*\n/)) {
      if (!para.trim()) continue;
      const p = document.createElement('p');
      p.textContent = plainText(para.trim());
      absBox.append(p);
    }
    renderMath(absBox);

    const metaBox = tip.querySelector('.meta');
    metaBox.textContent = keywords ? 'Keywords: ' + keywords : '';
    metaBox.hidden = !keywords;

    const linksBox = tip.querySelector('.preview-links');
    linksBox.replaceChildren();
    const pdfHref = link.dataset.pdf || link.getAttribute('href');
    const readHref = readerAddress(pdfHref || '', link.dataset.slug);
    if (link.dataset.pdf) {
      const c = document.createElement('a');
      c.href = link.getAttribute('href');
      c.textContent = 'Chapter page →';
      linksBox.append(c);
    }
    if (readHref) {
      const r = document.createElement('a');
      r.href = readHref;
      r.textContent = 'Read here →';
      linksBox.append(r);
    }
    if (pdfHref) {
      const a = document.createElement('a');
      a.href = pdfHref;
      a.textContent = 'Open chapter PDF →';
      linksBox.append(a);
    }
    if (link.dataset.slug) {
      const t = document.createElement('a');
      t.href = 'theorems.html#' + encodeURIComponent(link.dataset.slug);
      t.textContent = 'Theorems in table →';
      linksBox.append(t);
    }
    linksBox.hidden = !linksBox.childElementCount;

    tip.style.maxHeight = '';
    tip.hidden = false;

    const gap = 8, edge = 16;
    const below = innerHeight - box.bottom - gap - edge;
    const above = box.top - gap - edge;
    let height = tip.offsetHeight;
    const placeBelow = below >= height || (above < height && below >= above);
    if (height > (placeBelow ? below : above)) {
      height = Math.max(160, placeBelow ? below : above);
      tip.style.maxHeight = height + 'px';
    }
    const top = placeBelow ? box.bottom + gap : box.top - height - gap;
    const left = Math.min(
      pointerX === undefined ? box.left : pointerX + 12,
      document.documentElement.clientWidth - tip.offsetWidth - edge
    );
    tip.style.left = Math.max(edge, left) + 'px';
    tip.style.top = Math.max(edge, top) + 'px';
    link.setAttribute('aria-describedby', tip.id);
  }

  function schedule(link, x) {
    if (!desktop.matches) return;
    clearTimeout(timer);
    byFocus = x === undefined;
    if (!tip.hidden && current) {
      if (link === current) { pending = null; return; }
      pending = link;
      timer = setTimeout(() => {
        pending = null;
        current.removeAttribute('aria-describedby');
        current = link;
        show(link, byFocus ? undefined : pointerNow ?? x);
      }, byFocus ? 0 : 220);
      return;
    }
    close();
    current = link;
    timer = setTimeout(() => show(link, byFocus ? undefined : pointerNow ?? x), byFocus ? 0 : 220);
  }

  function leave() {
    pending = null;
    clearTimeout(timer);
    timer = setTimeout(close, 220);
  }

  for (const link of links) {
    link.addEventListener('pointerenter', e => {
      if (e.pointerType === 'mouse') { pointerNow = e.clientX; schedule(link, e.clientX); }
    });
    link.addEventListener('pointermove', e => {
      if (e.pointerType === 'mouse') pointerNow = e.clientX;
    });
    link.addEventListener('pointerleave', () => {
      if (current === link || pending === link) leave();
    });
    link.addEventListener('focus', () => {
      if (!usingMouse) schedule(link);
    });
    link.addEventListener('blur', e => {
      if (current === link && !tip.contains(e.relatedTarget)) close();
    });
  }

  tip.addEventListener('pointerenter', () => clearTimeout(timer));
  tip.addEventListener('pointerleave', leave);
  tip.addEventListener('focusout', e => {
    if (current && !tip.contains(e.relatedTarget) && e.relatedTarget !== current) close();
  });
  desktop.addEventListener('change', close);
  window.addEventListener('resize', close);
  window.addEventListener('scroll', () => { if (current && byFocus) show(current); else close(); }, {passive: true});
  document.addEventListener('pointerdown', e => { if (!tip.contains(e.target)) close(); }, {passive: true});
  document.addEventListener('keydown', e => { if (e.key === 'Escape') close(); });
}

function setupChapterFilter() {
  const input = document.querySelector('#chapter-query');
  const toggleBtn = document.querySelector('#toggle-parts');
  const countEl = document.querySelector('#chapter-count');
  const groups = [...document.querySelectorAll('.group-row')];
  if (!input || !groups.length) return;

  const items = groups.map(row => {
    const details = row.querySelector('details.paper-group');
    const entries = [...row.querySelectorAll('.entry')].map(el => {
      const a = el.querySelector('a.row');
      const hay = [
        a?.dataset.code, a?.dataset.part, a?.dataset.title,
        a?.dataset.summary, a?.dataset.keywords
      ].join(' ').toLowerCase();
      return {el, hay};
    });
    return {row, details, entries};
  });

  function updateToggle() {
    if (!toggleBtn) return;
    const allOpen = items.every(g => g.row.hidden || g.details.open);
    toggleBtn.textContent = allOpen ? 'Collapse all' : 'Expand all';
  }

  function filter() {
    const terms = input.value.toLowerCase().trim().split(/\s+/).filter(Boolean);
    let shown = 0, total = 0;
    for (const g of items) {
      let partShown = 0;
      for (const e of g.entries) {
        total++;
        const match = terms.every(t => e.hay.includes(t));
        e.el.hidden = !match;
        if (match) { partShown++; shown++; }
      }
      g.row.hidden = partShown === 0;
      if (terms.length > 0 && partShown > 0) g.details.open = true;
    }
    if (countEl) {
      countEl.textContent = terms.length
        ? `${shown} of ${total} chapters`
        : `${total} chapters`;
    }
    updateToggle();
  }

  if (toggleBtn) {
    toggleBtn.hidden = false;
    toggleBtn.onclick = () => {
      const allOpen = items.every(g => g.row.hidden || g.details.open);
      for (const g of items) if (!g.row.hidden) g.details.open = !allOpen;
      updateToggle();
    };
  }
  for (const g of items) g.details.addEventListener('toggle', updateToggle);
  // An entry page links its keywords here, as in ./?q=word.
  input.value = new URLSearchParams(location.search).get('q') || input.value;
  input.addEventListener('input', filter);
  filter();
  // The README links to a part, as in ./#part-a.
  const openPart = () => {
    const row = /^#part-[a-z]$/.test(location.hash) && document.querySelector(location.hash);
    if (!row) return;
    row.querySelector('details').open = true;
    row.scrollIntoView();
  };
  openPart();
  addEventListener('hashchange', openPart);
}

/* The table of theorems. A page made before this function has its own filter, and its form is already shown. */
function setupTheoremFilter() {
  const form = document.querySelector('#filters');
  if (!form || !form.hidden) return;
  const query = form.querySelector('#query'), part = form.querySelector('#part'), kind = form.querySelector('#kind');
  const groups = Array.from(document.querySelectorAll('.theorem-table tbody'), body => {
    const title = body.rows[0].textContent.toLowerCase();
    const rows = Array.from(body.querySelectorAll('[data-kind]'), row => [row, title + ' ' + row.textContent.toLowerCase()]);
    return [body, rows];
  });
  function filter() {
    const terms = query.value.toLowerCase().trim().split(/\s+/);
    let count = 0;
    for (const [body, rows] of groups) {
      const before = count;
      for (const [row, text] of rows) {
        row.hidden = Boolean((part.value && body.dataset.part !== part.value) ||
          (kind.value && row.dataset.kind !== kind.value) || !terms.every(term => text.includes(term)));
        if (!row.hidden) count++;
      }
      body.hidden = before === count;
    }
    form.querySelector('output').value = count.toLocaleString('en') + (count === 1 ? ' result' : ' results');
    document.querySelector('#empty').hidden = count > 0;
  }
  form.hidden = false;
  form.oninput = filter;
  form.onreset = () => requestAnimationFrame(filter);
  form.onsubmit = event => event.preventDefault();
  filter();
}

function setupBoundsFilter() {
  const form = document.querySelector('#bounds-filters');
  if (!form) return;
  const query = form.querySelector('#bounds-query');
  const topic = form.querySelector('#bounds-topic');
  const kind = form.querySelector('#bounds-kind');
  const out = form.querySelector('#bounds-count');
  const empty = document.querySelector('#bounds-empty');
  const bodies = [...document.querySelectorAll('.bounds-table tbody')].map(body => ({
    body,
    topic: body.dataset.topic || '',
    rows: [...body.querySelectorAll('tr[data-kind]')].map(tr => ({
      tr,
      kind: tr.dataset.kind || '',
      text: (body.rows[0].textContent + ' ' + tr.textContent).toLowerCase()
    }))
  }));

  function filter() {
    const terms = query.value.toLowerCase().trim().split(/\s+/).filter(Boolean);
    let shown = 0;
    for (const g of bodies) {
      let groupShown = 0;
      const topicOk = !topic.value || g.topic === topic.value;
      for (const r of g.rows) {
        const ok = topicOk && (!kind.value || r.kind.includes(kind.value)) && terms.every(t => r.text.includes(t));
        r.tr.hidden = !ok;
        if (ok) { groupShown++; shown++; }
      }
      g.body.hidden = groupShown === 0;
    }
    if (out) out.value = `${shown} ${shown === 1 ? 'result' : 'results'}`;
    if (empty) empty.hidden = shown > 0;
  }

  form.hidden = false;
  form.oninput = filter;
  form.onreset = () => requestAnimationFrame(filter);
  form.onsubmit = e => e.preventDefault();
  filter();
}

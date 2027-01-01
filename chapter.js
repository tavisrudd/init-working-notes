/* The entry page of a chapter, chapter/SLUG/. The page itself holds the title and the summary. The rest comes from the
published files of the chapter: chapter.json for the abstract, the main results and the keywords, and its TeX for the
numbers. Nothing here is prepared when a chapter changes. */
(async () => {
'use strict';

const main = document.querySelector('main[data-chapter]');
const {load, text, SYNTHESIS} = window.TexReader;
const [part, slug] = main.dataset.chapter.split('/');
const $ = selector => main.querySelector(selector);
const element = (tag, className, html = '') => { const e = document.createElement(tag); e.className = className; e.innerHTML = html; return e; };
const link = (href, words) => { const a = document.createElement('a'); a.href = href; a.textContent = words; return a; };
const json = async path => JSON.parse(await text(path));
const reader = `read.html?c=${part}/${slug}`;

/* Links with a word before them, as in "Keywords: a; b". */
function row(className, word, links) {
  const p = element('p', className);
  p.append(word);
  links.forEach((a, k) => p.append(...k ? ['; '] : [], a));
  return p;
}

const meta = await json(`chapters/${part}/${slug}/chapter.json`);
$('h1').textContent = meta.title;
$('#summary').textContent = meta.summary;
document.title = `${meta.title} · Working Notes`;

const [{chapter, volume: place, result}, volume] = await Promise.all([load(part, slug, window.katex), json('volume.json')]);
// The HTML below comes from convert(), which makes text and formulas of the TeX and lets no other markup through.
const inPart = `./#part-${place.letter.toLowerCase()}`;
$('#place').textContent = `Part ${place.letter}. ${place.title} · Chapter ${chapter.code}`;
$('#place').href = inPart;
$('#pdf').href = part === SYNTHESIS ? `preprints/${slug}.pdf` : `${part}.pdf#nameddest=part.${chapter.code}`;

const record = $('#record');
record.replaceChildren(`Working Notes ${volume.version}`);
if (volume.doi) record.append(' · ', link('https://doi.org/' + volume.doi, 'DOI ' + volume.doi));

const abstract = element('blockquote', '');
(meta.abstract || meta.summary).split(/\n\s*\n/).forEach((words, k) =>
  abstract.append(element('p', '', (k ? '' : '<strong>Abstract.</strong> ') + result.inline(words.trim()))));
const live = $('#live');
live.replaceChildren(abstract);

if (meta.theorems.length) {
  const list = element('ul', 'main-results');
  const number = label => { const l = result.labels[label]; return l ? `${l.kind[0].toUpperCase()}${l.kind.slice(1)} ${l.num}` : 'Result'; };
  const at = label => Object.keys(result.labels).indexOf(label);
  for (const {label, statement} of [...meta.theorems].sort((a, b) => at(a.label) - at(b.label))) {
    const item = element('li', ''), words = element('p', '', result.inline(statement));
    // A reference in a statement leads into the reader, since its target is not on this page.
    words.querySelectorAll('a[href^="#"]').forEach(a => a.setAttribute('href', reader + a.getAttribute('href')));
    item.append(link(`${reader}#${label}`, number(label)), words);
    list.append(item);
  }
  live.append(element('p', 'eyebrow', 'Main results'), list);
}

if (meta.keywords.length) live.append(row('keywords', 'Keywords: ', meta.keywords.map(word => link('./?q=' + encodeURIComponent(word), word))));
if (meta.related_dois.length) live.append(row('keywords', 'Related work: ', meta.related_dois.map(doi => link('https://doi.org/' + encodeURI(doi), doi))));
live.append(row('more', 'More in ', [link(inPart, place.title)]));

const near = element('div', 'near'), k = place.slugs.indexOf(slug);
const beside = (n, words) => place.slugs[n] ? link(`chapter/${place.slugs[n]}/`, words) : document.createElement('span');
near.append(beside(k - 1, `← Chapter ${place.letter}${k}`), beside(k + 1, `Chapter ${place.letter}${k + 2} →`));
live.append(near);
})().catch(error => {
  // The title, the summary and the links to read the chapter are in the page already.
  console.warn('chapter.js:', error.message);
});

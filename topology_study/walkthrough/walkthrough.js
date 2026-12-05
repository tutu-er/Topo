const sidebar = document.querySelector('.sidebar');
const menu = document.querySelector('.menu-toggle');
const compact = window.matchMedia('(max-width: 850px)');
const links = new Map(Array.from(sidebar.querySelectorAll('a[href^="#"]'), link =>
  [link.hash.slice(1), link]));
// Hashes from link.hash use URL encoding for non-ASCII headings.
const sections = Array.from(document.querySelectorAll('main [id]'))
  .map(element => ({element, link: links.get(encodeURIComponent(element.id))}))
  .filter(section => section.link);
let active;

function mark(link) {
  if (!link || active === link) return;
  if (active) active.removeAttribute('aria-current');
  link.setAttribute('aria-current', 'location');
  active = link;
}

function toggleMenu(open) {
  sidebar.classList.toggle('open', open);
  menu.setAttribute('aria-expanded', String(open));
}

function followHash() {
  const link = links.get(location.hash.slice(1));
  if (!link) return;
  const file = link.closest('details');
  if (file) file.open = true;
  mark(link);
}

// Positions stay in document order. A binary search tracks the current section
// without measuring every function card when the reader scrolls.
function trackSection() {
  const top = document.querySelector('.mast').getBoundingClientRect().bottom + 32;
  let left = 0, right = sections.length;
  while (left < right) {
    const middle = (left + right) >>> 1;
    if (sections[middle].element.getBoundingClientRect().top <= top) left = middle + 1;
    else right = middle;
  }
  if (sections.length) mark(sections[Math.max(0, left - 1)].link);
}

document.documentElement.classList.add('js');
menu.addEventListener('click', () => toggleMenu(!sidebar.classList.contains('open')));
document.addEventListener('click', event => {
  if (event.target.closest('.sidebar a') || !event.target.closest('.sidebar, .menu-toggle')) {
    toggleMenu(false);
  }
});
document.addEventListener('keydown', event => {
  if (event.key === 'Escape' && sidebar.classList.contains('open')) {
    toggleMenu(false);
    menu.focus();
  }
});
compact.addEventListener('change', () => toggleMenu(false));
window.addEventListener('hashchange', followHash);
let frame;
window.addEventListener('scroll', () => {
  if (!frame) frame = requestAnimationFrame(() => { frame = 0; trackSection(); });
}, {passive: true});
if (location.hash) followHash();
else trackSection();

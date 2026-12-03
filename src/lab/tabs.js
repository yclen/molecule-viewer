// The three app tabs: the molecule viewer and two lab pages. The address's #hash picks one, so a link can open
// straight onto a tab. In this public version the two lab pages (the TTA pulse experiment and intensity sweep)
// are locked: they simulate a molecule from unpublished work, so only a placeholder is shown.

import './lab.css';

const PAGES = { viewer: 'Molecule Viewer', pulse: 'Pulse experiment', sweep: 'Intensity sweep' };
const LOCKED = {
  pulse: 'Flashes TTA upconversion molecules with laser pulses and builds up the photon-arrival histogram, from an exact master-equation simulation.',
  sweep: 'Runs photons per molecule and upconversion quantum yield against laser power, including the slope-2-to-1 bend of TTA.',
};

function lockedPanel(page) {
  return `<div class="locked-page">
    <div class="lock">🔒</div>
    <h2>${PAGES[page]}</h2>
    <p>${LOCKED[page]}</p>
    <p class="muted">This tool runs on a molecule from unpublished work, so it's locked in the public version.
      The <a href="#viewer">Molecule Viewer</a> and its simulations are open.</p>
  </div>`;
}

function show(page, onChange) {
  if (!(page in PAGES)) page = 'viewer';
  document.body.dataset.page = page;
  document.title = page === 'viewer' ? 'Molecule Viewer' : `${PAGES[page]} · Molecule Viewer`;
  for (const a of document.querySelectorAll('#apptabs a[data-page]')) {
    if (a.dataset.page === page) a.setAttribute('aria-current', 'page');
    else a.removeAttribute('aria-current');
  }
  for (const name of ['pulse', 'sweep']) {
    const root = document.getElementById(`page-${name}`);
    root.hidden = name !== page;
    if (name === page && !root.dataset.ready) {
      root.innerHTML = lockedPanel(name);
      root.dataset.ready = '1';
    }
  }
  onChange(page);
}

export function initTabs(onChange) {
  const current = () => location.hash.slice(1);
  window.addEventListener('hashchange', () => show(current(), onChange));
  show(current(), onChange);
}

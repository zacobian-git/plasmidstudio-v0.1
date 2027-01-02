/* PlasmidStudio -- local viewer client.
 *
 * Plain ES modules-free JavaScript, no build step: the point of this shell
 * is that it runs from a file the installer copies, with nothing to compile.
 *
 * All analysis happens on the Python side. This file only renders what the
 * engine returns and sends back which enzymes are ticked -- deliberately,
 * so there is one implementation of the biology, not two that drift.
 */

'use strict';

const state = {
  key: null,            // which open molecule this is, as the server numbers them
  record: null,
  scrollTo: null,       // where to put the sequence view when next drawn
  enzymes: [],          // catalogue from /api/enzymes
  selected: new Set(),  // enzyme names currently ticked
  counts: {},           // enzyme name -> number of sites in this record
  view: 'circular',
  selectedFeature: null,
  /* What the selection is OF, when it came from clicking something:
     {from, to} where each is {at, name, kind}. A span dragged out in
     the sequence has neither, which is why they are kept apart from
     the selection itself rather than guessed back out of it. */
  measure: null,
  panels: { left: true, right: true },
  rotation: 0,          // degrees; a property of the view, not the molecule
  zoom: 1,              // magnification of the circular map
  window: null,         // stretch the linear map shows; null is all of it
  mapMetrics: null,     // last circular map's geometry, for the unroll
  canUndo: false,       // the server holds the history; this mirrors it
  buyableOnly: false,   // kept: the old toggle is now a set, below
  // Which enzymes the list offers at all. Not which are ticked: that
  // is state.selected, and the chips under the dropdown do it.
  enzymeSet: 'all',
  // How often every enzyme in the table cuts the open molecule, which
  // the sets about cutting need and nothing else does. Scanned once
  // per molecule, on demand, and thrown away when the molecule or the
  // host strain changes -- methylation changes the answer.
  allCounts: null,
  allCountsFor: null,
  // Where the DNA came from. It decides which recognition sites are
  // methylated, and a methylated site is not a cut -- so it changes the
  // map, the unique-cutter list and the gel, not just a note somewhere.
  dnaSource: null,
  dnaSources: [],
  // Predicted reading frames. Off until asked for: they are inferences,
  // and a map that shows them by default teaches people to read a guess
  // as an annotation.
  showOrfs: false,
  orfConfidence: 'medium',
  liveCounts: {},       // enzyme -> sites that really cut, after methylation
  methylation: null,    // last summary from /api/sites
  // The selected span, 0-based half-open, or null.  start > end means it
  // crosses the origin, the same convention the engine uses, so a span
  // taken from a wrapping feature can be handed to /api/edit unchanged.
  // start === end is a caret: a position with no width.
  selection: null,
};

// Typed bases are buffered while an edit is in flight and sent as one
// insert when it returns.  That keeps a typed run to one request and one
// undo step, and -- unlike rendering the keystrokes optimistically -- it
// never shows a base the server has not accepted.
const typing = { pending: '', caret: null };

const $ = (id) => document.getElementById(id);

//: Bases per group in the sequence view.  The hit test depends on it.
const SEQ_GROUP = 10;
// Width of the line-number gutter plus the gap after it, in px. Shared
// with the CSS, which sets .seq-num's min-width and the row's gap, and
// with .seq-ann's left margin -- three places that have to agree or the
// annotations sit beside their bases instead of over them.
const SEQ_GUTTER = 74;

/* ── held back from this release ──────────────────────────────── */

/* Built, and not offered yet. Each is shown in its menu as "soon", and no
 * other way in -- an address, the jump list, a key -- opens it either.
 * To release one, take its entry out of here, and the matching .held
 * passages in the guide with it. */
const HELD_BACK = {
  menu: ['#open-pd', '#open-cc', '#open-mut', '#btn-traces',
    '.menu-list button[data-tool="assembly"]',
    '.menu-list button[data-tool="edit"]'],
  windows: ['pd', 'cc'],
  tools: ['primers', 'inspect', 'mutagenesis', 'assembly', 'edit', 'clone'],
  // Typing, pasting and deleting bases in the Sequence view.
  typing: true,
};

function holdBack() {
  for (const item of document.querySelectorAll(HELD_BACK.menu.join(','))) {
    item.disabled = true;
    item.classList.remove('checkable');
    item.classList.add('soon');
    item.setAttribute('role', 'menuitem');
    item.title = 'Coming in a later release.';
    const tag = document.createElement('span');
    tag.className = 'soon-tag';
    tag.textContent = 'soon';
    item.append(tag);
  }
}

holdBack();

/* ── helpers ──────────────────────────────────────────────────── */

const bp = (n) => n.toLocaleString('en-US');

function toast(message) {
  if (!message) return;        // a reply for a tab that was left
  const el = $('toast');
  el.textContent = message;
  el.hidden = false;
  clearTimeout(toast._timer);
  toast._timer = setTimeout(() => { el.hidden = true; }, 4200);
}

/* Every request says which molecule it is about. The server also has an
 * "active" one, but that can change while a request is on its way -- or
 * from another window -- and an edit must never land on the wrong plasmid. */
function scoped(url) {
  if (state.key === null) return url;
  return `${url}${url.includes('?') ? '&' : '?'}mol=${state.key}`;
}

/* A reply about a molecule whose tab is no longer in front has nowhere to
 * go: drawn, it would be one plasmid's primers under another's name. It is
 * dropped by throwing, so that callers still tidy up after themselves, with
 * an empty message, which toast() and warnBlock() take as nothing to say.
 * These routes are about no tab in particular and are always let through. */
const ANY_TAB = /^\/api\/(molecules|enzymes|workbench|cloning|doubledigest|inserttypes|closeone|library)\b/;

async function requestJSON(url, options) {
  const asked = state.key;
  const response = await fetch(scoped(url), options);
  const data = await response.json().catch(() => ({ error: 'bad response' }));
  if (asked !== state.key && !ANY_TAB.test(url)) throw new Error('');
  if (!response.ok) throw new Error(data.error || response.statusText);
  return data;
}

const getJSON = (url) => requestJSON(url);

const postJSON = (url, payload) => requestJSON(url, {
  method: 'POST',
  headers: { 'Content-Type': 'application/json' },
  body: JSON.stringify(payload),
});

function enzymeQuery() {
  const parts = [...state.selected].map(
    (n) => `enzymes=${encodeURIComponent(n)}`);
  // Carried on the same query every consumer already builds, so the map,
  // the site list and the gel cannot disagree about which sites are real.
  // Endpoints that do not read it ignore it.
  if (state.dnaSource) parts.push(`dna=${encodeURIComponent(state.dnaSource)}`);
  return parts.join('&');
}

/* ── enzyme panel ─────────────────────────────────────────────── */

async function loadEnzymes() {
  const data = await getJSON('/api/enzymes');
  state.enzymes = data.enzymes;
  state.selected = new Set(data.default_selection);
  // Say where they came from. "652 in table" with no provenance invites
  // the question the README exists to answer.
  $('enzyme-count').textContent = data.expanded_source
    ? `${data.total} in table · ${data.curated_total} curated`
    : `${data.total} in table`;
  $('enzyme-count').title = data.expanded_source
    ? `${data.curated_total} curated and checked by hand; the rest generated `
      + `from ${data.expanded_source}`
    : data.validated_against;
  // Now the catalogue is here, the sets have something to count.
  labelEnzymeSets();

  // The README is explicit that an unverified cut position must not be
  // hidden: a wrong one yields a map that looks right and a ligation that
  // fails. Now that the table is checked, report the provenance instead --
  // a flag with no reference behind it is worth little.
  const banner = $('banner');
  if (data.unverified_count > 0) {
    banner.className = 'banner';
    banner.innerHTML =
      `<strong>${data.unverified_count} of ${data.total} enzymes are not yet ` +
      `checked against REBASE.</strong> Cut positions are hand-curated and may ` +
      `be wrong. Run <code>tools/validate_enzymes.py</code> before planning real cloning.`;
  } else if (data.expanded_source) {
    // Two different claims, and running them together would overstate one
    // of them. The curated entries were typed by a person and then checked
    // against REBASE. The generated ones were read out of REBASE by a
    // parser: no transcription step to get wrong, but no human review and
    // no methylation data either. Say which is which -- but in one line,
    // with the rest on hover and in About. Provenance earns a sentence at
    // the top of the window, not a paragraph above every map.
    banner.className = 'banner ok';
    banner.innerHTML =
      `<strong>${data.curated_total}</strong> enzymes checked against ` +
      `<strong>${data.validated_against}</strong>, ` +
      `<strong>${data.total - data.curated_total}</strong> read from it ` +
      `and not reviewed by hand.`;
    banner.title =
      `${data.curated_total} entries were typed by hand and then verified `
      + `against ${data.validated_against}. The other `
      + `${data.total - data.curated_total} were read straight out of `
      + `${data.expanded_source} by tools/build_enzyme_table.py: no `
      + `transcription step to get wrong, but no human review, and no `
      + `methylation sensitivity -- that is recorded for the curated set only.`;
  } else {
    banner.className = 'banner ok';
    banner.innerHTML =
      `All ${data.total} cut positions checked against ` +
      `<strong>${data.validated_against}</strong>. ` +
      `Re-run <code>tools/validate_enzymes.py</code> against a newer release ` +
      `before work that matters.`;
  }
  if (!banner.querySelector('.banner-close')) {
    const close = document.createElement('button');
    close.className = 'banner-close';
    close.type = 'button';
    close.setAttribute('aria-label', 'Hide this note');
    close.textContent = '\u00d7';
    close.addEventListener('click', hideBanner);
    banner.append(close);
  }
  banner.hidden = false;
  banner.classList.remove('going');
  $('layout').classList.add('has-banner');
  /* The reassuring version goes by itself; the warning does not.
     "These cut positions have not been checked" is the one thing on
     this screen that must still be there when you come back to it --
     a map drawn from a wrong cut looks right and the ligation is
     what fails. Provenance you have read once is just furniture. */
  if (data.unverified_count === 0) retireBanner();

  renderEnzymes();
}

/* ── the provenance note at the top ───────────────────────────────
 *
 * It says where the cut positions came from, which is worth saying
 * once. Said on every screen for the rest of the session it is a
 * strip of furniture across the top of the window, and the reader
 * stops seeing it -- including on the day it says something else.
 */
const BANNER_SHOWN = 10000;     // ms
const BANNER_FADE = 400;        // ms, matching the CSS transition
let bannerTimer = null;

function hideBanner() {
  clearTimeout(bannerTimer);
  bannerTimer = null;
  const banner = $('banner');
  banner.hidden = true;
  banner.classList.remove('going');
  $('layout').classList.remove('has-banner');
}

/* Ten seconds of being ON SCREEN, which is not the same as ten
   seconds since the catalogue loaded. The note is hidden while
   nothing is open -- see body.no-record -- and the catalogue loads
   long before anybody has opened a molecule, so a clock started
   then would run out behind the start screen and the note would
   never be read at all. */
let bannerArmed = false;

function bannerShowing() {
  const banner = $('banner');
  return !banner.hidden && !document.body.classList.contains('no-record');
}

function startBannerClock() {
  if (!bannerArmed || !bannerShowing()) return;
  clearTimeout(bannerTimer);
  bannerTimer = setTimeout(() => {
    // Faded rather than cut: the row above the map closing up
    // without warning reads as the page having jumped.
    $('banner').classList.add('going');
    bannerTimer = setTimeout(hideBanner, BANNER_FADE);
  }, BANNER_SHOWN);
}

/** Let it go after ten seconds on screen, unless you are reading it. */
function retireBanner() {
  const banner = $('banner');
  clearTimeout(bannerTimer);
  if (!bannerArmed) {
    // A note that vanishes mid-sentence is worse than one that
    // stays, so the clock stops while the pointer is on it and
    // starts again when it leaves.
    banner.addEventListener('mouseenter', () => {
      clearTimeout(bannerTimer);
      banner.classList.remove('going');
    });
    banner.addEventListener('mouseleave', startBannerClock);
  }
  bannerArmed = true;
  startBannerClock();
}

/* ── which enzymes the list offers ────────────────────────────────
 *
 * Two kinds of set. Some are facts about the enzyme -- who sells it,
 * what type it is -- and are answerable from the catalogue the moment
 * it loads. The rest are facts about the open molecule, and need a
 * count of how often each of the 652 cuts it, which costs a scan.
 * They are marked `needsCounts` so the scan happens when one is asked
 * for and not before.
 */
const ENZYME_SETS = {
  all: { label: 'All enzymes', keep: () => true },

  commercial: {
    label: 'All Commercial',
    // A name you cannot order is still worth having in the table -- it
    // is how you recognise a site in someone else's map -- but it is
    // not worth scrolling past when choosing what to cut with.
    keep: (e) => e.available,
  },
  nonredundant: {
    label: 'Nonredundant Commercial',
    keep: (e) => e.nonredundant,
    note: 'One name per distinct behaviour: isoschizomers such as BsmBI '
      + 'and Esp3I are the same reagent under two labels.',
  },
  neb: {
    label: 'New England Biolabs',
    keep: (e) => e.suppliers.includes('New England Biolabs'),
  },
  thermo: {
    label: 'Thermo Fisher (Fermentas)',
    keep: (e) => e.suppliers.includes('Thermo Fisher Scientific'),
  },

  unique: {
    label: 'Unique Cutters',
    needsCounts: true,
    keep: (e, cuts) => cuts === 1,
  },
  'unique-dual': {
    label: 'Unique & Dual Cutters',
    needsCounts: true,
    keep: (e, cuts) => cuts === 1 || cuts === 2,
  },
  'six-plus': {
    label: '6+ Cutters',
    needsCounts: true,
    // Six or more bases recognised, and it has to cut here: a long
    // site that is absent is not a cutter of this molecule.
    keep: (e, cuts) => e.site.length >= 6 && cuts > 0,
  },
  'unique-six': {
    label: 'Unique 6+ Cutters',
    needsCounts: true,
    keep: (e, cuts) => e.site.length >= 6 && cuts === 1,
    note: 'The usual place to cut a plasmid once: a six-base site is '
      + 'rare enough to be unique and long enough to clone into.',
  },

  'type-iis': {
    label: 'Type IIS Enzymes',
    keep: (e) => e.type_iis,
    note: 'They cut outside the site they recognise, which is what '
      + 'lets the overhang be anything you like.',
  },
  'golden-gate': {
    label: 'Golden Gate Enzymes',
    keep: (e) => e.golden_gate,
    note: 'The Type IIS enzymes kits and published standards actually '
      + 'assemble with, not all 107 in the table.',
  },
  nicking: {
    label: 'Nicking Endonucleases',
    keep: (e) => e.nicking,
    note: 'They cut one strand, not both. This table holds none today '
      + '-- the set is here so that one would be recognised rather '
      + 'than listed as an ordinary cutter.',
  },
};

/** How often this enzyme cuts the open molecule, or undefined. */
function cutsHere(name) {
  if (state.allCounts) return state.allCounts[name] || 0;
  const live = state.liveCounts[name];
  return live !== undefined ? live : state.counts[name];
}

/** Whether the chosen set lets this enzyme through. */
function inEnzymeSet(enzyme) {
  const set = ENZYME_SETS[state.enzymeSet] || ENZYME_SETS.all;
  if (set.needsCounts && !state.allCounts) return true;
  return set.keep(enzyme, cutsHere(enzyme.name) || 0);
}

function renderEnzymes() {
  const filter = $('enzyme-filter').value.trim().toLowerCase();
  const list = $('enzyme-list');
  list.innerHTML = '';

  // Ticked first. Alphabetical, the table runs AarI, AatII, Aba1056II,
  // Aba13301I -- names nobody has asked for -- for sixteen thousand
  // pixels, and the two dozen enzymes actually on the map are scattered
  // down the whole of it. What you have chosen is what you came to
  // look at, so it goes at the top, and the rest follows.
  const shown = state.enzymes.filter(e =>
    (!filter || e.name.toLowerCase().includes(filter)
     || e.site.toLowerCase().includes(filter))
    // Whatever the set, an enzyme you have ticked stays on the list:
    // hiding it would leave a selection you cannot see or undo.
    && (state.selected.has(e.name) || inEnzymeSet(e)));
  const picked = shown.filter(e => state.selected.has(e.name));
  const rest = shown.filter(e => !state.selected.has(e.name));

  const heading = (text) => {
    const li = document.createElement('li');
    li.className = 'enzyme-group';
    li.textContent = text;
    list.append(li);
  };

  for (const [group, enzymes] of [['chosen', picked], ['rest', rest]]) {
    if (!enzymes.length) continue;
    if (picked.length && rest.length) {
      heading(group === 'chosen'
        ? `On the map — ${picked.length}`
        : `Everything else — ${rest.length}`);
    }
    for (const enzyme of enzymes) {

      const count = state.counts[enzyme.name];
      const li = document.createElement('li');
      li.dataset.enzyme = enzyme.name;
      const label = document.createElement('label');
      label.className = 'enzyme-row';
      // Double-click opens the details; a plain click still ticks the box,
      // so the gesture adds a way in without taking one away.
      label.title = `Double-click for ${enzyme.name} in detail`;

      const box = document.createElement('input');
      box.type = 'checkbox';
      box.checked = state.selected.has(enzyme.name);
      box.addEventListener('change', () => {
        if (box.checked) state.selected.add(enzyme.name);
        else state.selected.delete(enzyme.name);
        saveUiState();
        refreshAnalysis();
      });

      const name = document.createElement('span');
      name.className = 'nm';
      name.textContent = enzyme.name;
      if (!enzyme.available) {
        name.classList.add('unsold');
        label.title = `${enzyme.name} is not sold by any supplier REBASE `
          + 'lists. Double-click for the detail.';
      }

      label.append(box, name);

      if (count !== undefined && count > 0) {
        // The count is sequence matches; what matters is cuts. An enzyme
        // with one match that host methylation blocks is not a unique
        // cutter, and a badge reading "unique" there is the exact mistake
        // this is here to stop.
        const live = state.liveCounts[enzyme.name];
        const badge = document.createElement('span');
        badge.className = 'count';
        if (live === 0) {
          badge.classList.add('blocked');
          badge.textContent = count === 1 ? 'methylated' : `${count}× methylated`;
          label.title = `${enzyme.name} matches ${count} time`
            + `${count === 1 ? '' : 's'} here, but host methylation blocks `
            + 'every one. Double-click for the detail.';
        } else if (live !== undefined && live < count) {
          badge.textContent = live === 1 ? 'unique' : `${live}×`;
          badge.classList.add('partly-blocked');
          badge.title = `${count} matches, ${count - live} blocked by `
            + 'methylation';
        } else {
          badge.textContent = count === 1 ? 'unique' : `${count}×`;
        }
        label.append(badge);
      }

      const site = document.createElement('span');
      site.className = 'site';
      site.textContent = enzyme.site;
      label.append(site);

      li.append(label);
      list.append(li);
    }
  }
}

function applyPreset(preset) {
  if (preset === 'none') {
    state.selected.clear();
  } else if (preset === 'common') {
    getJSON('/api/enzymes').then((d) => {
      state.selected = new Set(d.default_selection);
      renderEnzymes();
      saveUiState();
      refreshAnalysis();
    });
    return;
  } else if (preset === 'unique') {
    // Keep only those cutting exactly once in this record. Note this works
    // on the counts we have, which are for the SELECTED enzymes -- so it
    // narrows a selection and cannot discover anything outside it. That is
    // what 'unique-all' is for.
    state.selected = new Set(
      Object.entries(state.counts).filter(([, c]) => c === 1).map(([n]) => n),
    );
  } else if (preset === 'unique-all') {
    // Ask the server to scan the whole table. On the demo plasmid this is
    // the difference between 13 single cutters and 91 -- between "no unique
    // site in my insert region" and a list of options. It costs a round
    // trip and ~80 ms of server time, so it is a button rather than the
    // default.
    const chip = $('chip-unique-all');
    const was = chip.textContent;
    chip.textContent = 'Scanning…';
    chip.disabled = true;
    getJSON('/api/sites?enzymes=*')
      .then((d) => {
        state.selected = new Set(d.unique.map((s) => s.name));
        toast(`${d.unique.length} enzymes cut this molecule exactly once.`);
        renderEnzymes();
        saveUiState();
        refreshAnalysis();
      })
      .catch((err) => toast(err.message))
      .finally(() => { chip.textContent = was; chip.disabled = false; });
    return;
  }
  renderEnzymes();
  saveUiState();
  refreshAnalysis();
}

/* ── record loading ───────────────────────────────────────────── */

function adoptRecord(record) {
  state.record = record;
  state.selectedFeature = null;
  // Whatever route got us here -- file, paste, demo, or a reload that
  // found the server still holding one -- the start screen is done.
  if (typeof hideStart === 'function') hideStart();
  $('record-title').textContent =
    `${record.name} · ${bp(record.length)} bp · ${record.circular ? 'circular' : 'linear'}`;
  $('primer-end').value = Math.min(500, record.length);
  $('primer-start').max = record.length;
  $('primer-end').max = record.length;
  $('primer-results').innerHTML = '';
  state.primerDesign = null;
  // ORFs belong to the molecule that was open, not to this one.
  $('orf-results').innerHTML = '<p class="muted">Not searched yet.</p>';
  state.orfQuery = null;
  $('edit-start').max = record.length;
  $('edit-end').max = record.length;
  $('mut-start').max = record.length;
  $('mut-end').max = record.length;
  $('mut-results').innerHTML = '';
  if (state.selection) {
    // Keep a caret across an edit, but never across a new molecule.
    const n = record.length;
    state.selection = {
      start: Math.min(state.selection.start, n),
      end: Math.min(state.selection.end, n),
    };
  }
  renderSummary();
  renderFeatureList();
  renderTabs();
  syncMenuState();
  refreshAnalysis();
}

// A .dna file is binary, so the bytes go up untouched rather than through
// file.text(), which would replace every byte that is not valid UTF-8 with
// U+FFFD and hand the server a corrupted file to guess at.  btoa needs a
// binary string and the argument list has a length limit, hence the chunking.
function toBase64(bytes) {
  const CHUNK = 0x8000;
  let binary = '';
  for (let i = 0; i < bytes.length; i += CHUNK) {
    binary += String.fromCharCode.apply(null, bytes.subarray(i, i + CHUNK));
  }
  return btoa(binary);
}

/** Open each file in a tab of its own; the last one ends up in front. */
async function openFiles(files) {
  for (const file of files) {
    await openInTab(async () => postJSON('/api/open', {
      data: toBase64(new Uint8Array(await file.arrayBuffer())),
      name: file.name,
    }));
  }
}

/* ── tabs ─────────────────────────────────────────────────────── */

/* The server holds the molecules, each with its own undo history. What is
 * kept here is how each one was being looked at, so that coming back to a
 * tab is coming back to where you were. The ticked enzymes are deliberately
 * not part of that: the same digest across several plasmids is most of the
 * reason to have them open together. */
const tabViews = new Map();           // molecule key -> how it was left

function leaveTab() {
  if (state.key === null) return;
  tabViews.set(state.key, {
    view: state.view,
    rotation: state.rotation,
    zoom: state.zoom,
    window: state.window,
    selection: state.selection,
    selectedFeature: state.selectedFeature,
    editLog: [...editLog],
    scroll: $('sequence-holder').scrollTop,
  });
}

/** Put a molecule the server has just handed over in front. */
function enterTab(record, fallback = {}) {
  // A different molecule, or the same one after an edit: the count of
  // how often each enzyme cuts it is no longer about this sequence.
  state.allCounts = null;
  const was = tabViews.get(record.key)
    || { view: state.view, rotation: 0, zoom: 1, window: null, selection: null,
      selectedFeature: null, editLog: [], scroll: 0, ...fallback };
  state.key = record.key;             // from here, replies for others are late
  state.canUndo = record.can_undo;
  state.view = was.view;
  state.rotation = was.rotation;
  state.zoom = was.zoom;
  state.window = was.window;
  state.selection = was.selection;
  state.scrollTo = was.scroll;
  editLog.splice(0, editLog.length, ...was.editLog);
  renderEditWarnings();
  // Results of tools that adoptRecord does not clear itself, because an
  // edit to the same molecule leaves them standing.
  $('assembly-results').innerHTML = '<p class="muted">Not assembled yet.</p>';
  markView();
  adoptRecord(record);
  state.selectedFeature = was.selectedFeature;
  markSelectedFeature();
  pushSelectionToForms();
  renderSelectionReadout();
  syncMenuState();
  saveUiState();
}

/* Opening and switching go through the edit queue, behind anything typed
 * but not yet accepted, so an edit is finished before its tab is left. */
function openInTab(fetchRecord, fallback) {
  flushTyping();
  return queueStep(async () => {
    try {
      const record = await fetchRecord();
      leaveTab();
      enterTab(record, fallback);
      return record;
    } catch (err) {
      toast(err.message);
      return null;
    }
  });
}

/* ═══════════════════════════════════════════════════════════════════
   Keeping what a window worked out
   ═══════════════════════════════════════════════════════════════════

   Every tool window is fixed over the whole page, the menu bar
   included, so while one was open the File menu could not be reached
   and nothing any of them produced could be kept. Three different
   things were missing, and they stay three different things here:

     the molecule the window is about  -- Export GenBank / FASTA
     the result it worked out          -- Save this result as text
     a result that is itself a molecule -- Open as a new molecule

   The first two are on the window's own Save menu. The third is not:
   it belongs beside the fragment or the band it opens, because which
   one is meant is a choice made there and nowhere else. */

/** Read a route that answers with a file's worth of text. */
async function fetchText(route) {
  const response = await fetch(route);
  const text = await response.text();
  if (!response.ok) {
    let message = response.statusText;
    try { message = JSON.parse(text).error || message; } catch (err) { /* text */ }
    throw new Error(message || 'could not read it');
  }
  return text;
}

/** Write one molecule out, by key. The local server renders it, so
    the file never leaves this machine. */
async function exportMolecule(key, name, extension) {
  const route = extension === 'gb'
    ? '/api/export/genbank' : '/api/export/fasta';
  const mol = (key === null || key === undefined || key === '')
    ? '' : `?mol=${encodeURIComponent(key)}`;
  const called = name || 'sequence';
  if (bridge()) {
    try {
      /* GenBank holds the whole record, so writing one is the save
         this app has and has to be reported back as such. FASTA keeps
         the bases and drops every annotation, so it leaves the
         molecule exactly as unsaved as it was. */
      const saved = extension === 'gb'
        ? await saveGenbankHere(key === '' ? null : key ?? null, called)
        : await saveThroughDialog(called, await fetchText(route + mol),
                                  extension);
      if (saved) toast(`Saved ${saved}.`);
    } catch (err) {
      toast(`Could not save: ${err.message}`);
    }
    return;
  }
  const a = document.createElement('a');
  a.href = route + mol;
  a.download = `${called}.${extension}`;
  a.click();
}

/** Write a report out. Nothing is marked saved and no tab changes: a
    report is about a molecule, not a copy of one, and calling it a
    save would make an edited molecule look written to disk. */
async function saveFetched(route, name, extension, mime) {
  try {
    const text = await fetchText(route);
    if (bridge()) {
      const saved = await saveThroughDialog(name, text, extension);
      if (saved) toast(`Saved ${saved}.`);
      return;
    }
    const link = document.createElement('a');
    link.href = URL.createObjectURL(new Blob([text], { type: mime }));
    link.download = `${name}.${extension}`;
    link.click();
    URL.revokeObjectURL(link.href);
    toast(`Saved ${link.download} to your downloads.`);
  } catch (err) {
    toast(`Could not save: ${err.message}`);
  }
}

const saveReport = (route, name) =>
  saveFetched(route, name, 'txt', 'text/plain;charset=utf-8');

// Fragments and products, as a file of their own.  Same path as the
// report: the window asks the server for the text and hands it to
// whichever save the shell has.
const saveFasta = (route, name) =>
  saveFetched(route, name, 'fasta', 'text/plain;charset=utf-8');

/** Which molecule the open window is working on: its own picker where
    it has one, and the tab in front otherwise. The bar names it in
    ws-sub right beside the menu, so the entries do not have to. */
function wsMolecule() {
  const picker = { dd: 'ws-molecule', pcr: 'pcr-molecule',
                   pd: 'pd-molecule', cc: 'cc-molecule' }[openWorkspaceName];
  const select = picker ? $(picker) : null;
  if (select && select.value) {
    const known = workspaceMolecules.get(String(select.value));
    if (known) return { key: select.value, name: known.name };
  }
  if (state.record) return { key: state.key, name: state.record.name };
  return null;
}

/** The report the open window can write, or null. Built from the same
    query the window drew itself from, so the file says what was on
    the screen. */
function wsReport() {
  if (openWorkspaceName === 'dd') {
    const names = workbenchEnzymes();
    const chosen = wsMolecule();
    if (!workbenchData || !names.length || !chosen) return null;
    return {
      name: `${chosen.name} ${names.join(' + ')} digest`,
      route: `/api/digest/report?key=${encodeURIComponent(chosen.key)}`
        + names.map(n => `&enzymes=${encodeURIComponent(n)}`).join('')
        + (state.dnaSource
           ? `&dna=${encodeURIComponent(state.dnaSource)}` : ''),
    };
  }
  if (openWorkspaceName === 'pcr') {
    const forward = pcrOligo('pcr-fwd'), reverse = pcrOligo('pcr-rev');
    const chosen = wsMolecule();
    if (!pcrData || !forward || !reverse || !chosen) return null;
    return {
      name: `${chosen.name} PCR`,
      route: `/api/pcr/report?forward=${encodeURIComponent(forward)}`
        + `&reverse=${encodeURIComponent(reverse)}`
        + `&key=${encodeURIComponent(chosen.key)}`
        + `&fname=${encodeURIComponent(pcrName('fwd'))}`
        + `&rname=${encodeURIComponent(pcrName('rev'))}`
        + `&${conditionsQuery()}`,
    };
  }
  if (openWorkspaceName === 'rc' && RC.product) {
    return {
      name: `${RC.lastProduct && RC.lastProduct.name
        ? RC.lastProduct.name : 'cloning'} protocol`,
      route: RC.product.replace('/api/cloning?', '/api/cloning/report?'),
    };
  }
  return null;
}

/** Enable only what the window in front can actually save. */
/* Which piece.  A digest makes several and only the person looking
   at them knows which one they came for; the window used to answer
   that question by handing over the uncut molecule.  Resolves to the
   chosen index, or null if they backed out. */
function pickPiece(title, sub, items, okLabel = 'Done') {
  const dialog = $('piece-dialog');
  if (!dialog || !items.length) return Promise.resolve(null);
  $('pk-title').textContent = title;
  $('pk-sub').textContent = sub || '';
  $('pk-ok').textContent = okLabel;

  const list = $('pk-list');
  list.innerHTML = '';
  items.forEach((item, index) => {
    const row = document.createElement('label');
    row.className = 'pk-row';
    const radio = document.createElement('input');
    radio.type = 'radio';
    radio.name = 'pk-piece';
    radio.value = String(index);
    if (!index) radio.checked = true;
    const body = document.createElement('div');
    const head = document.createElement('p');
    head.className = 'pk-head';
    head.textContent = item.head;
    body.append(head);
    if (item.note) {
      const note = document.createElement('p');
      note.className = 'muted small';
      note.textContent = item.note;
      body.append(note);
    }
    row.append(radio, body);
    list.append(row);
  });

  return new Promise((resolve) => {
    const chosen = () => {
      const on = list.querySelector('input:checked');
      return on ? Number(on.value) : null;
    };
    const ok = () => { dialog.close(String(chosen())); };
    const no = () => { dialog.close(''); };
    $('pk-ok').addEventListener('click', ok);
    $('pk-cancel').addEventListener('click', no);
    dialog.addEventListener('close', () => {
      $('pk-ok').removeEventListener('click', ok);
      $('pk-cancel').removeEventListener('click', no);
      // Escape closes with no value, and that means they did not
      // choose: nothing is saved and nothing is opened.
      const value = dialog.returnValue;
      resolve(value === '' || value === 'null' ? null : Number(value));
    }, { once: true });
    dialog.returnValue = '';
    dialog.showModal();
  });
}

/* The pieces the open window is offering, as rows for that dialog,
   with what it takes to ask the server for any one of them. */
function wsPieceList() {
  const chosen = openWorkspaceName ? wsMolecule() : null;
  if (!chosen) return null;
  if (openWorkspaceName === 'dd') {
    const names = workbenchEnzymes();
    const pieces = (workbenchData && workbenchData.fragments) || [];
    if (!names.length || !pieces.length) return null;
    return {
      what: 'fragment',
      items: pieces.map((f) => ({
        head: `${f.length.toLocaleString()} bp`,
        note: [f.left_enzyme || 'end', f.right_enzyme || 'end'].join(' … '),
      })),
      route: (i) => `/api/digest/piece.gb?key=${encodeURIComponent(chosen.key)}`
        + `&piece=${i}`
        + names.map((n) => `&enzymes=${encodeURIComponent(n)}`).join('')
        + (state.dnaSource
           ? `&dna=${encodeURIComponent(state.dnaSource)}` : ''),
      open: (i) => `/api/digest/save?key=${encodeURIComponent(chosen.key)}`
        + `&piece=${i}`
        + names.map((n) => `&enzymes=${encodeURIComponent(n)}`).join('')
        + (state.dnaSource
           ? `&dna=${encodeURIComponent(state.dnaSource)}` : ''),
    };
  }
  if (openWorkspaceName === 'rc') {
    if (!RC.product) return null;
    return {
      what: 'construct',
      items: [{ head: 'the construct', note: '' }],
      route: () => RC.product.replace('/api/cloning?', '/api/cloning/piece.gb?'),
      open: () => RC.product.replace('/api/cloning?', '/api/cloningsave?'),
    };
  }
  if (openWorkspaceName === 'pcr') {
    const forward = pcrOligo('pcr-fwd'), reverse = pcrOligo('pcr-rev');
    const products = (pcrData && pcrData.products) || [];
    if (!forward || !reverse || !products.length) return null;
    const tail = `&forward=${encodeURIComponent(forward)}`
      + `&reverse=${encodeURIComponent(reverse)}`
      + `&key=${encodeURIComponent(chosen.key)}`
      + `&fname=${encodeURIComponent(pcrName('fwd'))}`
      + `&rname=${encodeURIComponent(pcrName('rev'))}`
      // The salt and the oligo concentration decide the annealing
      // temperature printed on the product, so they ride along here
      // as they do on every other call that quotes one.
      + `&${conditionsQuery()}`;
    return {
      what: 'product',
      items: products.map((p) => ({
        head: `${(p.length || 0).toLocaleString()} bp`,
        note: p.start != null ? `${(p.start + 1).toLocaleString()}`
          + `–${(p.end || 0).toLocaleString()}` : '',
      })),
      route: (i) => `/api/pcr/piece.gb?product=${i}${tail}`,
      open: (i) => `/api/pcr/save?product=${i}${tail}`,
    };
  }
  return null;
}

/* Save one of them as a file.  The piece is written straight out:
   asking for a file is not asking for a tab, and going through the
   route that opens one would leave a tab behind every time. */
async function savePiece() {
  const list = wsPieceList();
  if (!list) return;
  const index = list.items.length === 1 ? 0 : await pickPiece(
    `Which ${list.what} do you want to save?`,
    'It is written as a GenBank file, with the features it carries.',
    list.items, 'Save…');
  if (index === null) return;
  try {
    const text = await fetchText(list.route(index));
    const name = (/LOCUS\s+(\S+)/.exec(text) || [])[1] || list.what;
    if (bridge()) {
      const saved = await saveThroughDialog(name, text, 'gb');
      if (saved) toast(`Saved ${saved}.`);
      return;
    }
    const link = document.createElement('a');
    link.href = URL.createObjectURL(
      new Blob([text], { type: 'chemical/seq-na-genbank' }));
    link.download = `${name}.gb`;
    link.click();
    URL.revokeObjectURL(link.href);
    toast(`Saved ${link.download} to your downloads.`);
  } catch (err) {
    toast(`Could not save: ${err.message}`);
  }
}

/* Take the result and leave: the window closes behind you and the
   thing you came for is the tab in front. */
async function finishWithResult() {
  if (openWorkspaceName === 'rc') {
    if (!RC.product) return;
    await rcSave();
    if (!RC.saved) return;
    return closeWorkspace();
  }
  const list = wsPieceList();
  if (!list) return;
  const index = list.items.length === 1 ? 0 : await pickPiece(
    `Which ${list.what} do you want to open?`,
    'It opens as a tab of its own, and this window closes.',
    list.items, 'Done');
  if (index === null) return;
  const opened = await openInTab(() => getJSON(list.open(index)));
  if (!opened) return;
  await refreshWorkspaceMolecules();
  closeWorkspace();
  toast(`${opened.name} is open in a tab of its own.`);
}

// What the window made, as opposed to what it was pointed at.  A
// digest makes fragments and a PCR makes products; the cloning window
// makes one construct, and that already has its own Export on the last
// step, so this stays out of its way.
function wsPieces() {
  const chosen = openWorkspaceName ? wsMolecule() : null;
  if (!chosen) return null;
  if (openWorkspaceName === 'dd') {
    const names = workbenchEnzymes();
    if (!workbenchData || !names.length) return null;
    if (!(workbenchData.fragments || []).length) return null;
    return {
      label: 'Export the fragments (FASTA)…',
      name: `${chosen.name} ${names.join(' + ')} fragments`,
      route: `/api/digest/fragments.fasta?key=${encodeURIComponent(chosen.key)}`
        + names.map(n => `&enzymes=${encodeURIComponent(n)}`).join('')
        + (state.dnaSource
           ? `&dna=${encodeURIComponent(state.dnaSource)}` : ''),
    };
  }
  if (openWorkspaceName === 'pcr') {
    const forward = pcrOligo('pcr-fwd'), reverse = pcrOligo('pcr-rev');
    if (!pcrData || !forward || !reverse) return null;
    if (!(pcrData.products || []).length) return null;
    return {
      label: 'Export the products (FASTA)…',
      name: `${chosen.name} PCR products`,
      route: `/api/pcr/products.fasta?forward=${encodeURIComponent(forward)}`
        + `&reverse=${encodeURIComponent(reverse)}`
        + `&key=${encodeURIComponent(chosen.key)}`
        + `&fname=${encodeURIComponent(pcrName('fwd'))}`
        + `&rname=${encodeURIComponent(pcrName('rev'))}`,
    };
  }
  return null;
}

function syncWorkspaceSave() {
  const chosen = openWorkspaceName ? wsMolecule() : null;
  const report = openWorkspaceName ? wsReport() : null;
  const pieces = wsPieces();
  const list = wsPieceList();
  // The cloning window makes one thing, not a choice of several, so
  // it has a product where the other two have pieces.
  const product = openWorkspaceName === 'rc' ? !!RC.product : !!list;
  for (const [id, on] of [['ws-export', !!chosen],
                          ['ws-export-fasta', !!chosen],
                          ['ws-piece', !!list],
                          ['ws-pieces', !!pieces],
                          ['ws-product', product],
                          ['ws-report', !!report],
                          ['ws-done', product]]) {
    const button = $(id);
    if (button) button.disabled = !on;
  }
  // Each entry says which pieces it means, so nobody has to remember
  // which window they are in to know what the file will hold.
  const button = $('ws-pieces');
  if (button && pieces) button.textContent = pieces.label;
  const one = $('ws-piece');
  if (one && list) {
    one.textContent = list.items.length === 1
      ? `Save the ${list.what} (GenBank)…`
      : `Save one ${list.what} (GenBank)…`;
  }
  const take = $('ws-product');
  if (take) {
    take.textContent = openWorkspaceName === 'rc'
      ? 'Open the construct as a new molecule'
      : `Open ${list ? 'a ' + list.what : 'the result'} as a new molecule`;
  }
}

function wireWorkspaceSave() {
  const act = (id, run) => {
    const button = $(id);
    if (button) button.addEventListener('click', run);
  };
  act('ws-export', () => {
    const chosen = wsMolecule();
    if (chosen) exportMolecule(chosen.key, chosen.name, 'gb');
  });
  act('ws-export-fasta', () => {
    const chosen = wsMolecule();
    if (chosen) exportMolecule(chosen.key, chosen.name, 'fasta');
  });
  act('ws-pieces', () => {
    const pieces = wsPieces();
    if (pieces) saveFasta(pieces.route, pieces.name);
  });
  act('ws-piece', savePiece);
  act('ws-product', finishWithResult);
  act('ws-done', finishWithResult);
  act('ws-report', () => {
    const report = wsReport();
    if (report) saveReport(report.route, report.name);
  });
}

function switchTab(key) {
  if (key === state.key) {
    // The tab is already the current one, but the open or paste screen
    // may be standing in front of it.
    if ($('start-screen').hidden && $('paste-screen').hidden) return null;
    hideStart();
    return renderView();
  }
  return openInTab(() => postJSON('/api/switch', { key }));
}

function closeTab(key) {
  flushTyping();
  return queueStep(async () => {
    try {
      const { molecules } = await getJSON('/api/molecules');
      const at = molecules.findIndex((m) => m.key === key);
      if (at >= 0 && !await settleEdits([molecules[at]])) return;
      // Step off a tab before closing it, so that nothing on screen is
      // ever asking about a molecule that has gone.
      const next = molecules[at + 1] || molecules[at - 1];
      if (key === state.key && next) {
        enterTab(await postJSON('/api/switch', { key: next.key }));
      }
      if (at >= 0) await postJSON('/api/closeone', { key });
      tabViews.delete(key);
      if (key === state.key) showNothingOpen();
      else renderTabs();
    } catch (err) {
      toast(err.message);
    }
  });
}

let tabsTicket = 0;

async function renderTabs() {
  const ticket = ++tabsTicket;
  let molecules;
  try {
    ({ molecules } = await getJSON('/api/molecules'));
  } catch (err) {
    return;                           // the tabs already there still stand
  }
  if (ticket !== tabsTicket) return;
  $('doc-bar').hidden = !molecules.length;
  const bar = $('doc-tabs');
  const focused = bar.contains(document.activeElement);
  bar.innerHTML = '';
  for (const m of molecules) {
    const here = m.key === state.key;
    const tab = document.createElement('div');
    tab.className = here ? 'doc-tab active' : 'doc-tab';
    tab.dataset.key = m.key;
    tab.title = `${m.name} · ${bp(m.length)} bp · `
      + `${m.circular ? 'circular' : 'linear'}${m.source ? `\n${m.source}` : ''}`
      + (m.edited ? '\nEdited' : '');
    const name = document.createElement('button');
    name.type = 'button';
    name.className = 'doc-name';
    name.setAttribute('role', 'tab');
    name.setAttribute('aria-selected', String(here));
    name.textContent = (m.edited ? '• ' : '') + m.name;
    const close = document.createElement('button');
    close.type = 'button';
    close.className = 'doc-close';
    close.setAttribute('aria-label', `Close ${m.name}`);
    close.textContent = '×';
    tab.append(name, close);
    bar.append(tab);
    if (here) {
      tab.scrollIntoView({ block: 'nearest', inline: 'nearest' });
      if (focused) name.focus();
    }
  }
}

function wireTabs() {
  const bar = $('doc-tabs');
  const keyOf = (event) => {
    const tab = event.target.closest('.doc-tab');
    return tab ? Number(tab.dataset.key) : null;
  };
  bar.addEventListener('click', (event) => {
    const key = keyOf(event);
    if (key === null) return;
    if (event.target.closest('.doc-close')) closeTab(key);
    else switchTab(key);
  });
  // Middle click closes, as in a browser; the mousedown is what would
  // otherwise start its autoscroll.
  bar.addEventListener('mousedown', (event) => {
    if (event.button === 1) event.preventDefault();
  });
  bar.addEventListener('auxclick', (event) => {
    const key = keyOf(event);
    if (event.button === 1 && key !== null) closeTab(key);
  });
  $('doc-new').addEventListener('click', showStart);
}

/* ── predicted reading frames on the map ──────────────────────────
 *
 * Six lanes inside the backbone, three frames each way, so that two ORFs
 * sharing a frame can be seen to share it -- which is the question being
 * asked whenever somebody checks an insert is in frame with its tag.
 *
 * Off by default, and drawn in one muted hue rather than in the feature
 * palette. An ORF is a prediction; anything on a map that looks like an
 * annotation gets read as one.
 */

function syncOrfToggle() {
  const chip = $('btn-show-orfs');
  const pick = $('orf-confidence');
  if (!chip) return;
  chip.disabled = !state.record;
  chip.setAttribute('aria-checked', String(state.showOrfs));
  chip.classList.toggle('on', state.showOrfs);
  if (pick) {
    pick.hidden = !state.showOrfs || !state.record;
    pick.value = state.orfConfidence;
  }
}

/* The card behind an ORF arrow.

   Everything it shows is already on the path, written there when the
   map was drawn. Reading it back rather than asking the server again
   is what stops the card describing a different ORF from the one
   under the pointer. */

const CONFIDENCE_WORDS = {
  high: 'Strong evidence',
  medium: 'Some evidence',
  low: 'Little evidence',
};

function orfCardHtml(d) {
  const why = (d.why || '').split('; ').filter(Boolean);
  return `
    <p class="orf-card-head">
      <span class="orf-card-aa">${Number(d.aa).toLocaleString()} aa</span>
      <span class="orf-card-tier tier-${d.confidence}">${
        CONFIDENCE_WORDS[d.confidence] || d.confidence}</span>
    </p>
    <dl class="orf-card-facts">
      <dt>Where</dt><dd>${Number(d.from).toLocaleString()}–${
        Number(d.to).toLocaleString()} (${Number(d.bp).toLocaleString()} bp)</dd>
      <dt>Reads</dt><dd>${escapeHtml(d.strand)}, frame ${escapeHtml(d.frame)}</dd>
      <dt>Codons</dt><dd>${escapeHtml(d.startCodon)} to ${
        d.stopCodon ? escapeHtml(d.stopCodon) : 'no stop in frame'}</dd>
    </dl>
    ${why.length
      ? `<ul class="orf-card-why">${
          why.map((w) => `<li>${escapeHtml(w)}</li>`).join('')}</ul>`
      : '<p class="orf-card-why muted">Nothing behind it but its length.</p>'}`;
}

function showOrfCard(path) {
  const card = $('orf-card');
  if (!card) return;
  card.innerHTML = orfCardHtml(path.dataset);
  card.hidden = false;
  /* Placed against the arrow, not the pointer. The arrow holds still
     while you read it, and it is the thing the card is about. */
  const box = path.getBoundingClientRect();
  const size = card.getBoundingClientRect();
  const pad = 10;
  let top = box.bottom + pad;
  if (top + size.height > window.innerHeight - pad) {
    top = Math.max(pad, box.top - size.height - pad);
  }
  const left = box.left + box.width / 2 - size.width / 2;
  card.style.left =
    `${Math.max(pad, Math.min(left, window.innerWidth - size.width - pad))}px`;
  card.style.top = `${top}px`;
}

function hideOrfCard() {
  const card = $('orf-card');
  if (card) card.hidden = true;
}

function wireOrfCard() {
  const holder = $('map-holder');
  if (!holder) return;
  /* Delegated, because the map is replaced on every redraw and
     listeners bound to the old paths would go with them. */
  const over = (event) => {
    const path = event.target.closest && event.target.closest('.orf');
    if (path) showOrfCard(path);
  };
  const out = (event) => {
    if (event.target.closest && event.target.closest('.orf')) hideOrfCard();
  };
  holder.addEventListener('mouseover', over);
  holder.addEventListener('mouseout', out);
  holder.addEventListener('focusin', over);
  holder.addEventListener('focusout', out);
  document.addEventListener('keydown', (event) => {
    if (event.key === 'Escape') hideOrfCard();
  });
}

wireOrfCard();

function wireOrfToggle() {
  const chip = $('btn-show-orfs');
  const pick = $('orf-confidence');
  if (!chip) return;
  chip.addEventListener('click', () => {
    state.showOrfs = !state.showOrfs;
    syncOrfToggle();
    saveUiState();
    // Only the map draws them, so only the map needs redrawing.
    if (state.view !== 'sequence') renderView();
  });
  if (pick) {
    pick.addEventListener('change', () => {
      state.orfConfidence = pick.value;
      saveUiState();
      if (state.view !== 'sequence') renderView();
    });
  }
}

wireOrfToggle();

/* ── host methylation ─────────────────────────────────────────────
 *
 * A recognition site that carries a methyl group is not a site: the enzyme
 * binds nothing and cuts nothing.  Nearly every plasmid prep comes from a
 * dam+ dcm+ strain, so the default assumption has to be that it does, and
 * a map that marks a Dam-blocked XbaI site as a unique cutter sends
 * somebody to the bench to run a digest that cannot work.
 *
 * Which methylation applies is a property of the tube rather than of the
 * sequence, so it is chosen here and travels on every request through
 * enzymeQuery().
 */

async function loadDnaSources() {
  const data = await getJSON('/api/methylation');
  state.dnaSources = data.sources || [];
  if (!state.dnaSource) state.dnaSource = data.default;
  const select = $('dna-source');
  if (!select) return;
  select.innerHTML = '';
  for (const src of state.dnaSources) {
    const option = document.createElement('option');
    option.value = src.key;
    option.textContent = src.label;
    option.selected = src.key === state.dnaSource;
    select.append(option);
  }
  showDnaNote();
  select.addEventListener('change', () => {
    state.dnaSource = select.value;
    showDnaNote();
    saveUiState();
    refreshAnalysis();
  });
}

function showDnaNote() {
  const select = $('dna-source');
  if (!select) return;
  const src = state.dnaSources.find((s) => s.key === state.dnaSource);
  select.title = src ? src.note : '';
}

/** The warning block under the source picker. */
function renderMethylation(summary) {
  const holder = $('meth-warning');
  if (!holder) return;
  if (!summary || !summary.affected || !summary.affected.length) {
    holder.hidden = true;
    holder.innerHTML = '';
    return;
  }

  const counted = [];
  if (summary.blocked) counted.push(`${summary.blocked} blocked`);
  if (summary.needs_methylation) {
    counted.push(`${summary.needs_methylation} needing methylation`);
  }
  if (summary.impaired) counted.push(`${summary.impaired} slowed`);
  if (summary.unsure) counted.push(`${summary.unsure} uncertain`);

  // Grouped by enzyme: six blocked MboI sites are one fact about MboI,
  // not six warnings to read.
  const byEnzyme = new Map();
  for (const hit of summary.affected) {
    if (!byEnzyme.has(hit.enzyme)) byEnzyme.set(hit.enzyme, []);
    byEnzyme.get(hit.enzyme).push(hit);
  }
  // Scanning the whole table can affect thirty enzymes at once. The panel
  // is a warning, not a report: it shows enough to act on and says how
  // much it is holding back.
  const entries = [...byEnzyme.entries()];
  const SHOWN = 8;
  const hidden = Math.max(0, entries.length - SHOWN);
  // One line per enzyme. The full sentence is the row's tooltip rather
  // than its body: eight paragraphs is a document, and nobody reads a
  // warning they have to scroll through to finish.
  const VERB = {
    blocked: 'blocked by',
    impaired: 'slowed by',
    unsure: 'possibly affected by',
    'needs-methylation': 'needs',
  };
  const rows = entries.slice(0, SHOWN).map(([name, hits]) => {
    const first = hits[0];
    const where = hits.length === 1
      ? `at ${bp(first.position)}`
      : `at ${hits.length} sites`;
    const what = `${VERB[first.status] || first.status} `
      + `${first.system || 'methylation'}`;
    // The context is evidence, and evidence for one site is checkable in
    // a way that "the first of six" is not.
    const shown = hits.length === 1 && first.context
      ? `<code class="meth-context">${escapeHtml(first.context)}</code>` : '';
    return `<li title="${escapeHtml(first.reason)}">
      <button type="button" class="meth-enzyme" data-enzyme="${escapeHtml(name)}"
              data-site="${first.position - 1}"
              title="Open ${escapeHtml(name)} in detail">${escapeHtml(name)}</button>
      <span class="meth-where">${where}</span>
      <span class="meth-why">${escapeHtml(what)}</span>
      ${shown}
    </li>`;
  }).join('');

  holder.hidden = false;
  holder.innerHTML = `
    <p class="meth-head">
      <span class="meth-mark" aria-hidden="true">!</span>
      ${summary.affected.length} site${summary.affected.length === 1 ? '' : 's'}
      affected by host methylation${counted.length
        ? ` — ${counted.join(', ')}` : ''}.
    </p>
    ${summary.notes.map((n) => `<p class="meth-note">${escapeHtml(n)}</p>`).join('')}
    <ul class="meth-list">${rows}</ul>
    ${hidden ? `<p class="meth-note">and ${hidden} other
      enzyme${hidden === 1 ? '' : 's'}. Each affected site is struck through
      on the map.</p>` : ''}
    <p class="meth-foot">Methylation assumed from
      <em>${escapeHtml(summary.source_label)}</em>. Change the DNA source above if
      this prep came from somewhere else.</p>`;
}

/** A one-line version for panels that only need the headline. */
function methylationFootnote(summary) {
  if (!summary || !summary.affected || !summary.affected.length) return '';
  const dead = summary.dead_enzymes || [];
  const detail = dead.length
    ? ` ${dead.join(', ')} cannot cut this DNA at all.`
    : '';
  return `<p class="muted meth-foot-line">
    ${summary.affected.length} site${summary.affected.length === 1 ? '' : 's'}
    blocked or slowed by methylation in ${escapeHtml(summary.source_label)}.${escapeHtml(detail)}
    Fragment sizes below already allow for it.</p>`;
}

/* ── analysis refresh ─────────────────────────────────────────── */

async function refreshAnalysis() {
  if (!state.record) return;
  try {
    // Only the sites now. The digest went with the table and the gel
    // that used it, both of which are panels of the digest workspace
    // and come from its own call.
    const sites = await getJSON(`/api/sites?${enzymeQuery()}`);

    state.counts = {};
    state.liveCounts = {};
    for (const site of sites.sites) {
      state.counts[site.name] = (state.counts[site.name] || 0) + 1;
      const cuts = !site.methylation || site.methylation.cuts;
      state.liveCounts[site.name] = (state.liveCounts[site.name] || 0)
        + (cuts ? 1 : 0);
    }
    state.methylation = sites.methylation || null;
    renderMethylation(state.methylation);
    renderEnzymes();
    await renderView();
  } catch (err) {
    toast(err.message);
  }
}

/* ── selection ────────────────────────────────────────────────── */

/* One span, shared by the map, the feature list, the sequence view and the
 * edit forms.  Before this there were three ideas of "what is selected" --
 * a feature index, two numbers in the edit form, two more in the
 * mutagenesis form -- and nothing kept them agreeing. */

function selectionLength(sel = state.selection) {
  if (!sel || !state.record) return 0;
  return sel.start <= sel.end
    ? sel.end - sel.start
    : state.record.length - sel.start + sel.end;
}

function setSelection(start, end, { fromFeature = false } = {}) {
  if (!state.record) return;
  const n = state.record.length;
  const clamp = (v) => Math.max(0, Math.min(n, v));
  // A drag backwards is the same span as a drag forwards.  Only a feature
  // may hand us start > end, which means it crosses the origin.
  let sel = fromFeature
    ? { start: clamp(start), end: clamp(end) }
    : { start: clamp(Math.min(start, end)), end: clamp(Math.max(start, end)) };
  state.selection = sel;
  if (!fromFeature) {
    state.selectedFeature = null;
    // Dragged out, not picked: there is no "EcoRI to BamHI" behind it,
    // and leaving the old names up would caption the new span wrongly.
    state.measure = null;
    markMeasured();
  }
  renderSelection();
  pushSelectionToForms();
}

function clearSelection() {
  state.selection = null;
  renderSelection();
}

/* The edit and mutagenesis forms are views of the selection, not a second
 * place to keep it.  Typing in them still works; this only fills them in. */
function pushSelectionToForms() {
  const sel = state.selection;
  if (!sel) return;
  const wraps = sel.start > sel.end;
  $('edit-start').value = sel.start + 1;
  $('mut-start').value = sel.start + 1;
  if (!wraps) {
    $('edit-end').value = sel.end;
    $('mut-end').value = sel.end;
  }
  renderSelectionReadout();
}

function renderSelectionReadout() {
  const el = $('selection-readout');
  if (!el) return;
  const sel = state.selection;
  if (!sel) {
    el.textContent = 'Nothing selected.';
    return;
  }
  const length = selectionLength();
  if (!length) {
    el.textContent = `Cursor before base ${bp(sel.start + 1)}.`;
    return;
  }
  const wraps = sel.start > sel.end ? ' · crosses the origin' : '';
  el.textContent = `${bp(sel.start + 1)}–${bp(sel.end)} · `
    + `${bp(length)} bp${wraps}`;
}

/* ── how many bases is that? ──────────────────────────────────────
 *
 * The map answers "where" by drawing. It cannot answer "how many
 * bases" by drawing, and counting them off the ruler by eye is how
 * people arrive at a primer in the wrong place. So: pick a thing and
 * the bar says how big it is; shift-pick a second and it says how far
 * apart they are.
 *
 * The two ends are remembered as well as the span, because the span
 * alone cannot say "EcoRI to BamHI" -- and that, not a pair of
 * numbers, is what the question was.
 */

/** Where a clicked thing sits, and what to call it. */
function measurePoint(el) {
  if (!el || !state.record) return null;
  if (el.dataset.feature !== undefined && el.dataset.feature !== '') {
    const index = Number(el.dataset.feature);
    const f = state.record.features[index];
    if (!f) return null;
    return { at: f.start, to: f.end, kind: 'feature', index,
             name: f.label || f.type };
  }
  if (el.dataset.site !== undefined && el.dataset.site !== '') {
    /* data-site is the bond the enzyme cuts, counted as the number of
       bases before it -- so the cut sits between base `at` and base
       `at + 1`, and the map draws `at + 1` beside the tick. Reading it
       as a base number would put every measurement one base short. */
    const at = Number(el.dataset.site);
    if (!Number.isFinite(at)) return null;
    return { at, to: at, kind: 'site', name: el.dataset.enzyme || 'cut' };
  }
  return null;
}

/** Bases going forward from `from` to `to`, the long way round if need be. */
/* Pick one thing, or measure from the one already picked to this one.
   Returns false if there was nothing to pick, so the caller can leave
   the selection alone rather than clearing it on a stray click. */
function measureTo(el, { extend = false } = {}) {
  const point = measurePoint(el);
  if (!point) return false;
  const anchor = extend && state.measure ? state.measure.from : null;

  if (!anchor) {
    state.measure = { from: point, to: null };
    setSelection(point.at, point.to, { fromFeature: true });
    state.selectedFeature = point.kind === 'feature' ? point.index : null;
  } else {
    // Forward from the first to the end of the second, which for two
    // cut sites is the distance between them and for two features is
    // the stretch the pair brackets.
    state.measure = { from: anchor, to: point };
    setSelection(anchor.at, point.to, { fromFeature: true });
    state.selectedFeature = null;
  }
  highlightSelection();
  markSelectedFeature();
  markMeasured();
  syncMenuState();
  renderSelection();
  return true;
}

function clearMeasure() {
  state.measure = null;
  state.selectedFeature = null;
  clearSelection();
  highlightSelection();
  markSelectedFeature();
  markMeasured();
  syncMenuState();
}

/** Ring the far end of a measurement, so the pair reads as one span. */
function markMeasured() {
  const far = state.measure && state.measure.to;
  for (const el of document.querySelectorAll('.measured')) {
    el.classList.remove('measured');
  }
  if (!far) return;
  const pick = far.kind === 'feature'
    ? `[data-feature="${CSS.escape(String(far.index))}"]`
    : `[data-site="${CSS.escape(String(far.at))}"]`;
  for (const el of document.querySelectorAll(
    `#map-holder ${pick}, #sequence-holder ${pick}`)) {
    el.classList.add('measured');
  }
}

function measureName(point) {
  if (!point) return '';
  return point.kind === 'site'
    ? `${point.name} (${bp(point.at + 1)})`
    : `${point.name} (${bp(point.at + 1)}–${bp(point.to)})`;
}

function renderMeasureBar() {
  const bar = $('measure');
  if (!bar) return;
  const sel = state.selection;
  // Not `hidden`: taking the bar out of the layout and putting it back
  // resizes the view above it, so the map jumped every time anything was
  // picked or dropped. It keeps its box and loses its ink instead.
  if (!state.record || !sel) { bar.classList.add('is-empty'); return; }
  bar.classList.remove('is-empty');

  const m = state.measure;
  const n = state.record.length;
  const length = selectionLength();
  const what = $('measure-what');
  const size = $('measure-size');
  const extra = $('measure-extra');
  const tip = $('measure-tip');
  extra.textContent = '';
  tip.textContent = '';

  if (m && m.to) {
    what.innerHTML = `<b>${escapeHtml(measureName(m.from))}</b> → `
      + `<b>${escapeHtml(measureName(m.to))}</b>`;
    size.textContent = `${bp(length)} bp`;
    // On a circle there are two answers and only one of them is on
    // screen. Saying the other costs a clause and saves a cloning.
    if (state.record.circular && length) {
      extra.textContent = `· ${bp(n - length)} bp the other way round`;
    }
    return;
  }

  if (m && m.from) {
    const one = m.from;
    what.innerHTML = `<b>${escapeHtml(one.name)}</b>`;
    if (one.kind === 'site') {
      size.textContent = `cuts at ${bp(one.at + 1)}`;
      tip.textContent = 'Shift-click another to measure between them.';
    } else {
      size.textContent = `${bp(length)} bp`;
      extra.textContent = `· ${bp(one.at + 1)}–${bp(one.to)}`;
      tip.textContent = 'Shift-click another to measure across both.';
    }
    return;
  }

  // Dragged out in the sequence view: no names, only the span.
  what.textContent = length ? 'Selected' : 'Cursor';
  size.textContent = length
    ? `${bp(length)} bp`
    : `before base ${bp(sel.start + 1)}`;
  if (length) {
    extra.textContent = `· ${bp(sel.start + 1)}–${bp(sel.end)}`
      + (sel.start > sel.end ? ' · crosses the origin' : '');
  }
}

/* Repaint the highlight without re-fetching or rebuilding the lines: a
 * drag fires this on every pointer move.
 *
 * Bases are drawn in groups of ten, so the whole molecule costs a few
 * hundred nodes rather than one per base.  A selection edge almost always
 * falls inside a group, and only those groups -- at most two, plus the
 * one holding a caret -- are split into per-base spans.  Highlighting the
 * whole group instead would be wrong by up to nine bases, which on a
 * screen full of ACGT nobody would catch. */
/* Guards the map redraw below: renderView() eventually calls back here,
 * and without this the two would chase each other. */
let redrawingMap = false;

function renderSelection() {
  renderSelectionReadout();
  renderMeasureBar();
  const holder = $('sequence-holder');
  if (holder.hidden) {
    // The map is showing, and the selection is drawn into the SVG by the
    // renderer, so the only way to update it is to ask for the map
    // again.  That happens on a feature click, not on every drag step --
    // dragging happens in the sequence view, where the map is hidden.
    if (!redrawingMap && !$('map-holder').hidden) {
      redrawingMap = true;
      renderView().finally(() => { redrawingMap = false; });
    }
    return;
  }
  const sel = state.selection;
  const width = selectionLength();
  const caretAt = sel && width === 0 ? sel.start : null;
  const inSel = (i) => {
    if (!sel || !width) return false;
    return sel.start <= sel.end
      ? i >= sel.start && i < sel.end
      : i >= sel.start || i < sel.end;
  };

  for (const group of holder.querySelectorAll('.seq-group')) {
    const from = Number(group.dataset.start);
    const text = group.dataset.text;
    let covered = 0;
    for (let i = 0; i < text.length; i++) if (inSel(from + i)) covered++;
    const holdsCaret = caretAt !== null
      && caretAt >= from && caretAt <= from + text.length;

    if (covered === text.length && text.length && !holdsCaret) {
      group.classList.add('sel');
      group.classList.remove('sel-part');
      if (group.firstElementChild) group.textContent = text + ' ';
      continue;
    }
    if (!covered && !holdsCaret) {
      group.classList.remove('sel');
      if (group.firstElementChild) group.textContent = text + ' ';
      continue;
    }
    // Mixed: spell this group out base by base.
    group.classList.remove('sel');
    const frag = document.createDocumentFragment();
    for (let i = 0; i < text.length; i++) {
      const b = document.createElement('span');
      b.dataset.base = from + i;
      if (inSel(from + i)) b.className = 'sel';
      if (caretAt === from + i) b.classList.add('seq-caret');
      b.textContent = text[i];
      frag.append(b);
    }
    if (caretAt === from + text.length) {
      const tail = document.createElement('span');
      tail.dataset.base = caretAt;
      tail.className = 'seq-caret';
      tail.textContent = ' ';
      frag.append(tail);
    } else {
      frag.append(document.createTextNode(' '));
    }
    group.textContent = '';
    group.append(frag);
  }
  highlightSelection();
}

/* Which base is under the pointer.  The view is monospaced and every line
 * has the same shape -- ten bases then a space -- so the column is pure
 * arithmetic, with no dependence on how the spans happen to be split.
 * Rounding rather than flooring puts the caret at the nearer gap between
 * bases, which is what a text cursor does. */
function baseAtPoint(event) {
  const line = event.target.closest('.seq-line');
  if (!line) return null;
  const body = line.querySelector('.seq-bases');
  const rect = body.getBoundingClientRect();
  const chars = body.textContent.length;
  if (!chars) return null;
  const charWidth = rect.width / chars;
  const col = Math.round((event.clientX - rect.left) / charWidth);
  const group = Math.floor(col / (SEQ_GROUP + 1));
  const within = Math.min(Math.max(col - group * (SEQ_GROUP + 1), 0), SEQ_GROUP);
  const index = Number(line.dataset.start) + group * SEQ_GROUP + within;
  return Math.max(0, Math.min(state.record.length, index));
}

function wireSequenceSelection(holder) {
  let anchor = null;
  holder.addEventListener('mousedown', (event) => {
    if (event.button !== 0) return;
    const at = baseAtPoint(event);
    if (at === null) return;
    event.preventDefault();      // do not start a native text drag as well
    holder.focus();
    anchor = event.shiftKey && state.selection ? state.selection.start : at;
    setSelection(anchor, at);
  });
  holder.addEventListener('mousemove', (event) => {
    if (anchor === null || !event.buttons) return;
    const at = baseAtPoint(event);
    if (at !== null) setSelection(anchor, at);
  });
  const stop = () => { anchor = null; };
  holder.addEventListener('mouseup', stop);
  holder.addEventListener('mouseleave', stop);
}

/* ── typing into the sequence ─────────────────────────────────── */

/* Every edit still goes through /api/edit and so through plasmid.edit,
 * which is what keeps the feature bookkeeping and the frame warnings
 * working.  Nothing here touches the record directly. */

const BASE_KEY = /^[ACGTURYSWKMBDHVNacgturyswkmbdhvn]$/;

function wireSequenceKeys(holder) {
  holder.addEventListener('keydown', onSequenceKey);
  holder.addEventListener('blur', () => flushTyping());
  holder.addEventListener('paste', (event) => {
    const text = (event.clipboardData || window.clipboardData).getData('text');
    event.preventDefault();
    if (HELD_BACK.typing) {
      toast('Editing the sequence is coming soon.');
      return;
    }
    const bases = (text || '').replace(/\s|\d/g, '');
    if (!bases) return;
    if (!BASE_KEY.test(bases[0]) || /[^ACGTURYSWKMBDHVNacgturyswkmbdhvn]/.test(bases)) {
      toast('That paste is not DNA.');
      return;
    }
    insertAtSelection(bases.toUpperCase(), { buffer: false });
  });
}

function onSequenceKey(event) {
  if (!state.record || event.ctrlKey || event.metaKey || event.altKey) return;
  const sel = state.selection;
  const n = state.record.length;

  if (HELD_BACK.typing && (BASE_KEY.test(event.key)
      || event.key === 'Backspace' || event.key === 'Delete')) {
    event.preventDefault();
    toast('Editing the sequence is coming soon.');
    return;
  }
  if (BASE_KEY.test(event.key)) {
    event.preventDefault();
    insertAtSelection(event.key.toUpperCase(), { buffer: true });
    return;
  }
  if (event.key === 'Backspace' || event.key === 'Delete') {
    event.preventDefault();
    deleteAtSelection(event.key === 'Backspace');
    return;
  }
  if (event.key === 'Escape') {
    event.preventDefault();
    flushTyping();
    clearMeasure();
    return;
  }
  if (!sel) return;
  const move = { ArrowLeft: -1, ArrowRight: 1, ArrowUp: -60, ArrowDown: 60 }[event.key];
  if (move !== undefined) {
    event.preventDefault();
    flushTyping();
    const at = Math.max(0, Math.min(n, caretOf(sel) + move));
    setSelection(event.shiftKey ? sel.start : at, at);
    return;
  }
  if (event.key === 'Home' || event.key === 'End') {
    event.preventDefault();
    flushTyping();
    const at = event.key === 'Home' ? 0 : n;
    setSelection(event.shiftKey ? sel.start : at, at);
  }
}

/* Where the next keystroke lands.  For a range it is the right-hand edge,
 * matching every text editor. */
function caretOf(sel) {
  return selectionLength(sel) === 0 ? sel.start : Math.max(sel.start, sel.end);
}

/* Every edit from the keyboard runs through one chain.
 *
 * Without it the keystrokes race: two quick Backspaces both read the caret
 * before either reply has landed, so the second deletes the wrong base --
 * and it deletes it from the record the first one already changed, which
 * is how you lose a base you never pointed at.  Each step therefore reads
 * the selection when it runs, not when the key was pressed. */
let editChain = Promise.resolve();

function queueStep(step) {
  editChain = editChain.then(step, step);
  return editChain;
}

/** Queue an edit to the molecule in front now, and to no other: if its tab
 * has been left by the time the edit's turn comes, it is not made. */
function queueEdit(step) {
  const key = state.key;
  return queueStep(() => (key === state.key ? step() : undefined));
}

function insertAtSelection(bases, { buffer }) {
  if (!state.selection) {
    toast('Click in the sequence first.');
    return;
  }
  if (buffer && selectionLength() === 0) {
    // A run of typed bases becomes one insert and one undo step.  The
    // caret is advanced locally so the run does not look stuck; the
    // server is the one that decides it happened.
    if (typing.caret === null) typing.caret = state.selection.start;
    typing.pending += bases;
    const at = typing.caret + typing.pending.length;
    setSelection(at, at);
    flushTyping();
    return;
  }
  flushTyping();
  queueEdit(async () => {
    const sel = state.selection;
    if (!sel) return;
    const ok = selectionLength() > 0
      ? await applyEdit({ op: 'replace', start: sel.start, end: sel.end, bases })
      : await applyEdit({ op: 'insert', at: sel.start, bases });
    if (ok) setSelection(sel.start + bases.length, sel.start + bases.length);
  });
}

function flushTyping() {
  if (!typing.pending || typing.caret === null) return;
  const at = typing.caret;
  const bases = typing.pending;
  typing.pending = '';
  typing.caret = null;
  queueEdit(async () => {
    const ok = await applyEdit({ op: 'insert', at, bases }, { quiet: true });
    if (ok) setSelection(at + bases.length, at + bases.length);
  });
}

function deleteAtSelection(backwards) {
  flushTyping();
  queueEdit(async () => {
    const sel = state.selection;
    if (!sel || !state.record) return;
    if (selectionLength() > 0) {
      if (await applyEdit({ op: 'delete', start: sel.start, end: sel.end })) {
        setSelection(sel.start, sel.start);
      }
      return;
    }
    const start = backwards ? sel.start - 1 : sel.start;
    if (start < 0 || start + 1 > state.record.length) return;
    if (await applyEdit({ op: 'delete', start, end: start + 1 })) {
      setSelection(start, start);
    }
  });
}

/* ── views ────────────────────────────────────────────────────── */

/* Counts redraws, so that a reply overtaken by a later one is dropped:
 * turning the map asks for several in quick succession. */
let viewTicket = 0;

async function renderView() {
  const ticket = ++viewTicket;
  const mapHolder = $('map-holder');
  const seqHolder = $('sequence-holder');
  // The open and paste screens are in front; closing them draws the view.
  if (!$('start-screen').hidden || !$('paste-screen').hidden) return;
  // Choosing a view means leaving the trace; the canvas shows one thing.

  if (state.view === 'sequence') {
    mapHolder.hidden = true;
    seqHolder.hidden = false;
    await renderSequence(ticket);
    return;
  }

  seqHolder.hidden = true;
  mapHolder.hidden = false;
  const linear = state.view === 'linear' ? '1' : '0';
  const rotation = state.view === 'linear' ? 0 : state.rotation;
  // The selection travels with the request so the map and the sequence
  // view cannot disagree about what is selected.
  const sel = state.selection
    ? `&sel_start=${state.selection.start}&sel_end=${state.selection.end}` : '';
  const orfs = state.showOrfs
    ? `&orfs=1&orf_conf=${encodeURIComponent(state.orfConfidence)}` : '';
  const response = await fetch(scoped(
    `/api/map?linear=${linear}&rotation=${rotation}&${enzymeQuery()}${sel}${orfs}`
    + (showsLine() ? windowQuery() : '')));
  const svg = await response.text();
  if (ticket !== viewTicket) return;
  // One circle replacing another must not blink: the name in the middle
  // is meant to look as if it never moved.
  const replacing = mapHolder.querySelector('svg[data-backbone]');
  // Nor must one stretch of the linear map replacing another.
  const sliding = mapHolder.querySelector('svg[data-first]');
  const { scrollLeft, scrollTop } = mapHolder;
  mapHolder.innerHTML = svg;
  noteEmptyOrfs(mapHolder);
  const drawn = mapHolder.firstElementChild;
  syncZoom();
  if (drawn && drawn.dataset.backbone) {
    steadyFrame(drawn);
    sizeCircle(drawn);
  }
  if (replacing || sliding) {
    mapHolder.scrollLeft = scrollLeft;
    mapHolder.scrollTop = scrollTop;
  }
  if (drawn && replacing && drawn.dataset.backbone) {
    spinTo(state.rotation);  // turned further while this was on its way
  } else if (drawn && !(sliding && drawn.dataset.first)) {
    drawn.classList.add('settling');
    requestAnimationFrame(() => drawn.classList.remove('settling'));
  }
  mapMetrics();            // remember this map's geometry for the unroll
  highlightSelection();
  markMeasured();          // the SVG is new, so the far end lost its ring
}

/* Click a feature on the map to select it, double-click for its details.
 *
 * Delegated on the holder and keyed on mousedown for the reason given in
 * wireEnzymeDialog: the first click of a pair changes the selection, which
 * redraws the map, so a listener on the shape itself is gone before the
 * second click arrives. */
function wireMapFeatures() {
  const holder = $('map-holder');
  let armed = null;                 // index of the feature pressed on
  let aimed = null;                 // the element itself, feature or site
  let pressed = { x: 0, y: 0 };
  holder.addEventListener('mousedown', (event) => {
    pressed = { x: event.clientX, y: event.clientY };
    // Both the drawn arrow and the name that labels it answer to the same
    // feature: aiming at a 20 bp sliver is hard, and its name is a much
    // bigger target. A cut site is only ever its name: the tick itself
    // is a hairline nobody can hit.
    const part = event.target.closest('.feature, .feature-label, .site-label');
    const index = part ? Number(part.dataset.feature) : -1;
    armed = Number.isInteger(index) && index >= 0 ? index : null;
    aimed = part;
  }, true);
  holder.addEventListener('click', (event) => {
    // The second click of a pair must not undo the selection the first made.
    if (event.detail >= 2) return;
    // Shift measures from what is already picked; a plain click on a
    // cut site picks it, which a map could not say before.
    if (aimed && (event.shiftKey || aimed.classList.contains('site-label'))) {
      if (measureTo(aimed, { extend: event.shiftKey })) return;
    }
    if (armed !== null) selectFeature(armed);
  });
  // The second release rather than dblclick: when the redraw lands while
  // the button is down the browser sends no dblclick at all, so a quick
  // double-click would sometimes do nothing.
  holder.addEventListener('mouseup', (event) => {
    if (armed === null || event.button !== 0 || event.detail !== 2) return;
    // A press that travelled was a rotation.
    if (Math.hypot(event.clientX - pressed.x, event.clientY - pressed.y) > 4) return;
    openFeatureDialog(armed);
  });
}

wireMapFeatures();

function wireMeasureBar() {
  const clear = $('measure-clear');
  if (clear) clear.addEventListener('click', clearMeasure);
  // Escape anywhere, not only in the sequence view: the bar is under
  // the map too, and a key that works in one view and not the other
  // is a key nobody trusts.
  document.addEventListener('keydown', (event) => {
    if (event.key !== 'Escape' || !state.selection) return;
    if (!$('workspace').hidden) return;          // a window is in front
    const where = document.activeElement;
    if (where && where.closest('input, textarea, select, dialog')) return;
    clearMeasure();
  });
}

wireMeasureBar();

/* Numbered, grouped sequence lines -- one implementation, used by the
 * Sequence tab and by the feature dialog, so the two cannot drift. Residues
 * are grouped in tens and numbered per line, the convention every sequence
 * viewer uses, because a biologist counts bases by eye off those groups. */
/** How many residues fit on one line of ``holder``, as a multiple of ten.
 *
 * The old fixed 60 left most of a maximised window empty, and every base
 * that does not fit on screen is a scroll. The count has to stay a
 * multiple of the group size: the annotation rows above and below are
 * positioned in character columns that assume a space after every tenth
 * base, and a part-group at the end of a line would put every flag after
 * it in the wrong place.
 *
 * Returns the fallback when the holder is hidden or unstyled, which is
 * what it is during the first paint and whenever the tab is not showing.
 */
function seqLineWidth(holder, { min = 30, max = 300, fallback = 60 } = {}) {
  if (!holder) return fallback;
  const room = holder.clientWidth;
  if (!room) return fallback;

  // Measure the font actually in use rather than assuming a ratio: the
  // monospace stack resolves differently on every platform, and guessing
  // 0.6em here would wrap the line on whichever machine is widest.
  const ruler = document.createElement('span');
  ruler.style.cssText = 'position:absolute;visibility:hidden;white-space:pre';
  ruler.textContent = 'M'.repeat(100);
  holder.append(ruler);
  const ch = ruler.getBoundingClientRect().width / 100;
  ruler.remove();
  if (!ch) return fallback;

  const style = getComputedStyle(holder);
  const padding = parseFloat(style.paddingLeft) + parseFloat(style.paddingRight);
  // clientWidth already excludes a scrollbar that is there, but on the
  // first paint the holder is empty and has none, and a line sized for
  // that width overflows the moment the bases arrive and one appears.
  // So reserve it whenever it is not already accounted for.
  const bar = holder.offsetWidth - holder.clientWidth;
  const scrollbar = bar > 0 ? 0 : 16;
  const usable = room - padding - SEQ_GUTTER - scrollbar - 4;

  // A group of ten bases occupies eleven columns, the trailing space
  // included, so the bases that fit are ten elevenths of the columns.
  const groups = Math.floor(usable / ch / (SEQ_GROUP + 1));
  return Math.max(min, Math.min(max, groups * SEQ_GROUP)) || fallback;
}

function sequenceBlock(residues, {
  width = 60, group = SEQ_GROUP, covered = null, offset = 0,
} = {}) {
  const frag = document.createDocumentFragment();
  for (let i = 0; i < residues.length; i += width) {
    const line = document.createElement('div');
    line.className = 'seq-line';
    line.dataset.start = offset + i;

    const num = document.createElement('span');
    num.className = 'seq-num';
    num.textContent = String(offset + i + 1);

    const body = document.createElement('span');
    body.className = 'seq-bases';
    const chunk = residues.slice(i, i + width);
    for (let j = 0; j < chunk.length; j += group) {
      const span = document.createElement('span');
      const text = chunk.slice(j, j + group);
      // The group remembers its own text and position, so the selection
      // renderer can rewrite it base by base and put it back again
      // without going near the record.
      span.className = 'seq-group';
      span.dataset.start = offset + i + j;
      span.dataset.text = text;
      if (covered && covered.has(i + j)) span.classList.add('hit');
      span.textContent = text + ' ';
      body.append(span);
    }

    line.append(num, body);
    frag.append(line);
  }
  return frag;
}

/* ── what is on the sequence: cut sites above, features below ──── */

/* Everything is placed in character columns of the same monospaced line
 * the bases are set in, so an annotation cannot drift off its base. */

/** Column of the boundary before base i of a line, group spaces included. */
const seqColumn = (i) => i + Math.floor(i / SEQ_GROUP);

/** Name flags over one line, each standing on the bond it cuts.
 *
 * A flag's pole runs down to the bases, so any later flag that its name
 * reaches over has to sit in a lower row; working right to left, each
 * takes the first row above all of those. */
function seqSiteRow(sites) {
  const flags = sites.map((site) => ({
    site, col: seqColumn(site.at), width: site.name.length + 1.5, row: 0,
  })).sort((a, b) => a.col - b.col);
  for (let i = flags.length - 1; i >= 0; i--) {
    for (let j = i + 1; j < flags.length; j++) {
      if (flags[j].col < flags[i].col + flags[i].width) {
        flags[i].row = Math.max(flags[i].row, flags[j].row + 1);
      }
    }
  }
  const box = document.createElement('div');
  box.className = 'seq-ann seq-sites';
  box.style.setProperty('--rows', Math.max(...flags.map((f) => f.row)) + 1);
  for (const { site, col, row } of flags) {
    const el = document.createElement('span');
    el.className = 'seq-site';
    el.style.setProperty('--col', col);
    el.style.setProperty('--row', row);
    el.dataset.enzyme = site.name;
    el.dataset.site = site.position;
    el.title = `${site.name} cuts after base ${bp(site.position)}`
      + ' · double-click for details';
    const name = document.createElement('span');
    name.textContent = site.name;
    el.append(name);
    box.append(el);
  }
  return box;
}

/** Feature bars under one line, in as many lanes as they need. */
function seqFeatureRow(parts) {
  const box = document.createElement('div');
  box.className = 'seq-ann seq-feats';
  const lanes = [];                       // first free column in each lane
  for (const { feature, from, to, first, last } of parts) {
    const col = seqColumn(from);
    const width = seqColumn(to - 1) + 1 - col;
    // A name longer than its bar is set beside it, and the lane is held
    // for the name as well.
    const inside = feature.label.length + 2 <= width;
    const end = col + width + (inside ? 0 : feature.label.length + 1) + 1;
    let lane = lanes.findIndex((free) => free <= col);
    if (lane < 0) lane = lanes.length;
    lanes[lane] = end;

    const el = document.createElement('span');
    el.className = 'seq-feat';
    if (feature.strand > 0 && last) el.classList.add('points-right');
    if (feature.strand < 0 && first) el.classList.add('points-left');
    el.dataset.feature = feature.index;
    el.style.setProperty('--col', col);
    el.style.setProperty('--row', lane);
    el.style.setProperty('--cols', width);
    el.style.setProperty('--fill', feature.color);
    el.style.setProperty('--ink', feature.ink);
    el.title = `${feature.label} · ${feature.type} · `
      + `${bp(feature.display_start)}..${bp(feature.display_end)}`
      + ' · double-click for details';
    const bar = document.createElement('span');
    bar.className = 'seq-bar';
    el.append(bar);
    const name = document.createElement('span');
    name.className = inside ? 'seq-name' : 'seq-name beside';
    name.textContent = feature.label;
    el.append(name);
    box.append(el);
  }
  box.style.setProperty('--rows', lanes.length);
  return box;
}

/** Wrap each line of bases with the cut sites and features that fall on it. */
function annotateSequence(holder, record, sites) {
  const n = record.length;
  const lines = [...holder.querySelectorAll('.seq-line')];
  if (!lines.length) return;
  const width = lines.length > 1 ? Number(lines[1].dataset.start) : n;
  const above = lines.map(() => []);
  const below = lines.map(() => []);

  for (const site of sites) {
    // A linear molecule can be cut after its last base: that bond is the
    // end of the last line, not the start of one that is not there.
    const line = Math.min(Math.floor(site.position / width), lines.length - 1);
    above[line].push({ ...site, at: site.position - line * width });
  }
  for (const feature of record.features) {
    // start >= end runs through the origin: two stretches of bases.
    const spans = feature.start < feature.end
      ? [[feature.start, feature.end]]
      : [[feature.start, n], [0, feature.end]].filter(([a, b]) => a < b);
    spans.forEach(([start, end], k) => {
      for (let line = Math.floor(start / width); line * width < end; line++) {
        const base = line * width;
        below[line].push({
          feature,
          from: Math.max(start - base, 0),
          to: Math.min(end - base, width),
          first: k === 0 && start >= base,
          last: k === spans.length - 1 && end <= base + width,
        });
      }
    });
  }
  lines.forEach((line, i) => {
    if (above[i].length) line.before(seqSiteRow(above[i]));
    if (below[i].length) {
      below[i].sort((a, b) => a.from - b.from || b.to - a.to);
      line.after(seqFeatureRow(below[i]));
    }
  });
}

/* The same gestures as on the map: click a feature to select it,
 * double-click a feature or an enzyme for its details. */
function wireSequenceAnnotations(holder) {
  holder.addEventListener('click', (event) => {
    if (event.detail >= 2) return;
    const part = event.target.closest('.seq-feat');
    const site = event.target.closest('.seq-site');
    if (site || (part && event.shiftKey)) {
      if (measureTo(site || part, { extend: event.shiftKey })) return;
    }
    if (part) selectFeature(Number(part.dataset.feature));
  });
  holder.addEventListener('dblclick', (event) => {
    const part = event.target.closest('.seq-feat');
    const site = event.target.closest('.seq-site');
    if (part) openFeatureDialog(Number(part.dataset.feature));
    if (site) openEnzymeDialog(site.dataset.enzyme, site.dataset.site);
  });
}

async function renderSequence(ticket) {
  // Every cut of the ticked enzymes, not only the single cutters the map
  // is limited to: down here there is room, and a second site matters.
  const [data, cuts] = await Promise.all([
    getJSON('/api/sequence'), getJSON(`/api/sites?${enzymeQuery()}`),
  ]);
  if (ticket !== viewTicket) return;
  const holder = $('sequence-holder');
  holder.innerHTML = '';

  // No separate "covered" set any more: a selected feature sets the
  // selection, and the selection is what gets drawn.  Two highlights that
  // could disagree were one highlight too many.
  // Kept so a resize can re-lay the same bases out at a new width
  // without going back to the server: nothing about the molecule has
  // changed, only how much of it fits on a line.
  holder._seqData = { bases: data.bases, sites: cuts.sites };
  layoutSequence(holder);
  if (state.scrollTo !== null) {
    holder.scrollTop = state.scrollTo;
    state.scrollTo = null;
  }
  if (!holder.dataset.wired) {
    holder.tabIndex = 0;
    wireSequenceSelection(holder);
    wireSequenceKeys(holder);
    wireSequenceAnnotations(holder);
    wireSequenceWidth(holder);
    holder.dataset.wired = '1';
  }
  renderSelection();
}

/** Draw the cached bases at whatever width the holder is now. */
function layoutSequence(holder) {
  const data = holder._seqData;
  if (!data) return;
  const width = seqLineWidth(holder);
  holder.dataset.seqWidth = String(width);
  holder.innerHTML = '';
  holder.append(sequenceBlock(data.bases, { width }));
  annotateSequence(holder, state.record, data.sites);
}

/** Re-lay the sequence out when the panel it lives in changes size.
 *
 * Watching the holder rather than the window catches the panel toggles
 * and the dragged splitter too, which a window listener does not. The
 * width is rounded to whole groups, so most pixels of movement change
 * nothing and are dropped before any work happens.
 */
function wireSequenceWidth(holder) {
  if (typeof ResizeObserver !== 'function') return;
  let pending = null;
  const observer = new ResizeObserver(() => {
    if (holder.hidden || !holder._seqData) return;
    clearTimeout(pending);
    pending = setTimeout(() => {
      if (holder.hidden || !holder._seqData) return;
      if (seqLineWidth(holder) === Number(holder.dataset.seqWidth)) return;
      // Hold the reader's place: re-flowing to a wider line moves every
      // base, and scrolling them back to the top would lose it.
      const anchor = firstVisibleBase(holder);
      layoutSequence(holder);
      renderSelection();
      scrollBaseIntoView(holder, anchor);
    }, 120);
  });
  observer.observe(holder);
}

/* Both of these work in rectangles rather than offsetTop: the lines sit
 * inside the holder but offsetTop is measured from the nearest positioned
 * ancestor, which is not the holder, so mixing it with scrollTop scrolls
 * to the wrong place. */

/** Where a line sits inside the holder's scrollable content. */
function lineOffset(holder, line) {
  return line.getBoundingClientRect().top
    - holder.getBoundingClientRect().top + holder.scrollTop;
}

/** The index of the first base currently on screen, or 0. */
function firstVisibleBase(holder) {
  const top = holder.scrollTop;
  for (const line of holder.querySelectorAll('.seq-line')) {
    if (lineOffset(holder, line) + line.offsetHeight > top) {
      return Number(line.dataset.start) || 0;
    }
  }
  return 0;
}

/** Put the line holding ``base`` at the top of the holder. */
function scrollBaseIntoView(holder, base) {
  for (const line of holder.querySelectorAll('.seq-line')) {
    const start = Number(line.dataset.start);
    const width = Number(holder.dataset.seqWidth) || 60;
    if (start + width > base) {
      holder.scrollTop = lineOffset(holder, line);
      return;
    }
  }
}

/* ── right panel ──────────────────────────────────────────────── */

function renderSummary() {
  const r = state.record;
  // A FASTA says nothing about topology, and linear vs circular changes
  // every fragment in the digest below, so where the answer came from is
  // part of the answer.
  const source = (r.metadata || {}).topology_source || '';
  const assumed = source.startsWith('assumed')
    ? ' <span class="muted">(assumed; FASTA records no topology)</span>'
    : '';
  // An importer that could not model part of the file says so here.  The
  // engine's rule is that nothing is dropped quietly, which is not true
  // unless the screen repeats it.
  const notes = ((r.metadata || {}).import_notes || '')
    .split('; ').filter(Boolean);
  const warning = notes.length
    ? `<div class="warn-inline"><strong>${notes.length} item${
        notes.length === 1 ? '' : 's'} not imported</strong><ul>${
        notes.map((n) => `<li>${escapeHtml(n)}</li>`).join('')}</ul></div>`
    : '';
  $('summary').innerHTML = `
    <dl>
      <dt>Length</dt><dd>${bp(r.length)} bp</dd>
      <dt>Topology</dt><dd>${r.circular ? 'circular' : 'linear'}${assumed}</dd>
      <dt>GC content</dt><dd>${(r.gc_fraction * 100).toFixed(1)}%</dd>
      <dt>Features</dt><dd>${r.features.length}</dd>
    </dl>${warning}`;
}

/* An empty map is not an answer. Asking for strong evidence only and
   getting a blank circle reads as a broken button, when what happened
   is that nothing here cleared the bar -- which is worth knowing, and
   is the common case on a vector whose genes are annotations rather
   than real reading frames. */
function noteEmptyOrfs(holder) {
  const note = $('orf-note');
  if (!note) return;
  if (!state.showOrfs || !state.record) {
    note.hidden = true;
    return;
  }
  const drawn = holder.querySelectorAll('.orf').length;
  if (drawn) {
    note.hidden = true;
    return;
  }
  const next = { high: 'Some evidence', medium: 'Everything found' };
  const lower = next[state.orfConfidence];
  note.textContent = lower
    ? `Nothing at this level — try "${lower}".`
    : 'No open reading frames found.';
  note.hidden = false;
}

function renderFeatureList() {
  const list = $('feature-list');
  list.innerHTML = '';
  if (!state.record.features.length) {
    list.innerHTML = '<li class="muted">No features annotated.</li>';
    return;
  }

  // Read the colours the renderer used, so the two never disagree.
  const colors = featureColors();

  state.record.features.forEach((feature, index) => {
    const li = document.createElement('li');
    li.dataset.index = String(index);
    if (index === state.selectedFeature) li.classList.add('selected');
    // What a click does belongs on the thing you click, not in three
    // lines of standing instruction above the list.
    li.title = `${feature.label} — click to select, double-click for `
      + 'its sequence';

    const swatch = document.createElement('span');
    swatch.className = 'swatch';
    swatch.style.background = colors[index] || '#999';

    const name = document.createElement('span');
    name.className = 'ft-name';
    name.textContent = feature.label;

    const type = document.createElement('span');
    type.className = 'muted';
    type.textContent = feature.type;

    li.append(swatch, name, type);

    if (feature.wraps_origin) {
      const flag = document.createElement('span');
      flag.className = 'wrap-flag';
      flag.title = 'This feature crosses the origin';
      flag.textContent = 'origin';
      li.append(flag);
    }

    const pos = document.createElement('span');
    pos.className = 'ft-pos';
    pos.textContent = `${bp(feature.display_start)}–${bp(feature.display_end)}`;
    li.append(pos);

    li.title = 'Double-click for this feature’s details and sequence';
    li.addEventListener('click', (event) => {
      if (event.detail < 2) selectFeature(index);
    });
    li.addEventListener('dblclick', () => openFeatureDialog(index));
    list.append(li);
  });
}

function featureColors() {
  const colors = {};
  for (const path of document.querySelectorAll('#map-holder .feature')) {
    colors[Number(path.dataset.feature)] =
      path.getAttribute('fill') || path.getAttribute('stroke');
  }
  return colors;
}

/* ── selection ────────────────────────────────────────────────── */

function selectFeature(index) {
  const chosen = (index === state.selectedFeature) ? null : index;
  // Picking one thing ends whatever was being measured. A measurement
  // left standing beside a selection that is no longer its own would
  // be a number about something else.
  state.measure = chosen === null ? null
    : { from: measurePoint({ dataset: { feature: String(chosen) } }),
        to: null };
  markMeasured();
  if (chosen === null) {
    state.selectedFeature = null;
    clearSelection();
  } else {
    // Picking a feature is picking its span.  The sequence view, the edit
    // form and the mutagenesis form all read the selection, so they now
    // agree without being told separately.
    const f = state.record.features[chosen];
    setSelection(f.start, f.end, { fromFeature: true });
    state.selectedFeature = chosen;
  }
  highlightSelection();
  syncMenuState();
  markSelectedFeature();
  renderSelection();
}

function markSelectedFeature() {
  for (const li of $('feature-list').children) {
    li.classList.toggle('selected', Number(li.dataset.index) === state.selectedFeature);
  }
}

function highlightSelection() {
  for (const path of document.querySelectorAll(
    '#map-holder .feature, #sequence-holder .seq-feat')) {
    path.classList.toggle(
      'selected', Number(path.dataset.feature) === state.selectedFeature,
    );
  }
}

/* ── feature sequence dialog ──────────────────────────────────── */

const STRAND_WORD = { 1: 'plus strand', '-1': 'minus strand', 0: 'no strand' };

async function openFeatureDialog(index) {
  const dialog = $('feature-dialog');
  try {
    // The engine extracts it: a feature across the origin is two slices,
    // and one on the minus strand has to be reverse-complemented. Doing
    // that here would be a second implementation of the same biology.
    const f = await getJSON(`/api/feature?index=${index}`);

    $('fd-title').textContent = f.label;
    $('fd-sub').textContent =
      `${f.type} · ${STRAND_WORD[f.strand] || ''} · ` +
      `${bp(f.display_start)}–${bp(f.display_end)}`;

    const rows = [
      ['Length', `${bp(f.length)} bp`],
      ['GC content', `${(f.gc_fraction * 100).toFixed(1)}%`],
      ['Position', `${bp(f.display_start)}–${bp(f.display_end)}`],
      ['Strand', STRAND_WORD[f.strand] || '—'],
    ];
    if (f.translation) {
      rows.push(['Protein', `${bp(f.translation.replace(/\*$/, '').length)} aa`]);
    }
    // Everything the file says about the feature, the usual fields first.
    // Left out: what the dialog already shows, and drawing instructions
    // other programs store as if they were annotation.
    const qualifiers = f.qualifiers || {};
    const first = ['gene', 'product', 'note'];
    // _html_note and friends are a styled copy of a value that
    // is already in this list; shown, they print the same sentence again
    // wrapped in markup. The plain one is what the file means.
    const rest = Object.keys(qualifiers).filter((key) => !first.includes(key)
      && !/^(label|translation|color|ApEinfo_.*|_html_.*)$/i.test(key));
    for (const key of [...first, ...rest]) {
      const values = (qualifiers[key] || []).filter(Boolean);
      if (values.length) rows.push([key.replace(/_/g, ' '), values.join('; ')]);
    }
    $('fd-meta').innerHTML = rows
      .map(([k, v]) => `<dt>${escapeHtml(k)}</dt><dd>${escapeHtml(v)}</dd>`)
      .join('');

    // Two things a reader must not have to work out for themselves.
    const notes = [];
    if (f.strand === -1) {
      notes.push('On the minus strand: shown reverse-complemented, in the ' +
                 'direction the feature reads.');
    }
    if (f.wraps_origin) {
      notes.push('Crosses the origin: joined across position 1.');
    }
    if (f.codon_complete === false) {
      notes.push('Length is not a multiple of three, so the translation ' +
                 'below is partial.');
    }
    const note = $('fd-note');
    note.hidden = notes.length === 0;
    note.innerHTML = notes.map((n) => `<p>${escapeHtml(n)}</p>`).join('');

    $('fd-seq-title').textContent =
      f.strand === -1 ? 'Sequence (feature direction)' : 'Sequence';
    const seq = $('fd-seq');
    seq.innerHTML = '';
    seq.append(sequenceBlock(f.bases, { width: seqLineWidth(seq) }));

    const protein = f.translation || '';
    $('fd-protein-section').hidden = !protein;
    if (protein) {
      const holder = $('fd-protein');
      holder.innerHTML = '';
      holder.append(sequenceBlock(protein, { width: seqLineWidth(holder) }));
    }

    fillFeatureForm(f);

    dialog.dataset.bases = f.bases;
    dialog.dataset.protein = protein;
    dialog.dataset.name = f.label;
    if (!dialog.open) dialog.showModal();
  } catch (err) {
    toast(err.message);
  }
}

/* ── editing a feature from its dialog ────────────────────────── */

/* The form is a view of one feature, in the same sense as the edit and
 * mutagenesis forms: it is filled from the record and sends a request,
 * and nothing is believed until the server answers. Every change goes
 * through /api/edit, so it joins the undo history and reports what it
 * cost -- retyping a CDS as a promoter drops a stored translation, and
 * that has to be said out loud, not done quietly. */

//: The feature the form is showing, and the values it was filled with.
let featureForm = null;

const FD_FIELDS = ['fd-label', 'fd-type', 'fd-strand', 'fd-start', 'fd-end',
  'fd-color', 'fd-color-auto', 'fd-note-text'];

function readFeatureForm() {
  return {
    label: $('fd-label').value.trim(),
    type: $('fd-type').value,
    strand: Number($('fd-strand').value),
    start: Number($('fd-start').value),
    end: Number($('fd-end').value),
    color: $('fd-color-auto').checked ? '' : $('fd-color').value,
    note: $('fd-note-text').value.trim(),
  };
}

function fillFeatureForm(f) {
  const auto = !f.stored_color;
  const types = f.types || [];
  const select = $('fd-type');
  select.innerHTML = '';
  // A type the file uses but the list does not offer -- they exist, and
  // the menu must not silently retype the feature on the way past.
  const known = types.some((t) => t.type === f.type);
  for (const t of known ? types : [{ type: f.type, label: f.type }, ...types]) {
    const option = document.createElement('option');
    option.value = t.type;
    option.textContent = t.label;
    select.append(option);
  }
  select.value = f.type;
  $('fd-label').value = f.label === f.type ? '' : f.label;
  $('fd-strand').value = String(f.strand);
  $('fd-start').value = f.display_start;
  $('fd-end').value = f.display_end;
  // The bound comes with the feature rather than from the page: the
  // dialog is then filled from one answer, and cannot offer a span the
  // molecule it is describing does not have.
  $('fd-start').max = f.molecule_length;
  $('fd-end').max = f.molecule_length;
  $('fd-note-text').value = f.note || '';
  $('fd-color-auto').checked = auto;
  $('fd-color').value = auto ? typeColorOf(types, f.type) : expandHex(f.stored_color);
  $('fd-form-error').hidden = true;
  featureForm = { index: f.index, types, wraps: f.wraps_origin };
  featureForm.was = readFeatureForm();
  syncFeatureForm();
}

/** The colour the renderer would give this type, for the swatch. */
function typeColorOf(types, type) {
  const found = (types || []).find((t) => t.type === type);
  return (found && found.color) || '#9aa0a6';
}

/** #abc as #aabbcc: <input type="color"> accepts only the long form. */
function expandHex(value) {
  const code = String(value || '').replace('#', '');
  if (code.length === 3) return '#' + [...code].map((c) => c + c).join('');
  return /^[0-9a-f]{6}$/i.test(code) ? `#${code}` : '#9aa0a6';
}

function syncFeatureForm() {
  if (!featureForm) return;
  const now = readFeatureForm();
  const changed = FD_FIELDS.length
    && JSON.stringify(now) !== JSON.stringify(featureForm.was);
  $('fd-apply').disabled = !changed;
  $('fd-revert').disabled = !changed;
  // With the type's own colour chosen, the swatch follows the menu, so
  // it shows what picking that type would actually do.
  $('fd-color').disabled = $('fd-color-auto').checked;
  if ($('fd-color-auto').checked) {
    $('fd-color').value = typeColorOf(featureForm.types, now.type);
  }
}

async function applyFeatureForm() {
  if (!featureForm) return;
  const now = readFeatureForm();
  const index = featureForm.index;
  const error = $('fd-form-error');
  $('fd-apply').disabled = true;
  await queueEdit(async () => {
    try {
      const data = await postJSON('/api/edit', {
        op: 'feature',
        index,
        label: now.label,
        type: now.type,
        strand: now.strand,
        color: now.color,
        note: now.note,
        // The form is 1-based and inclusive, like the rest of the page;
        // the engine is 0-based half-open. One conversion, here.
        start: now.start - 1,
        end: now.end,
      });
      state.canUndo = data.can_undo;
      adoptRecord(data.record);
      recordEdit(data);
      renderEditWarnings();
      error.hidden = true;
      // Re-read the feature: its length, sequence, colour and warnings
      // are all the server's to state, not this form's to assume.
      await openFeatureDialog(index);
      toast(data.warnings.length
        ? `Updated, with ${data.warnings.length} note`
          + `${data.warnings.length === 1 ? '' : 's'} below.`
        : 'Updated. Ctrl Z undoes it.');
    } catch (err) {
      // Beside the field that caused it, not in a toast that slides away
      // while the person is still looking at the form.
      if (err.message) {
        error.textContent = err.message;
        error.hidden = false;
      }
      syncFeatureForm();
    }
  });
}

async function removeFeature() {
  if (!featureForm) return;
  const index = featureForm.index;
  await queueEdit(async () => {
    try {
      const data = await postJSON('/api/edit', { op: 'delete_feature', index });
      state.canUndo = data.can_undo;
      $('feature-dialog').close();
      state.selectedFeature = null;
      adoptRecord(data.record);
      recordEdit(data);
      renderEditWarnings();
      toast('Annotation removed. Ctrl Z undoes it; the bases are untouched.');
    } catch (err) {
      toast(err.message);
    }
  });
}

function wireFeatureForm() {
  const form = $('fd-form');
  form.addEventListener('input', syncFeatureForm);
  form.addEventListener('change', syncFeatureForm);
  form.addEventListener('submit', (event) => {
    event.preventDefault();
    applyFeatureForm();
  });
  $('fd-revert').addEventListener('click', () => {
    if (featureForm) openFeatureDialog(featureForm.index);
  });
  $('fd-remove').addEventListener('click', removeFeature);
}

/* ── save, discard or cancel ──────────────────────────────────── */

/* Closing an edited molecule is the one place this app can lose work, so
 * it asks a question with three answers rather than a yes/no that treats
 * "I did not mean to click that" and "throw it away" as the same thing. */

function askToSave(title, body) {
  const dialog = $('save-dialog');
  $('sv-title').textContent = title;
  $('sv-body').textContent = body;
  return new Promise((resolve) => {
    const answer = (verdict) => () => { dialog.close(verdict); };
    const buttons = [['sv-save', 'save'], ['sv-discard', 'discard'],
      ['sv-cancel', 'cancel']];
    const wired = buttons.map(([id, verdict]) => {
      const handler = answer(verdict);
      $(id).addEventListener('click', handler);
      return [id, handler];
    });
    dialog.addEventListener('close', () => {
      for (const [id, handler] of wired) {
        $(id).removeEventListener('click', handler);
      }
      // Escape closes with no value, and that means cancel: the safe
      // answer is always the one that keeps the work.
      resolve(dialog.returnValue || 'cancel');
    }, { once: true });
    dialog.returnValue = '';
    dialog.showModal();
  });
}

/* ── the desktop window ───────────────────────────────────────── */

/* The packaged program shows this page in a window of its own, which can
 * do three things a browser tab cannot: ask where to save, open a file
 * that was double-clicked, and ask before the program closes. In a browser
 * there is no bridge and everything below falls back to a download. */
const bridge = () => (window.pywebview && window.pywebview.api
  && window.pywebview.api.save_file ? window.pywebview.api : null);

/** Save through the window's own dialog. The file's name, or null if the
 *  person cancelled. */
async function saveThroughDialog(name, text, kind) {
  const reply = await bridge().save_file(name || 'sequence', text, kind);
  if (reply.error) throw new Error(reply.error);
  return reply.path ? reply.name : null;
}

/** Save one molecule as GenBank through the dialog. Its file name, or
 *  null if cancelled -- and it only counts as saved once it is written. */
async function saveGenbankHere(key, name) {
  const mol = key === null ? '' : `&mol=${key}`;
  const response = await fetch(`/api/export/genbank?draft=1${mol}`);
  const data = await response.json().catch(() => ({ error: 'bad response' }));
  if (!response.ok) throw new Error(data.error || response.statusText);
  const saved = await saveThroughDialog(name, data.text, 'gb');
  if (saved) {
    const told = await fetch(`/api/saved?${mol.slice(1)}`, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ revision: data.revision }),
    });
    if (!told.ok) throw new Error('the file was written, but not noted as saved');
  }
  return saved;
}

/** Open whatever files the program was started with, or handed since. */
window.desktopDrain = async () => {
  if (!bridge()) return;
  for (const file of await bridge().take_files()) {
    if (file.error) toast(file.error);
    else {
      await openInTab(() => postJSON('/api/open', {
        data: file.data, name: file.name, path: file.path,
      }));
    }
  }
};

let quitting = false;

/** The window's close button was pressed with edits not yet saved. */
window.desktopQuit = async () => {
  bridge().closing();
  if (quitting) return;               // already asking
  quitting = true;
  try {
    flushTyping();
    await queueStep(async () => {
      const { molecules } = await getJSON('/api/molecules');
      if (await settleEdits(molecules)) bridge().quit();
    });
  } catch (err) {
    toast(err.message);
  } finally {
    quitting = false;
  }
};

/** Write one molecule to a GenBank file. True once the bytes are out. */
async function saveMolecule(key, name) {
  try {
    if (bridge()) {
      const saved = await saveGenbankHere(key, name);
      if (saved) toast(`Saved ${saved}.`);
      return saved !== null;
    }
    const response = await fetch(`/api/export/genbank?mol=${key}`);
    if (!response.ok) {
      const data = await response.json().catch(() => ({}));
      throw new Error(data.error || response.statusText);
    }
    // Fetched rather than linked, so that the save is known to have
    // happened before the molecule it saved is closed.
    const url = URL.createObjectURL(await response.blob());
    const link = document.createElement('a');
    link.href = url;
    link.download = `${name || 'sequence'}.gb`;
    // In the document, not detached: a detached link is ignored outright
    // by some browsers, and this one has to be known to have happened.
    document.body.append(link);
    link.click();
    link.remove();
    // Not revoked on the next line: the browser has only been handed the
    // URL, and pulling it away before it reads it saves an empty file.
    setTimeout(() => URL.revokeObjectURL(url), 60_000);
    toast(`Saved ${link.download} to your downloads.`);
    return true;
  } catch (err) {
    toast(`Could not save: ${err.message}`);
    return false;
  }
}

/** Ask about any edited molecule among these, and carry out the answer.
 *  Returns false only when the close should not go ahead. */
async function settleEdits(molecules) {
  const edited = molecules.filter((m) => m.edited);
  if (!edited.length) return true;
  const names = edited.map((m) => m.name).join(', ');
  const verdict = await askToSave(
    edited.length === 1 ? `Save ${edited[0].name}?` : 'Save your changes?',
    edited.length === 1
      ? `${edited[0].name} has been edited since it was last saved.`
      : `${names} have been edited since they were last saved.`);
  if (verdict === 'cancel') return false;
  if (verdict === 'discard') return true;
  for (const m of edited) {
    if (!await saveMolecule(m.key, m.name)) return false;
  }
  return true;
}

function escapeHtml(value) {
  const div = document.createElement('div');
  div.textContent = String(value);
  return div.innerHTML;
}

async function copyText(text, what) {
  if (!text) return;
  try {
    // 127.0.0.1 is a secure context, so this is available; the fallback is
    // for anyone who reaches the viewer by some other host name.
    if (navigator.clipboard && window.isSecureContext) {
      await navigator.clipboard.writeText(text);
    } else {
      const box = document.createElement('textarea');
      box.value = text;
      box.style.position = 'fixed';
      box.style.opacity = '0';
      document.body.append(box);
      box.select();
      document.execCommand('copy');
      box.remove();
    }
    toast(`${what} copied — ${bp(text.length)} characters.`);
  } catch (err) {
    toast(`Could not copy: ${err.message}`);
  }
}

/* ── rotating the map ─────────────────────────────────────────── */

/* Drag the map to turn it, so a feature can be brought to the top for a
 * figure. Two things make this behave:
 *
 * While it is moving the browser spins the finished drawing -- instant,
 * and no work per frame -- and only the group holding the molecule and
 * its annotation, so the name in the middle stays put. Once it stops the
 * map is re-rendered at the new angle, which re-runs the label layout:
 * the names come back horizontal and still clear of each other, which
 * spinning the picture alone would not give.
 *
 * The wheel does the same thing without a button held down.
 *
 * A drag that starts on a feature must not also count as a click on it,
 * so the click that follows a real drag is swallowed.
 */
const ROTATE_THRESHOLD = 2;         // degrees before it counts as a drag

const WHEEL_DEGREES = 0.1;          // per pixel of scroll; a notch is ~100
const WHEEL_SETTLE_MS = 180;        // quiet time before the labels re-lay

/* The renderer fits the canvas to the labels, which stack differently at
 * every angle, so a turned map would also zoom a little each time it
 * settled. While it is the same map being turned the frame only ever
 * grows; anything else -- another molecule, other enzymes -- refits it. */
const frame = { of: null, w: 0, h: 0 };

function steadyFrame(svg) {
  const { width, height } = svg.viewBox.baseVal;
  const of = [state.key, state.record.name, state.record.length,
    state.record.features.length, enzymeQuery(),
    state.showOrfs ? state.orfConfidence : ''].join('|');
  if (frame.of !== of) Object.assign(frame, { of, w: 0, h: 0 });
  const w = frame.w = Math.max(frame.w, width);
  const h = frame.h = Math.max(frame.h, height);
  svg.setAttribute('viewBox', `${-w / 2} ${-h / 2} ${w} ${h}`);
  svg.setAttribute('width', w);
  svg.setAttribute('height', h);
}

/** Show the drawn map as if it had been rendered at this angle. */
function spinTo(degrees) {
  const svg = $('map-holder').querySelector('svg[data-backbone]');
  const turning = svg && svg.querySelector('.map-turns');
  if (!turning) return;
  const by = degrees - Number(svg.dataset.rotation);
  if (by) turning.setAttribute('transform', `rotate(${by.toFixed(2)})`);
  else turning.removeAttribute('transform');
}

function wireWheelRotation() {
  let settle = null;
  $('map-holder').addEventListener('wheel', (event) => {
    // Ctrl+wheel zooms: see wireZoom.
    if (event.ctrlKey || !event.deltaY || state.view !== 'circular') return;
    if (!event.currentTarget.querySelector('svg[data-backbone]')) return;
    event.preventDefault();
    if (event.buttons & 1) return;  // already being turned by hand
    // Some browsers report lines or pages rather than pixels.
    const pixels = event.deltaY * ([1, 33, 100][event.deltaMode] || 1);
    state.rotation += Math.max(-30, Math.min(30, pixels * WHEEL_DEGREES));
    spinTo(state.rotation);
    clearTimeout(settle);
    settle = setTimeout(() => setRotation(state.rotation), WHEEL_SETTLE_MS);
  }, { passive: false });
}

function wireRotation() {
  const holder = $('map-holder');
  let origin = null;                // {cx, cy, from, was}
  let turned = 0;

  const angleAt = (event, cx, cy) =>
    Math.atan2(event.clientX - cx, cy - event.clientY) * 180 / Math.PI;

  holder.addEventListener('pointerdown', (event) => {
    if (state.view !== 'circular' || !state.record) return;
    if (event.button !== 0) return;
    if (state.zoom > 1) return;     // dragging a zoomed map moves it instead
    const svg = holder.querySelector('svg[data-backbone]');
    if (!svg) return;
    const box = svg.getBoundingClientRect();
    const cx = box.left + box.width / 2;
    const cy = box.top + box.height / 2;
    origin = { cx, cy, from: angleAt(event, cx, cy), was: state.rotation };
    turned = 0;
  });

  holder.addEventListener('pointermove', (event) => {
    if (!origin) return;
    if (!(event.buttons & 1)) { origin = null; return; }  // released elsewhere
    turned = angleAt(event, origin.cx, origin.cy) - origin.from;
    if (Math.abs(turned) < ROTATE_THRESHOLD) return;
    // Captured only once it is a drag. Capturing on the press sends the
    // click and dblclick to the holder instead of the feature or label
    // under the pointer, and nothing on the map can be clicked.
    if (!holder.hasPointerCapture(event.pointerId)) {
      holder.setPointerCapture(event.pointerId);
    }
    holder.classList.add('rotating');
    spinTo(origin.was + turned);
  });

  const finish = async (event) => {
    if (!origin) return;
    const { was } = origin;
    const moved = Math.abs(turned) >= ROTATE_THRESHOLD;
    origin = null;
    holder.classList.remove('rotating');
    if (holder.hasPointerCapture?.(event.pointerId)) {
      holder.releasePointerCapture(event.pointerId);
    }
    if (!moved) return;
    // The drag was a rotation, not a click on whatever is under the cursor.
    holder.addEventListener('click', (e) => e.stopPropagation(),
      { capture: true, once: true });
    setRotation(was + turned);
  };
  holder.addEventListener('pointerup', finish);
  holder.addEventListener('pointercancel', finish);
}

function setRotation(degrees) {
  state.rotation = Math.round(((degrees % 360) + 360) % 360 * 10) / 10;
  saveUiState();
  syncMenuState();
  if (state.view === 'circular') renderView();
}

/* ── zooming ──────────────────────────────────────────────────── */

/* The two maps zoom differently because they are looked into for different
 * things. The circle is one picture, so it is magnified and scrolled. The
 * linear map is an axis, so zooming asks the renderer for a shorter
 * stretch of it on the same canvas: names keep their size and spread out,
 * and at the far end the bases themselves are written along the axis.
 *
 * state.zoom is the circle's magnification; state.window is the stretch
 * the linear map shows, {first, span} in bases, or null for all of it. */

const CIRCLE_ZOOM_MAX = 12;
const CIRCLE_ZOOM_STEP = 1.4;
const LINEAR_ZOOM_STEP = 2;
const BASE_PX = 16;                 // width of one base, zoomed right in
const LINEAR_MARGIN = 48;           // the renderer's, either side of the axis
const PAN_THRESHOLD = 4;            // pixels before a press counts as a drag

/** Whether the map is a line: a linear molecule is, in either view. */
const showsLine = () => state.record !== null && (state.view === 'linear'
  || (state.view === 'circular' && !state.record.circular));

/** Space for a drawing inside the holder, whether or not it is scrolling. */
function mapRoom() {
  const holder = $('map-holder');
  const pad = getComputedStyle(holder);
  return {
    w: holder.offsetWidth - parseFloat(pad.paddingLeft) - parseFloat(pad.paddingRight),
    h: holder.offsetHeight - parseFloat(pad.paddingTop) - parseFloat(pad.paddingBottom),
  };
}

const linearWidth = () => {
  const holder = $('map-holder');
  // A tall map brings a vertical scrollbar, which takes some of the width.
  return Math.max(300, Math.floor(
    mapRoom().w - (holder.offsetWidth - holder.clientWidth)));
};

/** The fewest bases the linear map will show: enough to read each one. */
const closestSpan = () => Math.min(state.record.length,
  Math.max(10, (linearWidth() - 2 * LINEAR_MARGIN) / BASE_PX));

/** A window that fits the molecule; null once it holds all of it. */
function clampWindow(win) {
  if (!win) return null;
  const n = state.record.length;
  const span = Math.max(closestSpan(), win.span);
  if (span >= n) return null;
  return { span, first: Math.max(0, Math.min(win.first, n - span)) };
}

function windowQuery() {
  state.window = clampWindow(state.window);
  if (!state.window) return '';
  const { first, span } = state.window;
  return `&win_first=${first.toFixed(3)}&win_span=${span.toFixed(3)}`
    + `&win_width=${linearWidth()}`;
}

function syncZoom() {
  const holder = $('map-holder');
  const open = state.record !== null;
  const linear = showsLine();
  const usable = open && state.view !== 'sequence';
  const windowed = usable && linear && state.window !== null;
  const zoomed = usable && !linear && state.zoom > 1;
  holder.classList.toggle('windowed', windowed);
  holder.classList.toggle('zoomed', zoomed);
  const closest = usable && (linear
    ? (state.window ? state.window.span : state.record.length)
      <= closestSpan() + 0.01
    : state.zoom >= CIRCLE_ZOOM_MAX);
  $('btn-zoom-fit').textContent = windowed
    ? `${bp(Math.round(state.window.span))} bp`
    : `${Math.round((zoomed ? state.zoom : 1) * 100)}%`;
  for (const [name, on] of [
    ['in', usable && !closest],
    ['out', windowed || zoomed],
    ['fit', windowed || zoomed],
  ]) {
    $(`btn-zoom-${name}`).disabled = !on;
    $(`mi-zoom-${name}`).disabled = !on;
  }
  syncMapScroll(windowed);
}

/* -- the circle ------------------------------------------------- */

/** Size the drawn circle for the current zoom. */
function sizeCircle(svg) {
  if (state.zoom <= 1) {
    svg.style.width = svg.style.height = '';
    return;
  }
  const { width, height } = svg.viewBox.baseVal;
  const room = mapRoom();
  const fit = Math.min(1, room.w / width, room.h / height) * state.zoom;
  svg.style.width = `${width * fit}px`;
  svg.style.height = `${height * fit}px`;
}

/** What a button zooms on: the selection if it is in sight, or else the
 *  nearest part of the ring, because the middle of the circle is empty. */
function circleFocus(svg) {
  const holder = $('map-holder').getBoundingClientRect();
  const box = svg.getBoundingClientRect();
  const cx = box.left + box.width / 2;
  const cy = box.top + box.height / 2;
  const r = Number(svg.dataset.backbone) * box.width / svg.viewBox.baseVal.width;
  const at = (theta) => ({ x: cx + r * Math.sin(theta), y: cy - r * Math.cos(theta) });
  if (state.selection) {
    const n = state.record.length;
    const middle = state.selection.start + selectionLength() / 2;
    const p = at(2 * Math.PI * middle / n + state.rotation * Math.PI / 180);
    if (p.x >= holder.left && p.x <= holder.right
        && p.y >= holder.top && p.y <= holder.bottom) return p;
  }
  const dx = holder.left + holder.width / 2 - cx;
  const dy = holder.top + holder.height / 2 - cy;
  return at(Math.hypot(dx, dy) < r / 10 ? 0 : Math.atan2(dx, -dy));
}

/** Magnify, holding the point of the map under ``focus`` where it is. */
function zoomCircle(zoom, focus) {
  const holder = $('map-holder');
  const svg = holder.querySelector('svg[data-backbone]');
  if (!svg) return;
  const at = focus || circleFocus(svg);
  const was = svg.getBoundingClientRect();
  const fx = (at.x - was.left) / was.width;
  const fy = (at.y - was.top) / was.height;
  state.zoom = Math.max(1, Math.min(CIRCLE_ZOOM_MAX, zoom));
  if (state.zoom < 1.02) state.zoom = 1;
  syncZoom();
  sizeCircle(svg);
  const now = svg.getBoundingClientRect();
  holder.scrollLeft += now.left + fx * now.width - at.x;
  holder.scrollTop += now.top + fy * now.height - at.y;
}

/* -- the line --------------------------------------------------- */

function zoomLinear(factor, focus) {
  const svg = $('map-holder').querySelector('svg[data-first]');
  if (!svg) return;
  const n = state.record.length;
  const { first, span } = state.window || { first: 0, span: n };
  let base = first + span / 2;
  if (focus) {
    // Measured off the drawing, which may be a redraw behind the window.
    const box = svg.getBoundingClientRect();
    const edge = LINEAR_MARGIN * box.width / svg.viewBox.baseVal.width;
    const across = (focus.x - box.left - edge) / (box.width - 2 * edge);
    base = first + Math.max(0, Math.min(1, across)) * span;
  } else if (state.selection) {
    const middle = state.selection.start + selectionLength() / 2;
    if (middle >= first && middle <= first + span) base = middle;
  }
  const next = Math.max(closestSpan(), span / factor);
  state.window = clampWindow(
    { span: next, first: base - (base - first) * next / span });
  syncZoom();
  redrawLinear();
}

function panLinear(first) {
  if (!state.window) return;
  state.window = clampWindow({ ...state.window, first });
  syncMapScroll(true);
  redrawLinear();
}

/* One redraw at a time, always followed by another if the window has moved
 * meanwhile. Asking on every event would have each reply overtaken by the
 * next request, and nothing drawn until the hand stopped. */
let linearBusy = false;
let linearStale = false;

async function redrawLinear() {
  hideOrfCard();
  linearStale = true;
  if (linearBusy) return;
  linearBusy = true;
  try {
    while (linearStale && showsLine()) {
      linearStale = false;
      await renderView();
    }
  } catch (err) {
    toast(err.message);
  } finally {
    linearBusy = false;
  }
}

let scrollSet = 0;                  // where the page itself put the scrollbar

function syncMapScroll(windowed) {
  const bar = $('map-scroll');
  bar.hidden = !windowed;
  if (!windowed) return;
  const n = state.record.length;
  const { first, span } = state.window;
  // Browsers cap how wide an element can be; a genome would pass it.
  const inner = Math.min(8e6, bar.clientWidth * n / span);
  bar.firstElementChild.style.width = `${inner}px`;
  bar.scrollLeft = first / (n - span) * (inner - bar.clientWidth);
  scrollSet = bar.scrollLeft;
}

/* -- both ------------------------------------------------------- */

function zoomBy(direction, focus, fraction = 1) {
  if (!state.record || state.view === 'sequence') return;
  hideOrfCard();
  if (showsLine()) {
    zoomLinear(LINEAR_ZOOM_STEP ** (direction * fraction), focus);
  } else {
    zoomCircle(state.zoom * CIRCLE_ZOOM_STEP ** (direction * fraction), focus);
  }
}

function zoomToFit() {
  if (!state.record || state.view === 'sequence') return;
  if (showsLine()) {
    state.window = null;
    syncZoom();
    redrawLinear();
  } else {
    zoomCircle(1);
  }
}

/* Pointing at anything on a map lights everything that is that thing: the
 * shape, its name, the leader between them, and -- where the bases are
 * spelled out -- the bases it covers. The renderer gives all of them one
 * key, so this only has to find them; nothing here works out what covers
 * what, which is how a highlight comes to disagree with its map. */
function wireHighlight() {
  const holder = $('map-holder');
  const light = (event) => {
    const on = event.type === 'mouseover' || event.type === 'focusin';
    const part = on && event.target.closest('[data-hl]');
    const key = part ? part.dataset.hl : null;
    for (const lit of holder.querySelectorAll('.lit')) lit.classList.remove('lit');
    if (!key) return;
    for (const el of holder.querySelectorAll(
      `[data-hl="${CSS.escape(key)}"], [data-hl-of="${CSS.escape(key)}"]`)) {
      el.classList.add('lit');
    }
  };
  for (const type of ['mouseover', 'mouseout', 'focusin', 'focusout']) {
    holder.addEventListener(type, light);
  }
}

function wireZoom() {
  const holder = $('map-holder');
  for (const prefix of ['btn', 'mi']) {
    $(`${prefix}-zoom-in`).addEventListener('click', () => zoomBy(1));
    $(`${prefix}-zoom-out`).addEventListener('click', () => zoomBy(-1));
    $(`${prefix}-zoom-fit`).addEventListener('click', zoomToFit);
  }

  holder.addEventListener('wheel', (event) => {
    if (!state.record || holder.hidden) return;
    const unit = [1, 33, 100][event.deltaMode] || 1;
    if (event.ctrlKey || event.metaKey) {
      // Over a map this zooms the map, not the page. A trackpad pinch
      // arrives the same way, as many small steps.
      event.preventDefault();
      const notches = Math.max(-1, Math.min(1, event.deltaY * unit / 100));
      if (notches) {
        zoomBy(-Math.sign(notches), { x: event.clientX, y: event.clientY },
          Math.abs(notches));
      }
      return;
    }
    if (!showsLine() || !state.window) return;
    // A map too tall for its holder keeps the wheel for going down it.
    const tall = holder.scrollHeight > holder.clientHeight + 1;
    const by = event.deltaX
      || (event.shiftKey || !tall ? event.deltaY : 0);
    if (!by) return;
    event.preventDefault();
    panLinear(state.window.first
      + by * unit * state.window.span / (linearWidth() - 2 * LINEAR_MARGIN));
  }, { passive: false });

  // Dragging a zoomed map moves it. The circle still turns under the wheel.
  let drag = null;
  holder.addEventListener('pointerdown', (event) => {
    if (event.button !== 0 || !state.record) return;
    // The holder's own scrollbars.
    const box = holder.getBoundingClientRect();
    if (event.clientX - box.left > holder.clientWidth
        || event.clientY - box.top > holder.clientHeight) return;
    if (!holder.matches('.zoomed, .windowed')) return;
    drag = {
      x: event.clientX, y: event.clientY, moved: false,
      left: holder.scrollLeft, top: holder.scrollTop,
      first: state.window ? state.window.first : 0,
    };
  });
  holder.addEventListener('pointermove', (event) => {
    if (!drag) return;
    if (!(event.buttons & 1)) { stop(event); return; }  // released elsewhere
    const dx = event.clientX - drag.x;
    const dy = event.clientY - drag.y;
    if (!drag.moved && Math.hypot(dx, dy) < PAN_THRESHOLD) return;
    if (!drag.moved) {
      drag.moved = true;
      holder.setPointerCapture(event.pointerId);
      holder.classList.add('panning');
    }
    holder.scrollTop = drag.top - dy;
    if (showsLine()) {
      if (!state.window) return;
      panLinear(drag.first
        - dx * state.window.span / (linearWidth() - 2 * LINEAR_MARGIN));
    } else {
      holder.scrollLeft = drag.left - dx;
    }
  });
  const stop = (event) => {
    if (!drag) return;
    const { moved } = drag;
    drag = null;
    holder.classList.remove('panning');
    if (!moved) return;
    if (holder.hasPointerCapture(event.pointerId)) {
      holder.releasePointerCapture(event.pointerId);
    }
    // The click that ends a drag is not a click on what is under it.
    const swallow = (e) => e.stopPropagation();
    holder.addEventListener('click', swallow, { capture: true, once: true });
    setTimeout(() => holder.removeEventListener('click', swallow, true), 0);
  };
  holder.addEventListener('pointerup', stop);
  holder.addEventListener('pointercancel', stop);

  const bar = $('map-scroll');
  bar.addEventListener('scroll', () => {
    if (!state.window || !state.record || Math.abs(bar.scrollLeft - scrollSet) < 1) return;
    scrollSet = bar.scrollLeft;
    const travel = bar.scrollWidth - bar.clientWidth;
    state.window = clampWindow({
      ...state.window,
      first: bar.scrollLeft / travel * (state.record.length - state.window.span),
    });
    redrawLinear();
  });

  // Both zooms are sized to the holder, so a new size needs a new drawing.
  let width = 0;
  let settle = null;
  new ResizeObserver(() => {
    if (holder.hidden || holder.offsetWidth === width) return;
    width = holder.offsetWidth;
    clearTimeout(settle);
    settle = setTimeout(() => {
      if (!state.record || holder.hidden) return;
      const circle = holder.querySelector('svg[data-backbone]');
      if (showsLine() && state.window) redrawLinear();
      else if (circle) sizeCircle(circle);
      syncZoom();
    }, 150);
  }).observe(holder);

  document.addEventListener('keydown', (event) => {
    if (event.ctrlKey || event.metaKey || event.altKey || holder.hidden) return;
    if (document.querySelector('dialog[open]')
        || event.target.closest('input, select, textarea, [contenteditable]')) return;
    const action = {
      '+': () => zoomBy(1), '=': () => zoomBy(1),
      '-': () => zoomBy(-1), 0: zoomToFit,
    }[event.key];
    if (!action) return;
    event.preventDefault();
    action();
  });
}

/* ── unrolling the plasmid ────────────────────────────────────── */

/* The transition between the circular and linear views is drawn here,
 * in the browser, as a *skeleton*: a backbone and a coloured band per
 * feature, and nothing else. It is not a second map renderer and must
 * never be mistaken for one -- no labels, no cut sites, no arrowheads,
 * no numbers. Its only job is to show, for about half a second, that
 * the two views are the same molecule. The real map, rendered in
 * Python, is what appears at either end.
 *
 * The geometry keeps arc length constant while the radius of curvature
 * grows, which is what "unrolling" means physically. Writing t for the
 * bend (1 = closed circle, →0 = straight), R = R0/t, and a point that
 * sat at angle theta and radius r goes to
 *
 *     alpha = t * (pi - theta)          angle from the molecule's middle
 *     x     = (R + h) * sin(alpha)      where h = r - R0
 *     y     = (R0 - R) + (R + h) * cos(alpha)
 *
 * At t = 1 this is exactly the circular map; as t → 0 it tends to
 * x = R0 * (pi - theta) and y = R0 + h, a straight line with each
 * feature still the same distance off the backbone. The metrics it
 * needs -- R0, band thickness, track spacing -- are read from the
 * rendered SVG, so they are the renderer's numbers, not a copy. */

const MORPH_MS = 560;

function mapMetrics() {
  const svg = $('map-holder').querySelector('svg');
  if (!svg || !svg.dataset.backbone) return state.mapMetrics;
  const tracks = {};
  for (const path of svg.querySelectorAll('.feature[data-track]')) {
    tracks[Number(path.dataset.feature)] = Number(path.dataset.track);
  }
  state.mapMetrics = {
    r0: Number(svg.dataset.backbone),
    thickness: Number(svg.dataset.thickness),
    step: Number(svg.dataset.trackStep),
    rotation: (Number(svg.dataset.rotation) || 0) * Math.PI / 180,
    tracks,
    colors: featureColors(),
  };
  return state.mapMetrics;
}

function bendPoint(theta, h, t, r0) {
  const bend = Math.max(t, 1e-4);
  const radius = r0 / bend;
  const alpha = bend * (Math.PI - theta);
  return [
    (radius + h) * Math.sin(alpha),
    (r0 - radius) + (radius + h) * Math.cos(alpha),
  ];
}

function morphFrame(m, record, t) {
  const n = record.length;
  const parts = [];
  const xs = [];
  const ys = [];

  const sample = (from, to, h, steps) => {
    const points = [];
    for (let i = 0; i <= steps; i++) {
      const pos = from + (to - from) * (i / steps);
      const theta = 2 * Math.PI * (pos / n) + m.rotation;
      const [x, y] = bendPoint(theta, h, t, m.r0);
      points.push(`${x.toFixed(1)},${y.toFixed(1)}`);
      xs.push(x); ys.push(y);
    }
    return points.join(' ');
  };

  parts.push(`<polyline points="${sample(0, n, 0, 240)}" fill="none" `
    + `stroke="#333" stroke-width="1.6"/>`);

  record.features.forEach((feature, index) => {
    const track = m.tracks[index] || 0;
    const h = track * m.step;
    // A feature across the origin is one band drawn past the end, which
    // is exactly how it reads on the circle.
    const end = feature.wraps_origin ? feature.end + n : feature.end;
    const steps = Math.max(2, Math.ceil((end - feature.start) / n * 160));
    parts.push(`<polyline points="${sample(feature.start, end, h, steps)}" `
      + `fill="none" stroke="${m.colors[index] || '#9aa0a6'}" `
      + `stroke-width="${m.thickness}" stroke-opacity="0.9" `
      + `stroke-linecap="butt"/>`);
  });

  const pad = m.thickness + 16;
  const minx = Math.min(...xs) - pad, maxx = Math.max(...xs) + pad;
  const miny = Math.min(...ys) - pad, maxy = Math.max(...ys) + pad;
  return `<svg xmlns="http://www.w3.org/2000/svg" class="morph-svg" `
    + `viewBox="${minx.toFixed(1)} ${miny.toFixed(1)} `
    + `${(maxx - minx).toFixed(1)} ${(maxy - miny).toFixed(1)}">`
    + parts.join('') + '</svg>';
}

const reducedMotion = () =>
  window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;

/** Play the unroll, then resolve.  Resolves at once if it cannot run. */
function playMorph(opening) {
  return new Promise((resolve) => {
    const metrics = mapMetrics();
    if (!metrics || !state.record || reducedMotion()) {
      resolve();
      return;
    }
    const holder = $('map-holder');
    const stage = document.createElement('div');
    stage.className = 'morph-stage';
    holder.innerHTML = '';
    holder.append(stage);

    // requestAnimationFrame stops in a background tab. Without a deadline
    // a user who switches away mid-transition comes back to a map that is
    // still waiting to be drawn, so the animation is given a hard limit
    // and the real map goes up regardless.
    let done = false;
    const finish = () => {
      if (done) return;
      done = true;
      clearTimeout(deadline);
      resolve();
    };
    const deadline = setTimeout(finish, MORPH_MS * 3);

    const started = performance.now();
    const tick = (now) => {
      if (done) return;
      const p = Math.min((now - started) / MORPH_MS, 1);
      // Ease in and out: the ends are where the eye is, so slow there.
      const eased = p < 0.5 ? 2 * p * p : 1 - Math.pow(-2 * p + 2, 2) / 2;
      const t = opening ? 1 - eased * 0.985 : 0.015 + eased * 0.985;
      try {
        stage.innerHTML = morphFrame(metrics, state.record, t);
      } catch (error) {
        // Decoration must never be able to strand the viewer on a blank
        // map: give up on the animation and let the real one be drawn.
        console.error('unroll animation failed', error);
        finish();
        return;
      }
      if (p < 1) {
        requestAnimationFrame(tick);
      } else {
        finish();
      }
    };
    requestAnimationFrame(tick);
  });
}

/* ── menu bar ─────────────────────────────────────────────────── */

function closeMenus() {
  for (const menu of document.querySelectorAll('.menu.open')) {
    menu.classList.remove('open');
    menu.querySelector('.menu-title').setAttribute('aria-expanded', 'false');
  }
}

/* Both menu bars: the page's own, and the one a tool window carries
   because it is fixed over the page's. One function rather than two,
   so a menu cannot come to behave differently depending on which bar
   it is in. */
function wireMenus(bar) {
  if (!bar) return;
  for (const menu of bar.querySelectorAll('.menu')) {
    const title = menu.querySelector('.menu-title');
    title.addEventListener('click', (event) => {
      event.stopPropagation();
      const wasOpen = menu.classList.contains('open');
      closeMenus();
      if (!wasOpen) {
        menu.classList.add('open');
        title.setAttribute('aria-expanded', 'true');
      }
    });
    // Once one menu is open, sliding across the bar should follow, the
    // way a desktop menu bar does. Before that, hover does nothing.
    title.addEventListener('mouseenter', () => {
      if (!bar.querySelector('.menu.open')) return;
      closeMenus();
      menu.classList.add('open');
      title.setAttribute('aria-expanded', 'true');
    });
  }
  // Any choice closes the menu; the action runs on its own listener.
  for (const item of bar.querySelectorAll('.menu-list button')) {
    item.addEventListener('click', closeMenus);
  }
  document.addEventListener('click', closeMenus);
}

/** Enable only what the current state can actually do. */
function syncMenuState() {
  const open = state.record !== null;
  // The ORF chip lives on the map bar rather than in a menu, but it
  // becomes usable at the same moment everything else does.
  syncOrfToggle();
  syncZoom();
  const picked = state.selectedFeature !== null;
  const enable = {
    'btn-export': open, 'btn-export-fasta': open, 'btn-orfs': open,
    'btn-edit': open, 'btn-mutagenesis': open,
    'mi-set-origin': open && state.record.circular,
    'mi-flip': open, 'mi-undo': state.canUndo,
    'btn-traces': open, 'btn-close': open, 'btn-close-all': open,
    'btn-goldengate': open, 'btn-gibson': open,
    'btn-annotate': open, 'btn-design': open,
    'mi-copy-seq': open, 'mi-copy-rc': open,
    'mi-copy-feature': picked, 'mi-feature-seq': picked, 'mi-deselect': picked,
    // The linear map has no angle to turn; the sequence view has no map.
    'mi-rotate-left': open && state.view === 'circular',
    'mi-rotate-right': open && state.view === 'circular',
    'mi-rotate-reset': open && state.view === 'circular' && state.rotation !== 0,
  };
  for (const [id, on] of Object.entries(enable)) {
    const el = $(id);
    if (el) el.disabled = !on || el.classList.contains('soon');
  }
  for (const item of document.querySelectorAll('[data-view]')) {
    item.classList.toggle('on', item.dataset.view === state.view);
  }
  for (const item of document.querySelectorAll('[data-panel]')) {
    item.classList.toggle('on', state.panels[item.dataset.panel]);
  }
}

function applyPanels() {
  const layout = $('layout');
  layout.classList.toggle('hide-left', !state.panels.left);
  layout.classList.toggle('hide-right', !state.panels.right);
  syncMenuState();
}

function markView() {
  /* Only the tabs that choose a view. A .tab without data-view
     belongs to some other group -- the PCR window has one for the
     shape of its map -- and this would clear its mark every time the
     main view changed, leaving a row of tabs with none lit. */
  for (const tab of document.querySelectorAll('.tab[data-view]')) {
    tab.classList.toggle('active', tab.dataset.view === state.view);
  }
}

async function setView(view) {
  if (view === state.view) return;
  const previous = state.view;
  state.view = view;
  markView();
  syncMenuState();
  saveUiState();
  if ((previous === 'circular' && view === 'linear')
      || (previous === 'linear' && view === 'circular')) {
    await playMorph(previous === 'circular');
  }
  await renderView();
}

/* ── session persistence ──────────────────────────────────────── */

const UI_KEY = 'plasmidstudio.ui';

/* The stored state, read once, here, before anything can write over it.
 *
 * It used to be read inside restoreUiState(), which boot() calls after
 * the catalogue has loaded. That was too late: showTool() persists the
 * tool it opens, and the page wires itself -- including the opening
 * call to showTool() -- at script load, which happens before
 * DOMContentLoaded fires and boot() runs. So the defaults were written
 * over the real state, and restoreUiState() then faithfully restored
 * the defaults it had just destroyed. The symptom was "my tab and my
 * ticked enzymes don't come back", which reads like a feature nobody
 * wrote rather than one that was being overwritten a few milliseconds
 * after load. Reading at load makes the restore independent of the
 * order everything else happens in. */
const SAVED_UI = (() => {
  try {
    return JSON.parse(localStorage.getItem(UI_KEY) || 'null');
  } catch (err) {
    return null;    // private browsing, or something else wrote the key
  }
})();

/* The record lives on the server, so a browser reload does not lose it.
 * What the browser does own is the view you were in and the enzymes you
 * had ticked, and losing those on every refresh is its own small
 * annoyance -- so they go in localStorage. The sequence does not: it has
 * no business being written to browser storage. */
function saveUiState() {
  try {
    localStorage.setItem(UI_KEY, JSON.stringify({
      view: state.view,
      panels: state.panels,
      rotation: state.rotation,
      enzymes: [...state.selected],
      enzymeSet: state.enzymeSet,
      tool: state.tool,
      dnaSource: state.dnaSource,
      showOrfs: state.showOrfs,
      orfConfidence: state.orfConfidence,
    }));
  } catch (err) {
    /* private browsing, or storage full: the app works without it */
  }
}

function restoreUiState() {
  const saved = SAVED_UI;
  if (!saved) return;
  if (Array.isArray(saved.enzymes)) state.selected = new Set(saved.enzymes);
  if (saved.panels) Object.assign(state.panels, saved.panels);
  if (Number.isFinite(saved.rotation)) state.rotation = saved.rotation;
  if (typeof saved.dnaSource === 'string') state.dnaSource = saved.dnaSource;
  if (typeof saved.showOrfs === 'boolean') state.showOrfs = saved.showOrfs;
  if (['high', 'medium', 'low'].includes(saved.orfConfidence)) {
    state.orfConfidence = saved.orfConfidence;
  }
  // buyableOnly was the toggle this dropdown replaced. A layout saved
  // before the change still means "show me what I can order".
  if (typeof saved.enzymeSet === 'string' && ENZYME_SETS[saved.enzymeSet]) {
    state.enzymeSet = saved.enzymeSet;
  } else if (saved.buyableOnly === true) {
    state.enzymeSet = 'commercial';
  }
  state.buyableOnly = state.enzymeSet === 'commercial';
  const picker = $('enzyme-set');
  if (picker) picker.value = state.enzymeSet;
  // The remembered tool sets which pane is current, but it does not
  // reopen the workspace: a page that opens into a tool you chose
  // some other day is a page that hides the plasmid you just opened.
  if (saved.tool && TOOL_TITLES[saved.tool]) state.tool = saved.tool;
  if (['circular', 'linear', 'sequence'].includes(saved.view)) {
    state.view = saved.view;
    markView();
  }
}

/** Re-adopt whatever the server still holds open. */
async function restoreRecord() {
  try {
    // Ask /api/about first, which answers 200 whether or not anything is
    // open.  Going straight to /api/record put a red 404 in the console
    // on every fresh load: harmless, caught, and exactly the sort of
    // noise that teaches people to ignore the console.
    const about = await getJSON('/api/about');
    if (!about.open) return;
    enterTab(await getJSON('/api/record'), { rotation: state.rotation });
  } catch (err) {
    // Nothing open, or the server went away between the two calls.
  }
}

async function closeAll() {
  flushTyping();
  await queueStep(async () => {
    try {
      const { molecules } = await getJSON('/api/molecules');
      if (!await settleEdits(molecules)) return;
      await postJSON('/api/close', {});
      showNothingOpen();
    } catch (err) {
      toast(err.message);
    }
  });
}

/** The last tab has gone: back to the start screen. */
function showNothingOpen() {
  state.key = null;
  state.record = null;
  state.selection = null;
  state.selectedFeature = null;
  state.canUndo = false;
  state.zoom = 1;
  state.window = null;
  state.counts = {};
  state.allCounts = null;
  tabViews.clear();
  viewTicket++;                       // a map still on its way is not wanted
  clearEditLog();
  $('record-title').textContent = '';
  $('map-holder').innerHTML = '';
  $('sequence-holder').innerHTML = '';
  showStart();
  $('summary').innerHTML = '';
  $('feature-list').innerHTML = '';
  $('assembly-results').innerHTML = '<p class="muted">Not assembled yet.</p>';
  $('primer-results').innerHTML = '';
  renderEnzymes();
  renderTabs();
  syncMenuState();
}

/* ── the reference library ────────────────────────────────────── */

/* Vectors the user already trusts, read once and turned into things to
 * look for. The window reads the files; the server only ever sees their
 * bytes, the same way opening one works. */

function libRender(data) {
  const note = $('lib-note');
  note.textContent = data.entries
    ? `${data.entries} element${data.entries === 1 ? '' : 's'} known`
      + `${data.files ? ` from ${data.files} file${data.files === 1 ? '' : 's'}` : ''}`
      + `${data.updated ? `, last added ${data.updated.replace('T', ' ')}` : ''}.`
    : 'Nothing added yet — only the built-in elements are recognised.';
  const problems = $('lib-problems');
  problems.innerHTML = (data.problems || [])
    .map((p) => `<p class="lib-problem">Could not read ${escapeHtml(p.file)}:`
      + ` ${escapeHtml(p.why)}</p>`).join('');
  const wrap = $('lib-names-wrap');
  wrap.hidden = !data.names || !data.names.length;
  if (!wrap.hidden) {
    $('lib-names').textContent = data.names.join(' · ')
      + (data.entries > data.names.length ? ' …' : '');
  }
}

async function showLibrary() {
  try {
    libRender(await getJSON('/api/library'));
    const dialog = $('lib-dialog');
    if (!dialog.open) dialog.showModal();
  } catch (err) {
    toast(err.message);
  }
}

async function libAdd(files) {
  if (!files.length) return;
  $('lib-note').textContent = `Reading ${files.length} file`
    + `${files.length === 1 ? '' : 's'}…`;
  try {
    const payload = [];
    for (const file of files) {
      payload.push({
        name: file.name,
        data: toBase64(new Uint8Array(await file.arrayBuffer())),
      });
    }
    const data = await postJSON('/api/library/add', { files: payload });
    libRender(data);
    toast(`Learned ${data.added} element${data.added === 1 ? '' : 's'}.`);
  } catch (err) {
    $('lib-note').textContent = '';
    toast(`Could not read those: ${err.message}`);
  }
}

function wireLibrary() {
  const open = $('open-lib');
  if (open) open.addEventListener('click', showLibrary);
  $('lib-close').addEventListener('click', () => $('lib-dialog').close());
  $('lib-add').addEventListener('click', () => $('lib-input').click());
  $('lib-input').addEventListener('change', (e) => {
    libAdd([...e.target.files]);
    e.target.value = '';
  });
  $('lib-clear').addEventListener('click', async () => {
    try {
      libRender(await postJSON('/api/library/clear', {}));
      toast('The reference library is empty again.');
    } catch (err) {
      toast(err.message);
    }
  });
}

wireLibrary();

/* ═══════════════════════════════════════════════════════════════════
   A newer release
   ═══════════════════════════════════════════════════════════════════

   The program is downloaded from a web page and installed by hand, so
   nothing otherwise tells anyone a fix exists: the copy on disk keeps
   working, keeps being wrong in whatever way it was wrong, and its
   user has no way of finding out short of remembering to look.

   Everything here reads state the background check wrote. The page
   never waits on GitHub to draw itself, and asking on demand is a
   button somebody pressed. */

let release = null;

/** What the last check recorded. Reads a file on the other end; no
    socket is opened to anyone outside this machine. */
async function loadRelease() {
  try {
    release = await getJSON('/api/update');
  } catch (err) {
    release = null;                   // nothing to say is not an error
  }
  renderRelease();
}

function renderRelease() {
  const bar = $('update-bar');
  if (!bar) return;
  /* Put away for this version, not for good: somebody not ready for
     1.1.0 today still wants to hear about 1.2.0. */
  const show = !!(release && release.newer
                  && release.dismissed !== release.latest);
  bar.hidden = !show;
  if (!show) return;
  const version = String(release.latest || '').replace(/^v/, '');
  $('update-say').innerHTML =
    `<strong>PlasmidStudio ${escapeHtml(version)}</strong> is available. `
    + `You are running ${escapeHtml(release.current)}.`;
}

/** The release notes, as they were written on the release. */
function showRelease() {
  if (!release || !release.latest) return;
  const version = String(release.latest).replace(/^v/, '');
  $('up-title').textContent = release.name || `PlasmidStudio ${version}`;
  $('up-sub').textContent =
    `Released ${release.published || 'recently'} · you are running `
    + `${release.current}`;

  /* Built as elements, not as a string of HTML: every line of this
     came down a wire, and the one thing a local page must not do with
     text from a network reply is let it be markup. */
  const box = $('up-notes');
  box.innerHTML = '';
  const notes = (release.notes && release.notes.sections) || [];
  if (!notes.length) {
    const p = document.createElement('p');
    p.className = 'muted';
    p.textContent = 'No notes were written for this release. The release '
      + 'page says what is in it.';
    box.append(p);
  }
  for (const section of notes) {
    if (section.heading) {
      const h = document.createElement('h3');
      h.textContent = section.heading;
      box.append(h);
    }
    const list = document.createElement('ul');
    for (const item of section.items) {
      const li = document.createElement('li');
      li.textContent = item;
      list.append(li);
    }
    box.append(list);
  }
  const more = $('up-more');
  const left = (release.notes && release.notes.more) || 0;
  more.hidden = !left;
  more.textContent = left
    ? `And ${left} more line${left === 1 ? '' : 's'} on the release page.`
    : '';

  const asset = $('up-asset');
  asset.textContent = release.download
    ? `The file is ${release.download.split('/').pop()}.`
    : 'This release has no Windows installer attached; the release page '
      + 'has whatever it does have.';

  const dialog = $('update-dialog');
  if (!dialog.open) dialog.showModal();
}

/** Hand the release page to the real browser.

    Which address that is comes from what the check recorded, on the
    server, checked against the project's own releases. The page does
    not get to name it: a route that opens whatever URL it is handed
    turns a local viewer into a launcher for anyone who can reach it. */
async function getRelease() {
  try {
    await postJSON('/api/update/open', {});
    toast('The release page is open in your browser.');
  } catch (err) {
    toast(err.message || 'could not open the release page');
  }
}

async function dismissRelease() {
  if (!release) return;
  try {
    release = await postJSON('/api/update/dismiss',
                             { version: release.latest });
  } catch (err) {
    release.dismissed = release.latest;     // at least for this session
  }
  renderRelease();
  const dialog = $('update-dialog');
  if (dialog.open) dialog.close();
}

/** Help → Check for updates. The once-a-day interval is there so the
    program is not asking at every launch, not to stop anybody asking. */
async function askAboutRelease() {
  toast('Checking source…');
  try {
    release = await postJSON('/api/update/check', {});
  } catch (err) {
    toast(`Could not ask: ${err.message}`);
    return;
  }
  renderRelease();
  if (release.error) {
    toast(release.error);
  } else if (release.newer) {
    showRelease();
  } else {
    toast(`PlasmidStudio ${release.current} is the latest release.`);
  }
}

function wireRelease() {
  const act = (id, run) => {
    const button = $(id);
    if (button) button.addEventListener('click', run);
  };
  act('update-what', showRelease);
  act('update-get', getRelease);
  act('update-later', dismissRelease);
  act('up-get', getRelease);
  act('up-later', dismissRelease);
  act('up-close', () => $('update-dialog').close());
  act('mi-help-update', askAboutRelease);
}

/* ── about ────────────────────────────────────────────────────── */

async function showAbout() {
  try {
    const a = await getJSON('/api/about');
    $('ab-version').textContent =
      `Version ${a.version} · Python ${a.python} on ${a.platform}`;

    const r = a.rebase || {};
    const unchecked = r.ok === undefined || r.ok === null;
    const bad = !unchecked && !r.ok;
    const verdict = unchecked
      ? 'not yet run on this machine'
      : (r.ok
        ? `${r.agree} of ${a.enzymes.total} verified`
        : `${(r.disagree || 0) + (r.missing || 0)} disagree`);

    // Values are escaped, not interpolated: the record name comes out of
    // somebody's GenBank file, and a file is not a trusted author.
    const rows = [
      ['Dependencies', a.dependencies],
      ['Enzyme table', `${a.enzymes.total} enzymes, ${a.enzymes.unverified} unverified`],
      ['Checked against', a.enzymes.validated_against],
      ['Feature library', a.features
        ? `${a.features.builtin} built-in`
          + (a.features.reference
            ? `, ${a.features.reference} from your reference vectors` : '')
        : '—'],
      ['Last check', r.version ? `REBASE ${r.version} — ${verdict}` : verdict,
        bad ? 'ab-bad' : ''],
      ['Checked on',
        (r.last_validated || '').replace('T', ' ').replace('+00:00', ' UTC') || '—'],
    ];
    /* Whether this copy is the newest one, from the same state the
       bar reads.  Opening About must not make a network request, so
       this is what the last check recorded and says when that was. */
    const u = a.update || {};
    if (u.error) {
      rows.push(['Updates', u.error]);
    } else if (u.newer) {
      rows.push(['Updates',
        `${String(u.latest).replace(/^v/, '')} is available`, 'ab-bad']);
    } else if (u.last_checked) {
      rows.push(['Updates', `${u.current} is the latest release`]);
    } else {
      rows.push(['Updates', 'not yet asked on this machine']);
    }
    if (a.open) {
      rows.push(['Open', `${a.open.name} — ${bp(a.open.length)} bp, `
        + `${a.open.circular ? 'circular' : 'linear'}, ${a.open.features} features`]);
    }
    $('ab-meta').innerHTML = rows
      .map(([k, v, cls]) => `<dt>${escapeHtml(k)}</dt>`
        + `<dd class="${cls || ''}">${escapeHtml(v)}</dd>`)
      .join('');
    $('ab-citation').textContent = a.citation;

    const dialog = $('about-dialog');
    if (!dialog.open) dialog.showModal();
  } catch (err) {
    toast(err.message);
  }
}

/* ── auto-annotation ──────────────────────────────────────────── */

async function autoAnnotate() {
  try {
    const data = await postJSON('/api/annotate', { replace: true });
    adoptRecord(data.record);
    if (data.added === 0) {
      // Finding nothing is a real answer, but it must not be mistaken for
      // "this plasmid has no features".
      toast('No new elements matched. ' + data.library_note);
    } else {
      toast(`Annotated ${data.added} element${data.added === 1 ? '' : 's'}.`);
    }
  } catch (err) {
    toast(err.message);
  }
}

/* ── editing ──────────────────────────────────────────────────── */

function syncEditForm() {
  // Delete takes a range and no bases; insert takes a point and bases.
  const op = $('edit-op').value;
  $('edit-end-label').hidden = op === 'insert';
  const bases = $('edit-bases');
  bases.hidden = op === 'delete';
  bases.placeholder = op === 'insert' ? 'bases to insert' : 'bases to put there';
}

async function applyEdit(payload, { quiet = false } = {}) {
  try {
    const data = await postJSON('/api/edit', payload);
    state.canUndo = data.can_undo;
    adoptRecord(data.record);
    recordEdit(data);
    renderEditWarnings();
    const damage = data.warnings.length;
    // Typing reports only when it broke something: a toast per keystroke
    // would bury the one message that matters.
    if (!quiet) {
      toast(damage
        ? `Done, with ${damage} note${damage === 1 ? '' : 's'} below.`
        : 'Done. No annotation was affected.');
    } else if (damage) {
      toast(`${damage} note${damage === 1 ? '' : 's'} below.`);
    }
    return true;
  } catch (err) {
    toast(err.message);
    return false;
  }
}

/* Every edit's notes, newest first, not just the last one's.
 *
 * A session is a run of small edits, and the note that matters -- "CMV
 * promoter: shortened from 588 to 586 bp" -- used to be wiped by the
 * next keystroke.  By the time somebody looked at the map and wondered,
 * the explanation was gone and there was nothing to scroll back to. */
const editLog = [];
const EDIT_LOG_LIMIT = 40;

function recordEdit(data) {
  editLog.unshift({
    label: data.label || data.operation || 'edit',
    warnings: data.warnings || [],
    at: new Date(),
  });
  editLog.length = Math.min(editLog.length, EDIT_LOG_LIMIT);
}

function clearEditLog() {
  editLog.length = 0;
  renderEditWarnings();
}

function renderEditWarnings() {
  const holder = $('edit-results');
  if (!editLog.length) {
    holder.innerHTML = '<p class="muted">No edits yet.</p>';
    return;
  }
  const quiet = editLog.filter((e) => !e.warnings.length).length;
  const noisy = editLog.filter((e) => e.warnings.length);
  const time = (d) => d.toLocaleTimeString([], { hour12: false });
  const blocks = noisy.map((entry) => `
    <li><span class="muted">${time(entry.at)} · ${escapeHtml(entry.label)}</span>
      <ul class="edit-notes">
        ${entry.warnings.map((w) => `<li>${escapeHtml(w)}</li>`).join('')}
      </ul></li>`).join('');
  const tail = quiet
    ? `<p class="muted">${quiet} other edit${quiet === 1 ? '' : 's'}
       affected no annotation.</p>`
    : '';
  holder.innerHTML = noisy.length
    ? `<ul class="edit-history">${blocks}</ul>${tail}`
    : `<p class="muted">No annotation affected by
       ${editLog.length} edit${editLog.length === 1 ? '' : 's'}.</p>`;
}

function editFromForm() {
  const op = $('edit-op').value;
  const start = Number($('edit-start').value) - 1;     // to 0-based
  const end = Number($('edit-end').value);
  const bases = $('edit-bases').value.trim();

  if (op === 'insert') return { op: 'insert', at: start, bases };
  if (!(end > start)) {
    toast('The “to” position must be after “from”.');
    return null;
  }
  return op === 'delete'
    ? { op: 'delete', start, end }
    : { op: 'replace', start, end, bases };
}

async function undoEdit() {
  try {
    const data = await postJSON('/api/undo', {});
    state.canUndo = data.can_undo;
    adoptRecord(data.record);
    $('edit-results').innerHTML = '';
    toast('Undone.');
  } catch (err) {
    toast(err.message);
  }
}

/* ── mutagenesis ──────────────────────────────────────────────── */

function syncMutagenesisForm() {
  const kind = $('mut-kind').value;
  $('mut-end-label').hidden = kind !== 'deletion';
  const bases = $('mut-bases');
  bases.hidden = kind === 'deletion';
  bases.placeholder = kind === 'insertion' ? 'bases to insert' : 'new bases';
}

function mutationFromForm() {
  const kind = $('mut-kind').value;
  const at = Number($('mut-start').value) - 1;        // to 0-based
  const bases = $('mut-bases').value.trim().toUpperCase();

  if (kind === 'deletion') {
    const end = Number($('mut-end').value);
    if (!(end > at)) {
      toast('The “to” position must be after “at”.');
      return null;
    }
    return { start: at, end, bases: '' };
  }
  if (!bases) {
    toast('Enter the bases to put there.');
    return null;
  }
  // A substitution replaces as many bases as it introduces; an insertion
  // replaces none.
  return {
    start: at,
    end: kind === 'insertion' ? at : at + bases.length,
    bases,
  };
}

async function designMutagenesis() {
  const mutation = mutationFromForm();
  if (!mutation) return;
  const holder = $('mut-results');
  holder.innerHTML = '<p class="muted">Designing…</p>';
  try {
    const data = await getJSON('/api/mutagenesis?'
      + `start=${mutation.start}&end=${mutation.end}`
      + `&bases=${encodeURIComponent(mutation.bases)}`
      + `&strategy=${$('mut-strategy').value}`);
    renderMutagenesis(data);
  } catch (err) {
    holder.innerHTML = '';
    toast(err.message);
  }
}

/* Where else a pair binds.  Rendered for every pair, including clean
 * ones: "checked, one site" and "not checked" are different facts and
 * a blank space says neither.  A pair with a second site must not be
 * presentable without it, which is the whole point of the screen. */
function specificityBlock(spec) {
  if (!spec) {
    return '<div class="meta muted">Second sites: not checked.</div>';
  }
  if (spec.clean) {
    return '<div class="meta ok-inline">✓ One site each, no extra product.</div>';
  }
  const sites = [];
  for (const [side, list] of [['Forward', spec.forward_sites],
                              ['Reverse', spec.reverse_sites]]) {
    for (const site of list) {
      sites.push(`<li class="${site.risk === 'likely' ? 'risk-likely' : ''}">
        ${side}: ${escapeHtml(site.describe)}</li>`);
    }
  }
  for (const product of spec.extra_products) {
    sites.push(`<li class="risk-likely">Also makes ${bp(product.length)} bp
      at ${bp(product.display_start)}..${bp(product.end)}</li>`);
  }
  return `<div class="warn">⚠ Binds elsewhere on this molecule
      <ul class="edit-notes">${sites.join('')}</ul></div>`;
}

function renderMutagenesis(data) {
  const holder = $('mut-results');
  if (!data.designs.length) {
    holder.innerHTML = '<p class="muted">No usable pair; try a different site.</p>';
    return;
  }

  // What the product will be is the question behind the oligos, so it is
  // stated first, damage to features included.
  const product = data.product;
  const damage = product.warnings.length
    ? `<ul class="edit-notes">${product.warnings.map((w) => `<li>${w}</li>`).join('')}</ul>`
    : '';
  const head = `
    <p class="muted">${data.mutation.describe} ·
      product ${bp(product.length)} bp
      (${data.mutation.net_change >= 0 ? '+' : ''}${data.mutation.net_change})</p>
    ${damage}`;

  const blocks = data.designs.map((design, index) => {
    const notes = design.warnings.length
      ? `<div class="warn">⚠ ${design.warnings.join('; ')}</div>` : '';
    return `
      <div class="primer-pair">
        <div class="meta"><strong>Pair ${index + 1}</strong> ·
          ΔTm ${design.tm_difference.toFixed(1)} C ·
          ${bp(design.product_length)} bp product</div>
        ${primerRow(design.forward, 'F')}
        ${primerRow(design.reverse, 'R')}
        ${specificityBlock(design.specificity)}
        ${notes}
      </div>`;
  }).join('');

  holder.innerHTML = head + blocks;
}

/* ── open reading frames ──────────────────────────────────────── */

function orfQueryFromForm() {
  // A blank length means "whatever this molecule's own base composition
  // says is believable" rather than a number typed once and then carried
  // from plasmid to plasmid.
  const raw = $('orf-min-aa').value.trim();
  return {
    min_aa: raw === '' ? 'auto' : Math.max(1, Number(raw) || 50),
    alt_starts: $('orf-alt-starts').checked,
  };
}

async function findOrfs() {
  const query = orfQueryFromForm();
  const holder = $('orf-results');
  holder.innerHTML = '<p class="muted">Searching…</p>';
  try {
    const data = await getJSON(
      `/api/orfs?min_aa=${query.min_aa}&alt_starts=${query.alt_starts ? 1 : 0}`);
    // Remember what was asked, because keeping an ORF identifies it by its
    // place in the list this query produced.  The resolved threshold goes
    // in rather than the word "auto": the two agree today, and pinning the
    // number means they cannot drift apart between the two requests.
    state.orfQuery = { ...query, min_aa: data.min_aa };
    renderOrfs(data);
  } catch (err) {
    holder.innerHTML = '';
    toast(err.message);
  }
}

/* How much a predicted ORF has going for it, as one word.  Length alone
 * does not separate a gene from a long stretch of chance, so the grade
 * carries the reasons with it and the row shows them. */
function orfGrade(orf) {
  const why = (orf.reasons || []).join(' · ');
  return `<span class="orf-grade ${orf.confidence}"
                title="${escapeHtml(why || 'length only')}"
          >${orf.confidence}</span>`;
}

/* The evidence behind the grade, spelled out: the signals a ribosome
 * would need to find this start, and whether the frame runs through
 * anything already annotated. */
function orfEvidence(orf) {
  const bits = [];
  if (orf.rbs && orf.rbs !== 'none') {
    const where = orf.rbs_spacing >= 0 ? ` ${orf.rbs_spacing} bp up` : '';
    bits.push(`<span title="Shine-Dalgarno, ${escapeHtml(orf.rbs_motif)}${where}"
      >${orf.rbs} RBS</span>`);
  }
  if (orf.kozak && orf.kozak !== 'weak') {
    bits.push(`<span title="Kozak context ${escapeHtml(orf.kozak_context)}"
      >${orf.kozak} Kozak</span>`);
  }
  for (const name of orf.in_frame_with || []) {
    bits.push(`<span class="orf-inframe"
      title="Reads in frame through this feature, with no stop before it"
      >in frame with ${escapeHtml(name)}</span>`);
  }
  if (!orf.above_noise) {
    bits.push('<span class="muted" title="Shorter than chance alone would'
      + ' produce in a sequence of this base composition">below noise floor</span>');
  }
  return bits.length ? `<div class="orf-why">${bits.join(' · ')}</div>` : '';
}

function renderOrfs(data) {
  const holder = $('orf-results');
  if (!data.orfs.length) {
    // "None this long" is not "no coding sequence here", and the panel has
    // to say which of the two it means.
    holder.innerHTML = `<p class="muted">No open reading frame of
      ${data.min_aa} aa or more${data.both_strands ? ' on either strand' : ''}.
      ${data.min_aa > data.noise_floor
        ? `Chance alone explains ORFs up to ${data.noise_floor} aa in a sequence
           of this base composition, so a lower threshold will find some.`
        : 'Try a lower threshold.'}</p>`;
    return;
  }

  const rows = data.orfs.map((orf, index) => {
    const strand = orf.strand > 0 ? '+' : '−';
    const wrap = orf.wraps_origin ? ' · crosses the origin' : '';
    const partial = orf.has_stop
      ? ''
      : ' · <span class="warn-inline">no stop in frame</span>';
    const nested = orf.in_frame_starts > 1
      ? ` · ${orf.in_frame_starts} starts in frame` : '';
    return `
      <div class="orf-row">
        <div><strong>${orf.aa_length} aa</strong>
          ${orfGrade(orf)}
          <span class="muted">${bp(orf.display_start)}..${bp(orf.display_end)}${strand}
          · ${orf.start_codon}${nested}${wrap}</span>${partial}
          ${orfEvidence(orf)}</div>
        <label class="orf-pick">
          <input type="checkbox" class="orf-check" value="${index}"
                 aria-label="Keep this ORF">
        </label>
        <button class="btn ghost small" data-keep-orf="${index}">Keep</button>
      </div>`;
  }).join('');

  const more = data.truncated > 0
    ? `<p class="muted">${data.truncated} lower-ranked one${data.truncated === 1 ? '' : 's'}
       not shown.</p>`
    : '';
  // Where the threshold came from, and what it is being measured against.
  // A plasmid's own base composition decides how long a stretch has to be
  // before chance stops explaining it: 100 aa at 30% GC, over 170 at 50%.
  const floor = `<p class="muted orf-floor">Ranked by evidence, not length.
    ${data.min_aa_auto
      ? `Threshold ${data.min_aa} aa, from this molecule's base composition.`
      : `Threshold ${data.min_aa} aa; chance alone explains ORFs up to
         ${data.noise_floor} aa here.`}</p>`;
  // Keeping one ORF almost always means keeping several -- a frame at a
  // time, or everything over a length.  One at a time meant one round
  // trip and one re-search each, and the list jumping under the cursor.
  const bulk = data.orfs.length > 1 ? `
    <div class="orf-bulk">
      <label><input type="checkbox" id="orf-all"> All ${data.orfs.length}</label>
      <button class="btn ghost small" id="btn-keep-orfs" disabled>Keep selected</button>
    </div>` : '';
  holder.innerHTML = floor + bulk + rows + more;

  for (const button of holder.querySelectorAll('[data-keep-orf]')) {
    button.addEventListener('click',
      () => queueEdit(() => keepOrfs([Number(button.dataset.keepOrf)])));
  }

  const checks = [...holder.querySelectorAll('.orf-check')];
  const all = holder.querySelector('#orf-all');
  const keep = holder.querySelector('#btn-keep-orfs');
  const sync = () => {
    const picked = checks.filter((c) => c.checked);
    if (keep) {
      keep.disabled = !picked.length;
      keep.textContent = picked.length > 1
        ? `Keep ${picked.length}` : 'Keep selected';
    }
    if (all) {
      all.checked = picked.length === checks.length && checks.length > 0;
      all.indeterminate = picked.length > 0 && picked.length < checks.length;
    }
  };
  for (const check of checks) check.addEventListener('change', sync);
  if (all) {
    all.addEventListener('change', () => {
      for (const check of checks) check.checked = all.checked;
      sync();
    });
  }
  if (keep) {
    keep.addEventListener('click', () => queueEdit(() => keepOrfs(
      checks.filter((c) => c.checked).map((c) => Number(c.value)))));
  }
}

async function keepOrfs(indexes) {
  if (!state.orfQuery || !indexes.length) return;
  try {
    const data = await postJSON('/api/orfs/keep', {
      indexes,
      min_aa: state.orfQuery.min_aa,
      alt_starts: state.orfQuery.alt_starts,
    });
    adoptRecord(data.record);
    // Adopting the record clears this panel, and somebody keeping one ORF
    // usually means to keep two: run the same search again so the list is
    // still there, now with the kept one drawn on the map behind it.
    await findOrfs();
    // An ORF is a prediction; the feature it becomes says so in its note,
    // and the user should know that is what landed in their file.
    toast(indexes.length === 1
      ? 'Kept as a CDS feature, noted as predicted.'
      : `Kept ${indexes.length} as CDS features, each noted as predicted.`);
  } catch (err) {
    toast(err.message);
  }
}

/* ── primer design ────────────────────────────────────────────── */

async function designPrimers() {
  const start = Math.max(1, Number($('primer-start').value)) - 1;  // to 0-based
  const end = Number($('primer-end').value);
  if (!(end > start)) {
    toast('The end position must be after the start.');
    return;
  }
  const holder = $('primer-results');
  holder.innerHTML = '<p class="muted">Designing…</p>';
  try {
    const data = await getJSON(
      `/api/primers/design?start=${start}&end=${end}&limit=4`
      + `&${conditionsQuery()}`);
    state.primerDesign = { start, end, limit: 4, data };
    renderPrimers(data);
  } catch (err) {
    holder.innerHTML = '';
    toast(err.message);
  }
}

function oligoHtml(primer) {
  // Show the tail in the accent colour: it is the part that does not match
  // the template, and the part people most often get wrong.
  const tail = primer.tail
    ? `<span class="tail">${primer.tail}</span>` : '';
  return tail + primer.seq;
}

function primerRow(primer, label) {
  const tm = primer.tm === null ? 'Tm n/a' : `Tm ${primer.tm.toFixed(1)} C`;
  const warn = primer.warnings.length
    ? `<div class="warn">⚠ ${primer.warnings.join('; ')}</div>` : '';
  return `
    <div class="row">
      <div class="oligo">${label} ${oligoHtml(primer)}</div>
      <div class="meta">${primer.length} nt · ${tm} ·
        GC ${(primer.gc * 100).toFixed(0)}% ·
        clamp ${primer.gc_clamp}/5 ·
        dimer ${primer.self_dimer} · hairpin ${primer.hairpin}</div>
      ${warn}
    </div>`;
}

function renderPrimers(data) {
  const holder = $('primer-results');
  if (!data.pairs.length) {
    holder.innerHTML =
      '<p class="muted">No pair met the constraints. Try a wider region.</p>';
    return;
  }
  holder.innerHTML = data.pairs.map((pair, index) => `
    <div class="primer-pair">
      ${primerRow(pair.forward, 'F')}
      ${primerRow(pair.reverse, 'R')}
      <div class="meta">product ${bp(pair.product_length)} bp ·
        ΔTm ${pair.tm_difference.toFixed(1)} C</div>
      ${specificityBlock(pair.specificity)}
      <button class="btn ghost small" data-keep-primers="${index}"
              title="Draw this pair on the map, as primer features">Add to map</button>
    </div>`).join('')
    + `<p class="muted">${data.conditions}</p>`;
  for (const button of holder.querySelectorAll('[data-keep-primers]')) {
    button.addEventListener('click', () =>
      queueEdit(() => keepPrimers(Number(button.dataset.keepPrimers))));
  }
}

async function keepPrimers(index) {
  const design = state.primerDesign;
  if (!design) return;
  const { start, end, limit, data } = design;
  try {
    const answer = await postJSON('/api/primers/keep', { start, end, limit, index });
    if (!answer.added.length) {
      toast('That pair is already on the map.');
      return;
    }
    adoptRecord(answer.record);
    // Adopting the record clears this panel; the other pairs are still good.
    state.primerDesign = design;
    $('primer-start').value = start + 1;
    $('primer-end').value = end;
    renderPrimers(data);
    toast(`${answer.added.join(' and ')} added to the map.`);
  } catch (err) {
    toast(err.message);
  }
}

/* ── clone check ──────────────────────────────────────────────── */

function readAsBase64(file) {
  return new Promise((resolve, reject) => {
    const reader = new FileReader();
    reader.onerror = () => reject(new Error(`could not read ${file.name}`));
    reader.onload = () => {
      // dataURL is "data:...;base64,XXXX"; keep only the payload.
      const result = String(reader.result);
      resolve(result.slice(result.indexOf(',') + 1));
    };
    reader.readAsDataURL(file);
  });
}

/* A difference is a claim about one base; this is the evidence for it.
 * The window is drawn by the server, like the map, so the peak-to-base
 * arithmetic lives in Python where it is tested.
 *
 * It opens on the main canvas rather than inside the results panel.  The
 * panel is 280px wide and a forty-base window is a thousand, so there it
 * was always a sideways scroll through a letterbox; here a whole window
 * fits and the eye can compare neighbouring peaks, which is the entire
 * reason for looking at a trace. */
const trace = { read: null, at: 0, mark: null, bases: 41 };
const TRACE_MIN = 11;
const TRACE_MAX = 201;

/** Draws the window of peaks held in `trace` into `canvas`, and puts
    what the renderer called it into `title`.

    There were two of these. This one knew about scoped(), so it asked
    for the trace of the molecule whose tab is in front; the copy in
    the clone window did not, and in a session with several plasmids
    open would have drawn peaks from whichever molecule the session
    had last been told about. It also knew to scroll the marked base
    to the middle, which is the whole reason for opening it. */
async function drawTraceInto(canvas, title) {
  if (trace.read === null) return;
  canvas.innerHTML = '<p class="muted">Loading trace…</p>';

  const query = new URLSearchParams({
    read: trace.read, at: trace.at, bases: trace.bases,
  });
  if (trace.mark !== null) query.set('mark', trace.mark);
  try {
    const response = await fetch(scoped(`/api/trace.svg?${query}`));
    if (!response.ok) {
      const data = await response.json().catch(() => ({}));
      throw new Error(data.error || 'the trace could not be drawn');
    }
    canvas.innerHTML = await response.text();
    const svg = canvas.querySelector('svg');
    if (title) {
      title.textContent = svg ? svg.getAttribute('aria-label')
                              : 'Sanger trace';
    }
    const markX = svg && svg.dataset.markX;
    if (markX) {
      // Put the base that was clicked in the middle of the visible strip.
      canvas.scrollLeft = Number(markX) - canvas.clientWidth / 2;
    }
  } catch (err) {
    canvas.innerHTML = `<p class="muted">${escapeHtml(err.message)}</p>`;
    if (title) title.textContent = '';
  }
}

/* ── wiring ───────────────────────────────────────────────────── */

function init() {
  $('btn-open').addEventListener('click', () => $('file-input').click());
  $('file-input').addEventListener('change', (e) => {
    openFiles([...e.target.files]);
    e.target.value = '';
  });


  $('btn-demo').addEventListener('click',
    () => openInTab(() => getJSON('/api/demo')));

  $('btn-export').addEventListener('click',
    () => exportMolecule(state.key, state.record.name, 'gb'));
  $('btn-export-fasta').addEventListener('click',
    () => exportMolecule(state.key, state.record.name, 'fasta'));

  $('btn-annotate').addEventListener('click', () => queueEdit(autoAnnotate));
  $('btn-design').addEventListener('click', designPrimers);
  $('btn-orfs').addEventListener('click', findOrfs);

  $('edit-op').addEventListener('change', syncEditForm);
  $('mut-kind').addEventListener('change', syncMutagenesisForm);
  $('btn-mutagenesis').addEventListener('click', designMutagenesis);
  $('btn-edit').addEventListener('click', () => {
    const payload = editFromForm();
    if (payload) queueEdit(() => applyEdit(payload));
  });
  $('mi-undo').addEventListener('click', () => queueEdit(undoEdit));
  $('mi-flip').addEventListener('click',
    () => queueEdit(() => applyEdit({ op: 'reverse_complement' })));
  $('mi-set-origin').addEventListener('click', () => {
    // Renumbering is a change to the molecule's coordinates, not to the
    // view, so it goes through the same edit path as everything else and
    // can be undone the same way.
    if (!state.selection) {
      toast('Click the base to start from, in the Sequence view, first.');
      return;
    }
    const origin = state.selection.start % state.record.length;
    queueEdit(() => applyEdit({ op: 'set_origin', origin }));
  });

  // Traces opened from the File menu land in the Clone check window.
  // They used to render into a pane of the right-hand panel, from a
  // second copy of the same work that knew nothing of coverage, of
  // pasted reads, or of which construct you meant to check against.
  // The Tools menu offered that pane under the same name, so "Clone
  // check" appeared twice and one of the two only said to use the
  // File menu.
  $('btn-traces').addEventListener('click', () => $('trace-input').click());
  $('trace-input').addEventListener('change', (e) => {
    if (e.target.files.length) {
      openWorkspace('cc');
      ccAdd(e.target.files);
      ccRun();
    }
    e.target.value = '';
  });

  const dialog = $('feature-dialog');
  $('fd-close').addEventListener('click', () => dialog.close());
  dialog.addEventListener('close', () => { featureForm = null; });
  wireFeatureForm();
  $('fd-copy').addEventListener('click',
    () => copyText(dialog.dataset.bases, 'Sequence'));
  $('fd-copy-protein').addEventListener('click',
    () => copyText(dialog.dataset.protein, 'Protein'));
  // Clicking the backdrop closes it. The dialog element itself is the
  // event target when the click lands outside its content box.
  dialog.addEventListener('click', (event) => {
    if (event.target === dialog) dialog.close();
  });

  $('enzyme-filter').addEventListener('input', renderEnzymes);

  for (const chip of document.querySelectorAll('.chip')) {
    chip.addEventListener('click', () => applyPreset(chip.dataset.preset));
  }

  // The tabs and the View menu are two handles on one piece of state.
  // data-view on the selector, not just .tab: another tab group would
  // otherwise call setView(undefined) on every click, which is a way
  // out of whatever window it is in.
  for (const tab of document.querySelectorAll('.tab[data-view]')) {
    tab.addEventListener('click', () => setView(tab.dataset.view));
  }
  for (const item of document.querySelectorAll('[data-view]')) {
    item.addEventListener('click', () => setView(item.dataset.view));
  }

  // -- File ---------------------------------------------------------
  $('btn-close').addEventListener('click', () => closeTab(state.key));
  $('btn-close-all').addEventListener('click', closeAll);
  wireTabs();

  // -- Edit ---------------------------------------------------------
  $('mi-copy-seq').addEventListener('click', async () => {
    const data = await getJSON('/api/sequence');
    copyText(data.bases, 'Sequence');
  });
  $('mi-copy-rc').addEventListener('click', async () => {
    const data = await getJSON('/api/sequence');
    copyText(reverseComplement(data.bases), 'Reverse complement');
  });
  $('mi-copy-feature').addEventListener('click', async () => {
    const f = await getJSON(`/api/feature?index=${state.selectedFeature}`);
    copyText(f.bases, `${f.label} sequence`);
  });
  $('mi-feature-seq').addEventListener('click',
    () => openFeatureDialog(state.selectedFeature));
  $('mi-deselect').addEventListener('click', () => {
    if (state.selectedFeature !== null) selectFeature(state.selectedFeature);
  });

  // -- View ---------------------------------------------------------
  for (const item of document.querySelectorAll('[data-panel]')) {
    item.addEventListener('click', () => {
      const side = item.dataset.panel;
      state.panels[side] = !state.panels[side];
      applyPanels();
      saveUiState();
    });
  }

  // -- About --------------------------------------------------------
  // Reached from Help, where the rest of the reading is.  It used to
  // have a title of its own at the end of the bar as well, which meant
  // the same dialog had two doors a thumb's width apart.
  $('ab-close').addEventListener('click', () => $('about-dialog').close());
  $('about-dialog').addEventListener('click', (event) => {
    if (event.target === $('about-dialog')) $('about-dialog').close();
  });

  // -- turning the map ----------------------------------------------
  for (const item of document.querySelectorAll('[data-turn]')) {
    item.addEventListener('click', () =>
      setRotation(state.rotation + Number(item.dataset.turn)));
  }
  $('mi-rotate-reset').addEventListener('click', () => setRotation(0));

  wireMenus($('menubar'));
  wireMenus($('ws-menubar'));
  wireRelease();
  syncEditForm();   // the form starts on Insert, which has no "to"
  syncMutagenesisForm();
  wireShortcuts();
  wireRotation();
  wireWheelRotation();
  wireZoom();
  wireHighlight();
  applyPanels();
  boot();
}

function reverseComplement(bases) {
  const pair = {
    A: 'T', T: 'A', G: 'C', C: 'G', U: 'A', N: 'N',
    R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K',
    B: 'V', V: 'B', D: 'H', H: 'D',
  };
  let out = '';
  for (let i = bases.length - 1; i >= 0; i--) {
    const base = bases[i].toUpperCase();
    out += pair[base] || 'N';
  }
  return out;
}

function wireShortcuts() {
  document.addEventListener('keydown', (event) => {
    if (event.key === 'Escape') {
      closeMenus();
      return;                       // let <dialog> handle its own Escape
    }
    if (!event.ctrlKey && !event.metaKey) return;
    if (event.altKey || event.shiftKey) return;
    const actions = {
      o: () => $('btn-open').click(),
      // Inside a window the File menu is behind it, and its Export
      // would be about whichever tab happens to be in front rather
      // than the molecule the window is working on.
      s: () => {
        if (openWorkspaceName && $('ws-export')
            && !$('ws-export').disabled) { $('ws-export').click(); return; }
        if (state.record) $('btn-export').click();
      },
      1: () => setView('circular'),
      2: () => setView('linear'),
      3: () => setView('sequence'),
      z: () => { if (state.canUndo) queueEdit(undoEdit); },
    };
    const action = actions[event.key.toLowerCase()];
    if (!action) return;
    event.preventDefault();         // Ctrl+S must not save the page
    action();
  });
}

/* Order matters: the catalogue sets the default enzyme selection, the
 * stored UI state overrides it, and only then is the record -- which the
 * server has been holding across the reload -- put back on screen. */
async function boot() {
  try {
    await loadEnzymes();
  } catch (err) {
    toast(err.message);
  }
  // Before loadDnaSources, so a stored choice is the one the picker shows
  // selected rather than being overwritten by the default.
  restoreUiState();
  try {
    await loadDnaSources();
  } catch (err) {
    toast(err.message);
  }
  renderEnzymes();
  applyPanels();
  // Not awaited: whether a newer release exists has nothing to do with
  // the molecule coming up, and the window must not wait on it.
  loadRelease();
  await restoreRecord();
  syncMenuState();
  // Last, so the window opens onto a molecule that is already there
  // rather than onto empty pickers it would have to fill again.
  await followTheAddress();
  // The bridge arrives on its own schedule, before or after this point.
  if (bridge()) window.desktopDrain();
  else {
    window.addEventListener('pywebviewready', () => window.desktopDrain(),
      { once: true });
  }
}

/** Put the UI where the address says it should be.

    Driven by the first load and by the browser's Back and Forward,
    so it opens and closes windows without recording anything: the
    entry it is answering is already in the history. */
async function followTheAddress() {
  const [which, tool] = workspaceFromHash(location.hash);
  if (which === openWorkspaceName
      && (which !== 'tool' || state.tool === tool)) return;
  followingHistory = true;
  try {
    if (!which) {
      if (openWorkspaceName) closeWorkspace();
    } else if (which === 'tool') {
      // A window asking for a molecule that is not open has nothing
      // to work on, and an empty one is worse than none.
      if (state.record) showTool(tool);
    } else if (which === 'help' || state.record) {
      await openWorkspace(which);
    }
  } finally {
    followingHistory = false;
  }
}

window.addEventListener('popstate', () => { followTheAddress(); });

/* ── going from one window to the next ───────────────────────────

   The window covers the menu bar, so Back was the only way out and
   every move from one tool to another went home and came out again.

   The list is read off the menu buttons themselves, not written out
   a second time here: a tool added to a menu appears in this list,
   one removed disappears from it, and the two cannot come to
   disagree about what exists. Clicking the entry is what the menu
   entry does, so there is one path into each window, not two. */
function workspaceJumpTargets() {
  const seen = new Set();
  const out = [];
  for (const sel of ['#open-dd', '#open-rc', '#open-pcr',
                     '#open-pd', '#open-cc',
                     '.menu-list button[data-tool]']) {
    for (const button of document.querySelectorAll(sel)) {
      if (button.disabled) continue;
      const tool = button.dataset.tool;
      // Two menu entries open the assembly window, one under each
      // method name, so the entry here is named for the window it
      // opens: listing it as "Gibson Assembly" would be half of
      // what going there gets you.
      const label = tool
        ? (TOOL_TITLES[tool] || button.textContent.trim())
        : (button.textContent || '').replace(/…$/, '').trim();
      const key = button.id || `tool:${tool}`;
      if (!label || seen.has(key)) continue;
      seen.add(key);
      out.push({ key, label, button });
    }
  }
  return out;
}

/** Which jump entry the open window corresponds to, so the list
    reads as where you are rather than as a menu of elsewhere. */
function currentJumpKey(which) {
  if (which === 'tool') return `tool:${state.tool}`;
  return { dd: 'open-dd', rc: 'open-rc', pcr: 'open-pcr',
           pd: 'open-pd', cc: 'open-cc' }[which] || '';
}

function fillWorkspaceJump(which) {
  const select = $('ws-goto');
  if (!select) return;
  const here = currentJumpKey(which);
  const targets = workspaceJumpTargets();
  select.innerHTML = '';
  // Help is a window but not a tool, and nothing in the list would
  // lead back to it; it is reached from its own menu.
  if (!here) {
    const none = document.createElement('option');
    none.value = '';
    none.textContent = WORKSPACES[which] ? WORKSPACES[which].title : '—';
    select.append(none);
  }
  for (const target of targets) {
    const option = document.createElement('option');
    option.value = target.key;
    option.textContent = target.label;
    option.selected = target.key === here;
    select.append(option);
  }
  select.disabled = !targets.length;
}

function wireWorkspaceJump() {
  const select = $('ws-goto');
  if (!select) return;
  select.addEventListener('change', () => {
    const target = workspaceJumpTargets()
      .find(t => t.key === select.value);
    // The menu entry's own handler, so there is no second way in
    // that could fall behind what the menu does.
    if (target) target.button.click();
  });
}

document.addEventListener('DOMContentLoaded', init);

/* ═══════════════════════════════════════════════════════════════════
   Start screen, paste flow, and the Tools menu
   ═══════════════════════════════════════════════════════════════════ */

/* ── which tool is in front of you ──────────────────────────────── */

const TOOL_TITLES = {
  primers: 'Primer design',
  pcr: 'PCR product',
  inspect: 'Inspect an oligo',
  mutagenesis: 'Mutagenesis primers',
  assembly: 'Golden Gate & Gibson',
  orfs: 'Open reading frames',
  edit: 'Edit sequence',
  clone: 'Clone check',
};

/* Tools that read the enzyme selection, and so need the list beside
   them in the window -- the same list, moved, not a second one,
   because two pickers over one state is how they end up disagreeing.

   Empty now. The digest table and the gel were the two, and both are
   panels of the digest workspace, which has a picker of its own. The
   machinery stays because naming a tool here is all the next one
   that needs it would take.

   Declared beside the titles, and not down with the workspace code
   that uses it: the page wires itself at script load and that wiring
   marks the current tool, which runs before a const declared further
   down has been initialised. */
const TOOLS_NEEDING_ENZYMES = new Set();

// Which pane is current before anyone has chosen one. It opens
// nothing; it only decides what the Action menu has a tick beside.
state.tool = 'primers';

/* Which tool is current, without putting it on the screen. The page
   wires itself at load and has to mark the remembered tool then; it
   must not open a window, because a page that opens into a tool you
   chose some other day hides the plasmid you just opened. */
function markTool(name) {
  if (!TOOL_TITLES[name]) return false;
  state.tool = name;
  for (const item of document.querySelectorAll('button[data-tool]')) {
    item.classList.toggle('on', item.dataset.tool === name);
  }
  return true;
}

function showTool(name) {
  if (HELD_BACK.tools.includes(name)) return;
  if (!markTool(name)) return;
  // Every tool opens in the full-screen shell, the way double
  // digestion does. A tool squeezed into a side column next to a map
  // and a sequence is a tool you squint at.
  openToolWorkspace(name);
  saveUiState();
}

/* ── the start screen ───────────────────────────────────────────── */

function setEmptyState(empty) {
  // With nothing open, a 652-row enzyme list, an empty tool panel and a
  // provenance banner about a table nobody is using are all answers to
  // questions the person has not asked yet. The canvas is the choice.
  $('layout').classList.toggle('empty-state', empty);
  // On the body, not on the banner: renderBanner() assigns className
  // wholesale, so a class set here would be wiped the next time the
  // enzyme catalogue loaded.
  document.body.classList.toggle('no-record', empty);
  // The note is only on screen with a molecule open, and it is ten
  // seconds of being read that it gets, not ten seconds of sitting
  // behind the start screen.
  if (empty) clearTimeout(bannerTimer); else startBannerClock();
}

function showStart() {
  setEmptyState(true);
  $('start-screen').hidden = false;
  $('paste-screen').hidden = true;
  $('map-holder').hidden = true;
  $('sequence-holder').hidden = true;
  // Fetched each time rather than once: the list is about what has
  // been opened, and that changes while the program is running.
  loadRecent();
}

/* ── the recent list ──────────────────────────────────────────────
 *
 * The last ten constructs opened, kept by the server in a small
 * SQLite file. A start screen whose only offer is "open a file" asks
 * you to go and find, in a folder, the thing you had open an hour
 * ago.
 */

/** "4 minutes ago" -- which is the only part of a timestamp that is
 *  being asked about here. */
function sinceWhen(seconds) {
  const gap = Math.max(0, Date.now() / 1000 - seconds);
  if (gap < 60) return 'just now';
  for (const [limit, per, unit] of [
    [3600, 60, 'minute'],
    [86400, 3600, 'hour'],
    [604800, 86400, 'day'],
  ]) {
    if (gap >= limit) continue;
    const n = Math.floor(gap / per);
    return `${n} ${unit}${n === 1 ? '' : 's'} ago`;
  }
  // Past a week the day itself is more use than "23 days ago".
  return new Date(seconds * 1000).toLocaleDateString();
}

async function loadRecent() {
  const block = $('recent-block');
  const list = $('recent-list');
  if (!block || !list) return;
  let entries = [];
  try {
    entries = (await getJSON('/api/recent')).recent || [];
  } catch {
    // A recent list is a convenience. Failing to fetch it is not worth
    // a message over the one thing the screen is actually for.
    block.hidden = true;
    return;
  }
  drawRecent(entries);
}

function drawRecent(entries) {
  const block = $('recent-block');
  const list = $('recent-list');
  list.innerHTML = '';
  block.hidden = !entries.length;
  if (!entries.length) return;

  for (const entry of entries) {
    const row = document.createElement('li');
    row.className = 'recent-row';

    const open = document.createElement('button');
    open.type = 'button';
    open.className = 'recent-open';
    open.dataset.id = String(entry.id);

    const name = document.createElement('span');
    name.className = 'recent-name';
    name.textContent = entry.name;
    // The path when the opening knew one, which a file picked in a
    // browser never does -- it does not tell the page where it was.
    if (entry.path) name.title = entry.path;

    const about = document.createElement('span');
    about.className = 'recent-about';
    about.textContent =
      `${entry.length.toLocaleString()} bp `
      + `${entry.circular ? 'circular' : 'linear'}`
      + (entry.features
         ? ` · ${entry.features} feature${entry.features === 1 ? '' : 's'}`
         : '')
      + ` · ${sinceWhen(entry.opened_at)}`;

    open.append(name, about);
    open.addEventListener('click', () => openRecent(entry.id));
    row.append(open);

    const drop = document.createElement('button');
    drop.type = 'button';
    drop.className = 'recent-drop';
    drop.title = `Forget ${entry.name}`;
    drop.setAttribute('aria-label', `Forget ${entry.name}`);
    drop.textContent = '×';
    drop.addEventListener('click', async (event) => {
      event.stopPropagation();
      try {
        drawRecent((await postJSON('/api/recent/forget',
                                   { id: entry.id })).recent || []);
      } catch (err) {
        toast(err.message);
      }
    });
    row.append(drop);
    list.append(row);
  }
}

function openRecent(id) {
  return openInTab(() => postJSON('/api/recent/open', { id }));
}

function wireRecent() {
  const clear = $('recent-clear');
  if (!clear) return;
  clear.addEventListener('click', async () => {
    try {
      drawRecent((await postJSON('/api/recent/forget',
                                 { all: true })).recent || []);
    } catch (err) {
      toast(err.message);
    }
  });
}

wireRecent();

function hideStart() {
  setEmptyState(false);
  $('start-screen').hidden = true;
  $('paste-screen').hidden = true;
}

/* ── the paste flow ─────────────────────────────────────────────── */

// What the user pasted and what the server made of it. Kept here rather
// than re-sent and re-parsed on every click: the preview and the open
// must agree about which record index means which sequence, and the only
// way to be sure is for both to work from the same text.
const paste = { text: '', records: [], chosen: 0, circular: null };

function openPaste() {
  hideStart();
  setEmptyState(!state.record);
  $('start-screen').hidden = true;
  $('paste-screen').hidden = false;
  $('paste-step-1').hidden = false;
  $('paste-step-2').hidden = true;
  $('paste-error').hidden = true;
  $('paste-text').focus();
  updatePasteStat();
}

function closePaste() {
  if (state.record) {
    hideStart();
    renderView();
  } else {
    showStart();
  }
}

function updatePasteStat() {
  const text = $('paste-text').value;
  // Count only what would survive the parse, so the number shown is the
  // number of bases you will get, not the number of characters you have.
  const bases = text.replace(/^>.*$/gm, '').replace(/[\s\d]+/g, '').length;
  $('paste-stat').textContent = text.trim()
    ? `${bp(bases)} base${bases === 1 ? '' : 's'}`
    : '';
  $('paste-read').disabled = !text.trim();
}

async function readPaste() {
  const text = $('paste-text').value;
  const button = $('paste-read');
  button.disabled = true;
  button.textContent = 'Reading…';
  $('paste-error').hidden = true;
  try {
    const data = await postJSON('/api/paste/preview', { text });
    paste.text = text;
    paste.records = data.records;
    paste.chosen = 0;
    paste.circular = null;
    renderPasteReview();
    $('paste-step-1').hidden = true;
    $('paste-step-2').hidden = false;
  } catch (err) {
    const box = $('paste-error');
    box.textContent = err.message;
    box.hidden = false;
  } finally {
    button.disabled = false;
    button.textContent = 'Read sequence';
    updatePasteStat();
  }
}

function renderPasteReview() {
  const record = paste.records[paste.chosen];
  if (!record) return;

  // The chooser only when there is a choice to make.
  const choice = $('paste-choice');
  choice.hidden = paste.records.length < 2;
  if (paste.records.length > 1) {
    const list = $('paste-records');
    list.innerHTML = '';
    paste.records.forEach((r, i) => {
      const li = document.createElement('li');
      const button = document.createElement('button');
      button.className = 'paste-record' + (i === paste.chosen ? ' on' : '');
      button.innerHTML =
        `<span class="pr-name"></span><span class="pr-meta muted"></span>`;
      button.querySelector('.pr-name').textContent = r.name;
      button.querySelector('.pr-meta').textContent =
        `${bp(r.length)} bp · ${(r.gc_fraction * 100).toFixed(1)}% GC`
        + ` · ${r.components.length} component${r.components.length === 1 ? '' : 's'}`;
      button.addEventListener('click', () => {
        paste.chosen = i;
        paste.circular = null;
        renderPasteReview();
      });
      li.append(button);
      list.append(li);
    });
  }

  $('paste-title').textContent = record.name;
  const dl = $('paste-summary');
  dl.innerHTML = '';
  const rows = [
    ['Length', `${bp(record.length)} bp`],
    ['GC content', `${(record.gc_fraction * 100).toFixed(1)}%`],
    ['Annotated features', String(record.feature_count)],
    ['Reading frames', String(record.orf_count)],
  ];
  if (record.description) rows.splice(1, 0, ['Description', record.description]);
  for (const [k, v] of rows) {
    const dt = document.createElement('dt'); dt.textContent = k;
    const dd = document.createElement('dd'); dd.textContent = v;
    dl.append(dt, dd);
  }

  renderPasteComponents(record);

  // Topology: pre-select only when the paste actually said so. A FASTA
  // header can carry [topology=circular]; bare bases cannot, and guessing
  // on their behalf is how a linear fragment gets drawn as a plasmid.
  paste.circular = record.topology_known ? record.circular : paste.circular;
  $('paste-topology-note').textContent = record.topology_known
    ? 'The FASTA header said circular, so that is pre-selected. Change it if it is wrong.'
    : 'Nothing in the paste says which this is, so there is no default. Pick one.';
  for (const card of document.querySelectorAll('.topo-card')) {
    const isCircular = card.dataset.topology === 'circular';
    card.classList.toggle('on', paste.circular !== null
      && paste.circular === isCircular);
  }
  $('paste-topology-chosen').textContent = paste.circular === null
    ? 'Choose circular or linear to continue.'
    : `Will open as ${paste.circular ? 'circular' : 'linear'}.`;
  $('paste-open').disabled = paste.circular === null;
}

function renderPasteComponents(record) {
  const list = $('paste-components');
  list.innerHTML = '';
  $('paste-count').textContent = record.components.length
    ? `· ${record.components.length}` : '';

  if (!record.components.length) {
    $('paste-components-note').textContent =
      'Nothing recognised, and no reading frame long enough to list. The '
      + 'sequence opens all the same. File → Reference vectors… '
      + 'teaches it the elements your own constructs are made of.';
    return;
  }
  $('paste-components-note').textContent =
    'Found in the feature library and by reading frames, largest first. '
    + 'A reading frame is a run of codons, not an identified gene. An '
    + 'element matched at less than 100% says so when you open it.';

  for (const c of record.components) {
    const li = document.createElement('li');
    li.className = 'paste-component';
    const dot = document.createElement('span');
    dot.className = `pc-dot style-${c.style || 'misc'}`;
    const name = document.createElement('span');
    name.className = 'pc-name';
    name.textContent = c.label;
    const detail = document.createElement('span');
    detail.className = 'pc-detail muted';
    detail.textContent = c.detail;
    const where = document.createElement('span');
    where.className = 'pc-where muted';
    where.textContent = c.wraps_origin
      ? `${bp(c.display_start)}…${bp(c.display_end)} (wraps)`
      : `${bp(c.display_start)}…${bp(c.display_end)}`;
    li.append(dot, name, detail, where);
    list.append(li);
  }
}

async function openPasted() {
  const button = $('paste-open');
  button.disabled = true;
  button.textContent = 'Opening…';
  try {
    const record = await openInTab(
      () => postJSON('/api/paste/open', {
        text: paste.text,
        index: paste.chosen,
        circular: paste.circular,
      }),
      // A circular molecule wants the circular map; a linear one does not.
      { view: paste.circular ? 'circular' : 'linear' });
    if (record) toast(`${record.name} · ${bp(record.length)} bp`);
  } catch (err) {
    toast(err.message);
  } finally {
    button.disabled = false;
    button.textContent = 'Open the map';
  }
}

/* ── PCR ────────────────────────────────────────────────────────── */

function warnBlock(text) {
  const div = document.createElement('div');
  div.className = 'warn';
  div.textContent = text;
  div.hidden = !text;
  return div;
}

/* ── PCR ──────────────────────────────────────────────────────────

   Three answers, side by side, because each one changes how you read
   the others: what comes out of the tube, how many bands that is, and
   whether each primer sits where you think it does.

   The last of those is the one no number can give you. A mismatch
   four bases from the 3' end kills the reaction; the same mismatch
   four bases from the 5' end does nothing at all. "2 mismatches"
   cannot tell those apart, so the window draws the oligo against the
   template instead and lets you look. */

const PCR_WAIT = 350;        // ms of quiet before asking the server
const PCR_CLAMP = 5;         // 3' bases marked as the end that primes

let pcrTimer = null;
let pcrData = null;
let pcrShown = 0;            // which product the diagram is drawing
let pcrView = 'circular';    // which shape the map is drawn in
let pcrFocus = '';           // '', 'fwd' or 'rev': what the line is zoomed to
let pcrLadder = '';          // the marker lane, once anyone chooses one

function pcrKey() {
  return $('pcr-molecule') ? $('pcr-molecule').value : '';
}

/* Digits as well as whitespace: sequences are pasted out of papers
   and order confirmations with their positions down the margin, and
   the numbers are not bases. */
function pcrOligo(id) {
  const el = $(id);
  return el ? el.value.replace(/[\s\d]/g, '').toUpperCase() : '';
}

/* What the oligo is called. A primer in a freezer has a name, and
   that name is how it is asked for, written in a notebook and read
   off a map. "Forward" is a fallback and not an answer: with two
   pairs under consideration it tells you nothing about which one you
   are looking at. */
function pcrName(which) {
  const el = $(`pcr-${which}-name`);
  const given = el ? el.value.trim() : '';
  return given || (which === 'fwd' ? 'Forward' : 'Reverse');
}

function pcrAsk() {
  clearTimeout(pcrTimer);
  pcrTimer = setTimeout(pcrRun, PCR_WAIT);
}

async function pcrStrip(which) {
  const box = $(`pcr-${which}-strip`);
  if (!box) return;
  const seq = pcrOligo(`pcr-${which}`);
  box.className = 'oligo-strip';
  if (!seq) { box.textContent = ''; return; }
  const key = pcrKey();
  try {
    const d = await getJSON(
      `/api/primers/inspect?seq=${encodeURIComponent(seq)}`
      + (key ? `&key=${encodeURIComponent(key)}` : '')
      + `&${conditionsQuery()}`);
    if (!d.ok) {
      box.classList.add('bad');
      box.textContent = d.why;
      return;
    }
    /* No melting temperature here on purpose. Which part of an oligo
       anneals is not known until it has been laid against a
       template, and a tailed cloning primer's full-length Tm is the
       number that gets a PCR designed at the wrong temperature. The
       annealing diagram quotes the one that means something. */
    const bits = [`${seq.length} nt`, `${Math.round(d.gc * 100)}% GC`];
    if (d.hairpin >= 4) bits.push(`hairpin ${d.hairpin}`);
    if (d.self_dimer >= 5) bits.push(`self-dimer ${d.self_dimer}`);
    box.textContent = bits.join(' · ');
  } catch (err) {
    box.classList.add('bad');
    box.textContent = err.message;
  }
}

async function pcrRun() {
  const forward = pcrOligo('pcr-fwd');
  const reverse = pcrOligo('pcr-rev');
  pcrStrip('fwd');
  pcrStrip('rev');

  const molecule = $('pcr-molecule') && $('pcr-molecule').selectedOptions[0];
  $('ws-sub').textContent = molecule ? molecule.textContent : '';

  if (!forward || !reverse) {
    pcrData = null;
    pcrIdle(!forward && !reverse
      ? 'Paste a forward and a reverse primer.'
      : 'One primer so far. A PCR needs both.');
    return;
  }

  const key = pcrKey();
  try {
    pcrData = await getJSON(
      `/api/pcr?forward=${encodeURIComponent(forward)}`
      + `&reverse=${encodeURIComponent(reverse)}`
      + (key ? `&key=${encodeURIComponent(key)}` : '')
      + `&${conditionsQuery()}`);
  } catch (err) {
    /* A primer that binds in a thousand places refuses rather than
       returning a shortened list, and the refusal is the answer. */
    pcrData = null;
    pcrIdle('');
    pcrSay('bad', err.message);
    return;
  }
  pcrShown = 0;
  renderPcr();
}

function pcrIdle(message) {
  /* The map stays, with nothing marked on it. It is the molecule you
     are about to amplify, and a blank panel where a plasmid was reads
     as "no molecule" rather than "no primers yet". */
  syncPcrFocus();
  drawPcrMap(null);
  for (const id of ['pcr-gel', 'pcr-ladder-why']) {
    const box = $(id);
    if (box) box.innerHTML = '';
  }
  for (const id of ['pcr-ribbon', 'pcr-anneal', 'pcr-products']) {
    const box = $(id);
    if (!box) continue;
    box.innerHTML = '';
    if (!message) continue;
    const p = document.createElement('p');
    p.className = 'muted small';
    p.textContent = message;
    box.append(p);
  }
  const verdict = $('pcr-verdict');
  if (verdict) { verdict.hidden = true; verdict.textContent = ''; }
  syncPcrKeep();
  syncWorkspaceSave();
}

function pcrSay(tone, text) {
  const box = $('pcr-verdict');
  if (!box) return;
  box.className = `pcr-verdict ${tone}`;
  box.textContent = text;
  box.hidden = !text;
}

function renderPcr() {
  if (!pcrData) return;
  const products = pcrData.products || [];
  if (!products.length) {
    pcrIdle('');
    pcrSay('bad', 'No product. Neither primer pairs with the other in '
      + 'an orientation that would amplify anything on this molecule.');
    return;
  }
  const shown = products[Math.min(pcrShown, products.length - 1)];
  const slips = shown.forward.mismatches + shown.reverse.mismatches;

  if (products.length > 1) {
    pcrSay('bad', `${products.length} products. More than one band is a `
      + `smear or the wrong insert, whichever you were less expecting.`);
  } else if (slips) {
    pcrSay('warn', `One product, ${bp(shown.length)} bp — but the primers `
      + `sit over ${slips} mismatch${slips === 1 ? '' : 'es'}.`);
  } else {
    pcrSay('ok', `One product, ${bp(shown.length)} bp.`);
  }

  renderPcrProducts(products);
  renderPcrGel();
  renderPcrRibbon(shown);
  renderPcrAnneal(shown);
  syncPcrFocus();
  syncPcrKeep();
  syncWorkspaceSave();
  drawPcrMap(shown);
}

/* The same picture the digest window draws, from the same function.
   A band can hold more than one product -- two within 2% of each
   other run together, which is exactly the case where the gel will
   not tell you there are two -- so clicking one shows the first of
   them and the list beside it says the rest. */
function renderPcrGel() {
  const box = $('pcr-gel');
  const why = $('pcr-ladder-why');
  const choose = $('pcr-ladder');
  if (!box || !pcrData) return;
  const bands = pcrData.gel || [];
  if (!bands.length) {
    box.innerHTML = '';
    if (why) why.textContent = '';
    if (choose) choose.innerHTML = '';
    return;
  }

  const choices = pcrData.ladder.choices;
  if (choose && choose.options.length !== choices.length) {
    choose.innerHTML = '';
    for (const l of choices) {
      const option = document.createElement('option');
      option.value = l.name;
      option.textContent = l.name;
      choose.append(option);
    }
  }
  /* The suggested marker until somebody picks one, and then theirs:
     re-suggesting on every keystroke would move the lane out from
     under a reader who had chosen. */
  const wanted = pcrLadder || pcrData.ladder.name;
  const ladder = choices.find(l => l.name === wanted) || choices[0];
  if (choose) choose.value = ladder.name;
  if (why) {
    why.textContent = pcrLadder ? ladder.note : pcrData.ladder.why;
  }

  drawGel(box, {
    ladder,
    markerLane: shortLadder(ladder.name),
    sampleLane: 'PCR',
    sample: bands.map(b => ({
      size: b.size,
      count: b.products,
      lengths: b.lengths,
      // Not "lit": that is the digest window's word for what the
      // pointer is on, and it is red. This is which band you are
      // reading, which is not a warning about anything.
      cls: b.index.includes(pcrShown) ? 'is-on' : '',
      label: `${b.size.toLocaleString()} bp`
        + (b.products > 1 ? ` \u00d7${b.products}` : ''),
    })),
    // By position in `bands`, not from the drawn band: drawGel is
    // handed what to draw and knows nothing of products.
    pick: (i) => { pcrShown = bands[i].index[0]; renderPcr(); },
  });
}

/* The pair as arrows, and the amplicon as the selected span. Both are
   machinery the maps already have -- a primer is drawn the same way
   whether it was saved to the record or typed a second ago, and the
   selection band is the same one the sequence view uses -- so the
   circular and the linear map get this for free and cannot disagree
   about it.

   The span is the template coordinates, not the product's: the tails
   are in the amplicon and are nowhere on the molecule, so drawing
   them here would claim the plasmid has bases it does not. It is an
   amplicon and not a selection, so it rides a bar clear of the
   features -- a band on the backbone is four pixels of edge showing
   round whatever gene it crosses. */
/* The oligo's bases in left-to-right order along the top strand, so
   the renderer can stand each one over the base it pairs with
   without knowing anything about strands. A forward primer already
   reads that way; a reverse one is written 3'-to-5' across the page,
   so it is reversed. Only the annealing stretch: a tail pairs with
   nothing, and a letter over a base it does not touch is a lie about
   the template. */
function pcrLetters(binding) {
  return binding.strand > 0
    ? binding.primer
    : [...binding.primer].reverse().join('');
}

/* How wide a stretch to show when zoomed to one primer. Wide enough
   to see what it sits in, narrow enough that the renderer still draws
   letters -- past about one base per 7 pixels it stops, and a zoom
   that lands just the wrong side of that shows nothing it promised. */
function pcrZoomSpan(binding, width) {
  const roomy = Math.floor((width - 110) / 7);
  return Math.max(24, Math.min(binding.annealed + 40, roomy));
}

async function drawPcrMap(product) {
  const box = $('pcr-map');
  if (!box) return;
  const key = pcrKey();
  if (!key) { box.innerHTML = ''; return; }
  const linear = pcrView === 'linear';
  const parts = [`/api/map?key=${encodeURIComponent(key)}`,
                 `&linear=${linear ? 1 : 0}`];
  if (product) {
    parts.push(`&amp_start=${product.start}&amp_end=${product.end}`);
    for (const [side, which] of [['forward', 'fwd'], ['reverse', 'rev']]) {
      const b = product[side];
      parts.push('&primer=' + encodeURIComponent(
        `${b.start}:${b.end}:${b.strand}:${pcrLetters(b)}:${pcrName(which)}`));
    }
    if (linear && pcrFocus) {
      const b = product[pcrFocus === 'fwd' ? 'forward' : 'reverse'];
      const width = Math.max(300, box.clientWidth || 900);
      const span = pcrZoomSpan(b, width);
      const first = Math.max(0, (b.start + b.annealed / 2) - span / 2);
      parts.push(`&win_first=${first.toFixed(3)}&win_span=${span.toFixed(3)}`
               + `&win_width=${width}`);
    }
  }
  try {
    const res = await fetch(parts.join(''));
    box.innerHTML = await res.text();
  } catch (err) {
    box.textContent = String(err.message || err);
  }
}

/* The zoom row names the primers, so it has to be relabelled when
   they are named, and hidden on the circle where it means nothing. */
function syncPcrFocus() {
  const row = $('pcr-focus');
  if (!row) return;
  row.hidden = pcrView !== 'linear';
  for (const [id, which] of [['pcr-focus-fwd', 'fwd'],
                             ['pcr-focus-rev', 'rev']]) {
    const button = $(id);
    if (button) button.textContent = pcrName(which);
  }
  for (const button of row.querySelectorAll('[data-pcrfocus]')) {
    button.classList.toggle('active', button.dataset.pcrfocus === pcrFocus);
  }
}

/* The band picked above, as a molecule. Everything this window knows
   about the product -- the tails, the primers, the features that came
   along -- is in the record, so the next window starts where this one
   finished rather than from a pasted string. */
async function keepAmplicon(thenExport) {
  const chosen = wsMolecule();
  const forward = pcrOligo('pcr-fwd'), reverse = pcrOligo('pcr-rev');
  const note = $('pcr-keep-note');
  if (!pcrData || !pcrData.products.length || !chosen
      || !forward || !reverse) return;
  const route = `/api/pcr/save?forward=${encodeURIComponent(forward)}`
    + `&reverse=${encodeURIComponent(reverse)}`
    + `&key=${encodeURIComponent(chosen.key)}`
    + `&product=${pcrShown}`
    + `&fname=${encodeURIComponent(pcrName('fwd'))}`
    + `&rname=${encodeURIComponent(pcrName('rev'))}`
    + `&${conditionsQuery()}`;
  const opened = await openInTab(() => getJSON(route));
  if (!opened) return;
  await refreshWorkspaceMolecules();
  if (note) {
    note.textContent = `Opened as "${opened.name}" in a tab of its own. `
      + 'Close this window to see it.';
  }
  if (thenExport) await exportMolecule(opened.key, opened.name, 'gb');
}

function syncPcrKeep() {
  const ready = !!(pcrData && pcrData.products
                   && pcrData.products.length > pcrShown);
  for (const id of ['pcr-open', 'pcr-download']) {
    const button = $(id);
    if (button) button.disabled = !ready;
  }
  const note = $('pcr-keep-note');
  if (note && !ready) note.textContent = '';
}

function renderPcrProducts(products) {
  const box = $('pcr-products');
  box.innerHTML = '';
  products.forEach((p, i) => {
    const row = document.createElement('button');
    row.type = 'button';
    row.className = 'pcr-product' + (i === pcrShown ? ' is-on' : '');
    row.setAttribute('aria-pressed', String(i === pcrShown));
    const head = document.createElement('b');
    head.textContent = `${bp(p.length)} bp`;
    const where = document.createElement('span');
    where.className = 'muted';
    where.textContent = `${bp(p.display_start)}…${bp(p.end)}`;
    row.append(head, where);
    row.addEventListener('click', () => { pcrShown = i; renderPcr(); });
    box.append(row);
  });
}

/* The amplicon as a bar: tails at the ends in their own colour,
   because they are in the product and not on the plasmid, and the
   features that came along drawn where they land on the product
   rather than where they sit on the molecule. */
function renderPcrRibbon(product) {
  const box = $('pcr-ribbon');
  box.innerHTML = '';
  const total = product.length;
  const bar = document.createElement('div');
  bar.className = 'pcr-bar';

  const piece = (cls, from, width, title) => {
    const el = document.createElement('div');
    el.className = cls;
    el.style.left = `${(from / total) * 100}%`;
    el.style.width = `${(width / total) * 100}%`;
    if (title) el.title = title;
    return el;
  };

  const fwd = product.forward.tail, rev = product.reverse.tail;
  bar.append(piece('pcr-body', 0, total));
  if (fwd) bar.append(piece('pcr-tail', 0, fwd,
    `5' tail on the forward primer, ${fwd} nt — in the product, not on `
    + `the template`));
  if (rev) bar.append(piece('pcr-tail', total - rev, rev,
    `5' tail on the reverse primer, ${rev} nt — in the product, not on `
    + `the template`));
  for (const f of product.features) {
    bar.append(piece('pcr-feat', f.start, f.end - f.start,
      `${f.label} (${f.type})`));
  }
  box.append(bar);

  const caption = document.createElement('p');
  caption.className = 'pcr-caption muted small';
  const parts = [`${bp(product.length)} bp`,
                 `${bp(product.display_start)}…${bp(product.end)} on the template`,
                 `${Math.round(product.gc * 100)}% GC`];
  caption.textContent = parts.join(' · ');
  box.append(caption);

  if (product.features.length) {
    const carried = document.createElement('p');
    carried.className = 'muted small';
    carried.textContent = 'Carries: '
      + product.features.map(f => f.label).join(', ');
    box.append(carried);
  }
  if (product.broken.length) {
    /* Half a CDS in an amplicon is the thing you want to be told, and
       it is invisible on a gel. */
    box.append(warnBlock(
      `Cut through: ${product.broken.join(', ')}. The amplicon has part `
      + `of ${product.broken.length === 1 ? 'it' : 'each'}, not all.`));
  }
}

function renderPcrAnneal(product) {
  const box = $('pcr-anneal');
  box.innerHTML = '';
  box.append(annealBlock(pcrName('fwd'), product.forward,
                         product.forward_tm));
  box.append(annealBlock(pcrName('rev'), product.reverse,
                         product.reverse_tm));
}

function annealBlock(side, binding, tm) {
  const wrap = document.createElement('div');
  wrap.className = 'anneal';

  const head = document.createElement('div');
  head.className = 'anneal-head';
  const name = document.createElement('b');
  name.textContent = side;
  const facts = document.createElement('span');
  facts.className = 'muted';
  const bits = [
    `${bp(binding.display_start)}…${bp(binding.end)} `
    + `${binding.strand > 0 ? '+' : '−'}`,
    `${binding.annealed} nt annealed`,
    `Tm ${tm.toFixed(1)} °C`,
  ];
  if (binding.tail) bits.push(`${binding.tail} nt tail`);
  facts.textContent = bits.join(' · ');
  head.append(name, facts);
  wrap.append(head);

  const grid = document.createElement('div');
  grid.className = 'anneal-grid';

  const pad = '\u00a0'.repeat(binding.tail);
  const miss = new Set(binding.mismatch_at);
  const n = binding.primer.length;

  const row = (cls, label, lead, bases, tiesOf) => {
    const line = document.createElement('div');
    line.className = `anneal-line ${cls}`;
    const mark = document.createElement('span');
    mark.className = 'anneal-end';
    mark.textContent = label;
    line.append(mark);
    if (lead) {
      const t = document.createElement('span');
      t.className = cls === 'is-primer' ? 'anneal-tail' : 'anneal-pad';
      t.textContent = lead;
      line.append(t);
    }
    for (let i = 0; i < n; i += 1) {
      const el = document.createElement('span');
      const bad = miss.has(i);
      el.className = 'anneal-base'
        + (bad ? ' is-off' : '')
        + (i >= n - PCR_CLAMP ? ' is-clamp' : '');
      el.textContent = tiesOf ? (bad ? '\u00a0' : '|') : bases[i];
      line.append(el);
    }
    return line;
  };

  grid.append(row('is-primer', "5'", binding.tail_seq, binding.primer, false));
  grid.append(row('is-ties', '\u00a0', pad, binding.primer, true));
  grid.append(row('is-template', '\u00a0', pad, binding.template, false));
  wrap.append(grid);

  const foot = document.createElement('p');
  foot.className = 'anneal-foot muted small';
  /* The 3' end is on the right for both primers, because both rows
     read along the oligo. That is the whole reason the reverse one
     is not shown against the top strand. */
  const where = `The boxed ${PCR_CLAMP} on the right are the 3' end, `
    + `where the polymerase starts.`;
  foot.textContent = binding.mismatch_at.length
    ? `${binding.mismatch_at.length} mismatch`
      + `${binding.mismatch_at.length === 1 ? '' : 'es'}, `
      + `${binding.exact_3prime} exact bases at the 3' end. ${where}`
    : `Perfect over all ${n}. ${where}`;
  wrap.append(foot);
  return wrap;
}

function wirePcrWindow() {
  for (const id of ['pcr-fwd', 'pcr-rev']) {
    const el = $(id);
    if (el) el.addEventListener('input', pcrAsk);
  }
  /* A name changes what is drawn, not what is predicted, so it
     redraws from the answer in hand rather than asking again. */
  for (const id of ['pcr-fwd-name', 'pcr-rev-name']) {
    const el = $(id);
    if (el) el.addEventListener('input', () => {
      syncPcrFocus();
      if (pcrData) renderPcr();
    });
  }
  const molecule = $('pcr-molecule');
  if (molecule) molecule.addEventListener('change', pcrRun);

  const swap = $('pcr-swap');
  if (swap) {
    swap.addEventListener('click', () => {
      // The name belongs to the oligo, so it travels with it.
      for (const pair of [['pcr-fwd', 'pcr-rev'],
                          ['pcr-fwd-name', 'pcr-rev-name']]) {
        const f = $(pair[0]), r = $(pair[1]);
        [f.value, r.value] = [r.value, f.value];
      }
      pcrRun();
    });
  }
  const shownProduct = () => {
    const products = pcrData && pcrData.products;
    return products && products.length
      ? products[Math.min(pcrShown, products.length - 1)] : null;
  };
  for (const tab of document.querySelectorAll('[data-pcrview]')) {
    tab.addEventListener('click', () => {
      pcrView = tab.dataset.pcrview;
      for (const other of document.querySelectorAll('[data-pcrview]')) {
        other.classList.toggle('active', other === tab);
      }
      syncPcrFocus();
      drawPcrMap(shownProduct());
    });
  }
  const ladder = $('pcr-ladder');
  if (ladder) {
    ladder.addEventListener('change', () => {
      pcrLadder = ladder.value;
      renderPcrGel();
    });
  }
  for (const tab of document.querySelectorAll('[data-pcrfocus]')) {
    tab.addEventListener('click', () => {
      pcrFocus = tab.dataset.pcrfocus;
      syncPcrFocus();
      drawPcrMap(shownProduct());
    });
  }

  const clear = $('pcr-clear');
  if (clear) {
    clear.addEventListener('click', () => {
      for (const id of ['pcr-fwd', 'pcr-rev',
                        'pcr-fwd-name', 'pcr-rev-name']) {
        $(id).value = '';
      }
      pcrRun();
    });
  }
}

/* ── Golden Gate and Gibson ─────────────────────────────────────── */

async function runAssembly(kind) {
  const box = $('assembly-results');
  box.innerHTML = '<p class="muted">Assembling…</p>';
  const url = kind === 'goldengate'
    ? `/api/goldengate?enzyme=${encodeURIComponent($('gg-enzyme').value.trim() || 'BsaI')}`
    : `/api/gibson?min_overlap=${$('gib-overlap').value || 15}&${enzymeQuery()}`;
  try {
    const data = await getJSON(url);
    box.innerHTML = '';
    if (data.error) { box.append(warnBlock(data.error)); return; }
    const products = data.products || [];
    if (!products.length) {
      const p = document.createElement('p');
      p.className = 'muted';
      p.textContent = data.note || 'No product.';
      box.append(p);
      return;
    }
    const ul = document.createElement('ul');
    ul.className = 'result-list';
    for (const a of products) {
      const li = document.createElement('li');
      const head = document.createElement('div');
      head.className = 'rl-head';
      head.textContent = `${bp(a.length)} bp ${a.circular ? 'circular' : 'linear'}`;
      const meta = document.createElement('div');
      meta.className = 'rl-meta muted';
      meta.textContent = a.describe || '';
      li.append(head, meta);
      ul.append(li);
    }
    box.append(ul);
  } catch (err) {
    box.innerHTML = '';
    box.append(warnBlock(err.message));
  }
}

/* ── wiring ─────────────────────────────────────────────────────── */

function wireNewUi() {
  $('start-open').addEventListener('click', () => $('file-input').click());
  $('start-paste').addEventListener('click', openPaste);
  $('start-demo').addEventListener('click', () => $('btn-demo').click());
  $('btn-paste').addEventListener('click', openPaste);

  $('paste-text').addEventListener('input', updatePasteStat);
  $('paste-read').addEventListener('click', readPaste);
  $('paste-cancel').addEventListener('click', closePaste);
  $('paste-back').addEventListener('click', () => {
    $('paste-step-2').hidden = true;
    $('paste-step-1').hidden = false;
  });
  $('paste-open').addEventListener('click', openPasted);
  for (const card of document.querySelectorAll('.topo-card')) {
    card.addEventListener('click', () => {
      paste.circular = card.dataset.topology === 'circular';
      renderPasteReview();
    });
  }

  /* Menu items only. The tool panes carry data-tool too, and a
     listener on those made every click inside a pane re-open the
     pane's own window -- harmless while a pane only ever lived in
     that window, and a way out of any other that shows one. */
  for (const item of document.querySelectorAll('button[data-tool]')) {
    item.addEventListener('click', () => showTool(item.dataset.tool));
  }
  $('tool-menu-hint').addEventListener('click', () => {
    const tools = [...document.querySelectorAll('.menu-title')]
      .find((b) => b.textContent.trim() === 'Action');
    if (tools) tools.click();
  });

  $('btn-goldengate').addEventListener('click', () => runAssembly('goldengate'));
  $('btn-gibson').addEventListener('click', () => runAssembly('gibson'));

  wirePcrWindow();

  markTool(state.tool);
  if (!state.record) showStart();
}

wireNewUi();

/* ═══════════════════════════════════════════════════════════════════
   Enzyme dialog

   Double-click a cut site on either map. The question being answered
   is "what is this thing and what will it do to my DNA", which is four
   questions: how it cuts, what ends it leaves, where it cuts here, and
   what to set the reaction up with.
   ═══════════════════════════════════════════════════════════════════ */

/** Group a run of bases into readable blocks of ten. */
function enzymeMeta(d) {
  const rows = [];
  rows.push(['Recognition site', `${d.site} · ${d.site_length} bp`]);
  rows.push(['Ends left', d.overhang_seq
    ? `${d.end_type} · ${d.overhang_seq}`
    : d.end_type]);
  if (d.type_iis) {
    rows.push(['Type', 'Type IIS — cuts outside its recognition site, '
      + 'so the overhang is whatever sequence it lands in']);
  }
  const shape = [];
  if (d.palindromic) shape.push('palindromic');
  if (d.degenerate) shape.push('degenerate site');
  if (shape.length) rows.push(['Site', shape.join(', ')]);
  rows.push(['Available from', d.suppliers.length
    ? d.suppliers.join(', ')
    : 'no supplier on record — this one exists in the literature '
      + 'but is not sold']);
  if (d.organism) rows.push(['Isolated from', d.organism]);
  if (d.isoschizomers.length) {
    // Long enough to be a wall of names on a prototype like BamHI, and
    // the question behind it is "what can I use instead", which the
    // first few answer as well as all ninety.
    const iso = d.isoschizomers;
    rows.push(['Same site', iso.slice(0, 8).join(', ')
      + (iso.length > 8 ? ` and ${iso.length - 8} more` : '')]);
  }
  if (d.blocked_by.length) {
    rows.push(['Blocked by', `${d.blocked_by.join(', ')} methylation`]);
  }
  if (d.supplier_note) rows.push(['Supplier', d.supplier_note]);
  rows.push(['Data', d.curated
    ? `hand-checked against ${d.source}`
    : `read from ${d.source}, not reviewed by hand`]);
  return rows;
}

const VERDICTS = {
  cut: ['cuts anyway', 'ok'],
  blocked: ['blocked', 'bad'],
  'some blocked': ['blocked at some sites', 'bad'],
  impaired: ['impaired', 'warn'],
  'some impaired': ['impaired at some sites', 'warn'],
  variable: ['varies by site', 'warn'],
};

function renderEnzymeMethylation(box, d) {
  const m = d.methylation;
  const section = document.createElement('div');
  section.className = 'ed-sub';
  const title = document.createElement('h4');
  title.textContent = 'Methylation';
  section.append(title);

  if (!m.tested.length) {
    const p = document.createElement('p');
    p.className = 'muted';
    p.textContent = 'No methylation system has been tested against this '
      + 'enzyme, so nothing is known either way.';
    section.append(p);
    box.append(section);
    return;
  }

  const list = document.createElement('ul');
  list.className = 'ed-verdicts';
  for (const { system, verdict } of m.tested) {
    const [text, tone] = VERDICTS[verdict] || [verdict, 'warn'];
    const li = document.createElement('li');
    const name = document.createElement('span');
    name.className = 'vd-system';
    name.textContent = system;
    const tag = document.createElement('span');
    tag.className = `vd vd-${tone}`;
    tag.textContent = text;
    li.append(name, tag);
    list.append(li);
  }
  section.append(list);

  const note = document.createElement('p');
  note.className = 'muted small';
  note.textContent = m.note;
  section.append(note);
  box.append(section);
}

function renderEnzymeBuffers(d) {
  const box = $('ed-buffers');
  box.innerHTML = '';
  const b = d.buffers;
  if (!b.known) {
    // Not a stub and not an apology: the honest answer, with the reason,
    // because a guessed buffer is a failed digest or star activity at
    // the bench and a plausible-looking wrong number is worse than a
    // blank. If the enzyme's methylation sensitivity IS known, that is
    // a reaction condition and it gets said here too.
    const p = document.createElement('p');
    p.className = 'muted';
    p.textContent = b.why;
    box.append(p);
  } else {
    const dl = document.createElement('dl');
    dl.className = 'fd-meta';
    for (const { supplier, buffer } of b.buffers) {
      const dt = document.createElement('dt');
      dt.textContent = supplier;
      const dd = document.createElement('dd');
      dd.textContent = buffer;
      dl.append(dt, dd);
    }
    box.append(dl);
    // Say what is NOT here, or the recommended buffer reads as the
    // whole answer and the double-digest question looks settled.
    const gap = document.createElement('p');
    gap.className = 'muted small';
    gap.textContent = b.missing;
    box.append(gap);
  }

  renderEnzymeMethylation(box, d);

  renderNebChart(box, d);

  if (d.star_activity) {
    const star = document.createElement('div');
    star.className = 'ed-sub';
    const h = document.createElement('h4');
    h.textContent = 'Star activity';
    const p = document.createElement('p');
    p.className = 'warn-line';
    p.textContent = d.star_note;
    star.append(h, p);
    box.append(star);
  }

  if (d.blocked_by.length) {
    const warn = document.createElement('p');
    warn.className = 'warn-line';
    warn.textContent =
      `Blocked by ${d.blocked_by.join(' and ')} methylation. Most `
      + 'laboratory E. coli strains are dam+ dcm+, so plasmid DNA grown '
      + 'in them carries it.';
    box.append(warn);
  }
}

function renderEnzymeSites(d) {
  const box = $('ed-sites');
  box.innerHTML = '';
  $('ed-sites-title').textContent =
    d.site_count === 1 ? '1 site in this sequence'
      : `${d.site_count.toLocaleString()} sites in this sequence`;
  $('ed-copy-sites').hidden = d.site_count === 0;

  if (!d.site_count) {
    const p = document.createElement('p');
    p.className = 'muted';
    p.textContent = 'This enzyme does not cut the open sequence. That '
      + 'makes it useful for linearising something else, or for checking '
      + 'that a construct is what you think it is.';
    box.append(p);
    return;
  }

  // A long list is a scroll, not an answer. Show the first handful and
  // say how many are left; "Copy all" still takes every one.
  const shown = d.sites.slice(0, 12);
  for (const s of shown) {
    const row = document.createElement('div');
    row.className = 'ed-site';
    const head = document.createElement('div');
    head.className = 'rl-head';
    head.textContent = `${s.position.toLocaleString()}`
      + (s.strand < 0 ? ' (bottom strand)' : '');
    const seq = document.createElement('div');
    seq.className = 'ed-context';
    const left = document.createElement('span');
    left.className = 'ctx-flank';
    left.textContent = s.left;
    const mid = document.createElement('span');
    mid.className = 'ctx-site';
    mid.textContent = s.recognition;
    const right = document.createElement('span');
    right.className = 'ctx-flank';
    right.textContent = s.right;
    seq.append(left, mid, right);
    const copy = document.createElement('button');
    copy.className = 'btn ghost small';
    copy.type = 'button';
    copy.textContent = 'Copy';
    copy.addEventListener('click',
      () => copyText(s.left + s.recognition + s.right,
                     `the sequence at ${s.position.toLocaleString()}`));
    row.append(head, seq, copy);
    box.append(row);
  }
  if (d.site_count > shown.length) {
    const more = document.createElement('p');
    more.className = 'muted small';
    more.textContent =
      `and ${(d.site_count - shown.length).toLocaleString()} more — `
      + '"Copy all" takes every one.';
    box.append(more);
  }
}

function renderEnzymeDialog(d) {
  $('ed-title').textContent = d.name;
  $('ed-sub').textContent = d.site_count
    ? `${d.site} · ${d.end_type}`
    : `${d.site} · ${d.end_type} · does not cut here`;

  $('ed-diagram').textContent = `${d.diagram.top}\n${d.diagram.bottom}`;
  const note = $('ed-diagram-note');
  note.hidden = !d.diagram.note;
  note.textContent = d.diagram.note;

  const dl = $('ed-meta');
  dl.innerHTML = '';
  for (const [k, v] of enzymeMeta(d)) {
    const dt = document.createElement('dt');
    dt.textContent = k;
    const dd = document.createElement('dd');
    dd.textContent = v;
    dl.append(dt, dd);
  }

  renderEnzymeBuffers(d);
  renderEnzymeSites(d);

  const fragSection = $('ed-frag-section');
  fragSection.hidden = !d.fragments.length;
  if (d.fragments.length) {
    const lengths = d.fragments.map((f) => f.length);
    const shown = lengths.slice(0, 10).map((n) => `${n.toLocaleString()} bp`);
    $('ed-fragments').textContent =
      `${lengths.length} fragment${lengths.length === 1 ? '' : 's'}: `
      + shown.join(', ')
      + (lengths.length > shown.length ? ', …' : '')
      + (lengths.length === 1
        ? ' — one cut in a circle gives one linear piece.' : '');
  }

  $('ed-copy-site').onclick = () => copyText(d.site, `the ${d.name} site`);
  $('ed-copy-sites').onclick = () => copyText(
    d.sites.map((s) => `${s.position}\t${s.left}${s.recognition}${s.right}`)
      .join('\n'),
    `${d.site_count} site${d.site_count === 1 ? '' : 's'}`);
}

async function openEnzymeDialog(name, at) {
  const dialog = $('enzyme-dialog');
  try {
    const url = `/api/enzyme?name=${encodeURIComponent(name)}`
      + (at === undefined || at === null ? '' : `&at=${at}`);
    renderEnzymeDialog(await getJSON(url));
    dialog.showModal();
  } catch (err) {
    toast(String(err.message || err));
  }
}

/* The counts beside each set in the dropdown. The ones about the
   molecule can only be counted once the scan has run, so they appear
   when it has rather than being guessed at beforehand. */
function labelEnzymeSets() {
  const picker = $('enzyme-set');
  if (!picker || !state.enzymes.length) return;
  for (const option of picker.options) {
    const set = ENZYME_SETS[option.value];
    if (!set) continue;
    if (set.needsCounts && !state.allCounts) {
      option.textContent = set.label;
      continue;
    }
    const n = state.enzymes.filter(
      (e) => set.keep(e, cutsHere(e.name) || 0)).length;
    option.textContent = `${set.label}  (${n.toLocaleString()})`;
  }
}

/** Count how often each of the 652 cuts the open molecule.
 *
 *  One request, cached until the molecule or the host strain changes,
 *  because methylation changes the answer -- a blocked site is not a
 *  cut and an enzyme with one blocked site is not a unique cutter.
 */
async function countEveryEnzyme() {
  const stamp = `${state.key}|${state.dnaSource || ''}`;
  if (state.allCounts && state.allCountsFor === stamp) return;
  if (state.key === null) return;
  const picker = $('enzyme-set');
  if (picker) picker.disabled = true;
  try {
    const data = await getJSON('/api/sites?enzymes=*');
    const counts = {};
    for (const site of data.sites || []) {
      counts[site.name] = (counts[site.name] || 0) + 1;
    }
    state.allCounts = counts;
    state.allCountsFor = stamp;
  } catch (err) {
    toast(err.message);
  } finally {
    if (picker) picker.disabled = false;
  }
  labelEnzymeSets();
}

function showEnzymeSetNote() {
  const note = $('enzyme-set-note');
  const set = ENZYME_SETS[state.enzymeSet];
  if (!note) return;
  note.textContent = (set && set.note) || '';
  note.hidden = !note.textContent;
}

async function chooseEnzymeSet(value) {
  state.enzymeSet = ENZYME_SETS[value] ? value : 'all';
  // Kept in step for anything still reading it, and for a saved
  // layout written before the dropdown existed.
  state.buyableOnly = state.enzymeSet === 'commercial';
  showEnzymeSetNote();
  saveUiState();
  if (ENZYME_SETS[state.enzymeSet].needsCounts) await countEveryEnzyme();
  labelEnzymeSets();
  renderEnzymes();
}

function wireEnzymeSet() {
  const picker = $('enzyme-set');
  if (!picker) return;
  picker.value = state.enzymeSet;
  picker.addEventListener('change', () => chooseEnzymeSet(picker.value));
  // Counted when the list is opened, so the numbers are there to read
  // rather than appearing after the set has been chosen.
  picker.addEventListener('mousedown', countEveryEnzyme);
  picker.addEventListener('focus', countEveryEnzyme);
  showEnzymeSetNote();
}

wireEnzymeSet();

function wireEnzymeDialog() {
  const dialog = $('enzyme-dialog');
  $('ed-close').addEventListener('click', () => dialog.close());

  // Delegated on the holder, not the SVG: the SVG is replaced whenever
  // the map is redrawn, so a listener bound to it would survive exactly
  // one redraw.
  //
  // The site is read on mousedown rather than from the dblclick, which
  // looks like the long way round and is not. The first click of the
  // pair lands on a feature and changes the selection, and a selection
  // change re-fetches the map -- so the <text> under the pointer is
  // removed between mousedown and mouseup. When that happens the
  // browser retargets the later events to the nearest surviving
  // ancestor, and the dblclick arrives claiming the holder was clicked.
  // mousedown is the last moment the real target is still there.
  const holder = $('map-holder');
  let armed = null;
  holder.addEventListener('mousedown', (event) => {
    const label = event.target.closest && event.target.closest('.site-label');
    armed = label
      ? { name: label.dataset.enzyme, at: label.dataset.site, when: Date.now() }
      : null;
  }, true);
  // A name struck through on the map raises the question "why", and the
  // map cannot hold the answer. One click gives it; double-click still
  // opens the enzyme, so this adds a way in without taking one away.
  holder.addEventListener('click', (event) => {
    const label = event.target.closest && event.target.closest('.site-label');
    if (!label || !label.dataset.methylation) return;
    const why = (state.methylation && state.methylation.affected || []).find(
      (hit) => hit.enzyme === label.dataset.enzyme
        && String(hit.position - 1) === label.dataset.site);
    toast(why ? why.reason
      : `${label.dataset.enzyme} is ${label.dataset.methylation} here by host `
        + 'methylation.');
  });
  holder.addEventListener('dblclick', (event) => {
    const label = event.target.closest && event.target.closest('.site-label');
    const hit = label
      ? { name: label.dataset.enzyme, at: label.dataset.site }
      : (armed && Date.now() - armed.when < 1000 ? armed : null);
    if (!hit) return;
    event.preventDefault();
    armed = null;
    openEnzymeDialog(hit.name, hit.at);
  });

  // Each name in the methylation warning opens that enzyme, so the
  // reader can get from "blocked" to the evidence in one click.
  const warning = $('meth-warning');
  if (warning) {
    warning.addEventListener('click', (event) => {
      const button = event.target.closest('.meth-enzyme');
      if (!button) return;
      event.preventDefault();
      openEnzymeDialog(button.dataset.enzyme, button.dataset.site);
    });
  }

  // The enzyme list on the left answers the same question, and getting
  // there by double-click is the same gesture people already use on
  // features.
  $('enzyme-list').addEventListener('dblclick', (event) => {
    const row = event.target.closest('[data-enzyme]');
    if (!row) return;
    event.preventDefault();
    openEnzymeDialog(row.dataset.enzyme);
  });
}

wireEnzymeDialog();

/* ── NEB's buffer chart ──────────────────────────────────────────── */

/* Kept visibly separate from the REBASE data above it, and labelled
   with the company every time. These are one supplier's measurements
   of their own enzymes in their own buffers; "r3.1" is not something
   anyone else sells, and most of the enzymes here come from the other
   thirteen suppliers. */
function renderNebChart(box, d) {
  const n = d.neb;
  if (!n.charted) return;

  const section = document.createElement('div');
  section.className = 'ed-sub neb-block';
  const h = document.createElement('h4');
  h.textContent = 'New England Biolabs — activity by buffer';
  section.append(h);

  const list = document.createElement('ul');
  list.className = 'ed-verdicts neb-activity';
  for (const a of n.activity) {
    const li = document.createElement('li');
    const name = document.createElement('span');
    name.className = 'vd-system neb-buffer';
    name.textContent = a.buffer;
    const pct = document.createElement('span');
    pct.className = `vd vd-${a.usable ? 'ok' : (a.percent >= 50 ? 'warn' : 'bad')}`;
    pct.textContent = a.label;
    li.append(name, pct);
    if (a.buffer === n.supplied) {
      const tag = document.createElement('span');
      tag.className = 'neb-tag';
      tag.textContent = 'supplied with';
      li.append(tag);
    }
    /* The asterisk is the whole point of keeping the raw token: an
       enzyme can read 75% in a buffer and still be wrong for it. */
    if (a.star) {
      const warn = document.createElement('span');
      warn.className = 'neb-star';
      warn.textContent = 'may show star activity here';
      li.append(warn);
    }
    list.append(li);
  }
  section.append(list);

  const dl = document.createElement('dl');
  dl.className = 'fd-meta';
  const facts = [
    ['Incubate at', n.incubation],
    ['Heat inactivation', n.heat_inactivation],
  ];
  if (n.diluent) facts.push(['Diluent', n.diluent]);
  if (n.methylation.length) {
    facts.push(['Methylation (NEB)',
      n.methylation.map(m => `${m.system}: ${m.verdict}`).join(' · ')]);
  }
  if (n.hf_available) {
    facts.push(['Also sold as', 'a high-fidelity version, charted separately']);
  }
  for (const [k, v] of facts) {
    const dt = document.createElement('dt');
    dt.textContent = k;
    const dd = document.createElement('dd');
    dd.textContent = v;
    dl.append(dt, dd);
  }
  section.append(dl);

  for (const note of n.notes) {
    const p = document.createElement('p');
    p.className = 'muted small';
    p.textContent = note;
    section.append(p);
  }
  const approx = document.createElement('p');
  approx.className = 'muted small';
  approx.textContent = n.approximate;
  section.append(approx);
  box.append(section);
}

/* ── Double digest ───────────────────────────────────────────────── */

/* The buffer advice for a pair of enzymes.
 *
 * It had a pane of its own on the Action menu, with two more enzyme
 * pickers in it. Asking which buffer runs the pair you have already
 * chosen, in a window that does not know what you chose, is the same
 * question twice; it is drawn in the digest window now, under the
 * digest it is about, and `box` is where. */
function renderDoubleDigest(d, box) {
  box.innerHTML = '';

  if (!d.answerable) {
    const p = document.createElement('p');
    p.className = 'muted';
    p.textContent = d.why;
    box.append(p);
    return;
  }

  const verdict = document.createElement('p');
  verdict.className = d.recommended ? 'dd-verdict ok' : 'dd-verdict none';
  verdict.textContent = d.verdict;
  box.append(verdict);

  /* Temperature is checked apart from the buffer because it can sink
     a pairing the buffer column says is fine. */
  if (!d.temperature.agree) {
    const t = document.createElement('p');
    t.className = 'warn-line';
    t.textContent = d.temperature.note;
    box.append(t);
  }

  const table = document.createElement('table');
  table.className = 'dd-table';
  const head = document.createElement('tr');
  for (const label of ['Buffer', d.first, d.second, '']) {
    const th = document.createElement('th');
    th.textContent = label;
    head.append(th);
  }
  table.append(head);

  for (const o of d.options) {
    const tr = document.createElement('tr');
    if (o.both_work) tr.className = 'works';
    const cells = [o.buffer, o.first.label, o.second.label];
    for (const text of cells) {
      const td = document.createElement('td');
      td.textContent = text;
      tr.append(td);
    }
    const last = document.createElement('td');
    if (o.warning) {
      last.className = 'dd-warn';
      last.textContent = o.warning;
    } else if (o.both_work) {
      last.className = 'dd-ok';
      last.textContent = 'both work';
    }
    tr.append(last);
    table.append(tr);
  }
  box.append(table);

  const heat = document.createElement('p');
  heat.className = 'muted small';
  heat.textContent =
    `Heat inactivation — ${d.first}: ${d.heat_inactivation.first}; `
    + `${d.second}: ${d.heat_inactivation.second}.`;
  box.append(heat);

  const who = document.createElement('p');
  who.className = 'muted small';
  who.textContent = `${d.supplier}. ${d.approximate}`;
  box.append(who);
}

/* ── Workspaces ──────────────────────────────────────────────────── */

/* A full-screen view that takes over the window. The main page is a
   molecule with tools beside it; a double digest is a job of its own,
   with its own plasmid, and squeezing it into the side panel would
   make the map and the gel fight for the same column. */

const WORKSPACES = {
  dd: { pane: 'ws-dd', title: 'Restriction digest' },
  pcr: { pane: 'ws-pcr', title: 'PCR' },
  rc: { pane: 'ws-rc', title: 'Restriction cloning' },
  pd: { pane: 'ws-primers', title: 'Primer design' },
  cc: { pane: 'ws-clone', title: 'Clone check' },
  tool: { pane: 'ws-tool', title: '' },
  help: { pane: 'ws-help', title: 'How to use PlasmidStudio' },
};



let openWorkspaceName = '';

/* ── a window is somewhere you can be ─────────────────────────────

   The windows were state in a variable and nothing else, so the
   browser had no idea any of them existed. Reload and the window
   you were working in was gone; press the browser's own Back
   arrow, the obvious way out of a screen that has a Back button
   on it, and you left the application altogether. Both are the
   same omission: the address never changed.

   It does now. Each window has a name in the URL, so the browser
   can put you back where you were and its Back arrow means what
   the one in the window means. */
const WORKSPACE_SLUGS = {
  dd: 'digest', pcr: 'pcr', rc: 'cloning',
  pd: 'primers', cc: 'clone-check', help: 'help',
};

/** The hash for a window, or '' for none. The generic 'tool'
    window hosts one of several tools, so its name carries which. */
function workspaceHash(which, tool) {
  if (!which) return '';
  if (which === 'tool') return tool ? `#tool/${tool}` : '';
  return WORKSPACE_SLUGS[which] ? `#${WORKSPACE_SLUGS[which]}` : '';
}

/** What a hash asks for: [workspace, tool] or [null, null]. */
function workspaceFromHash(hash) {
  const name = String(hash || '').replace(/^#/, '');
  if (!name) return [null, null];
  if (name.startsWith('tool/')) {
    const tool = name.slice(5);
    return TOOL_TITLES[tool] && !HELD_BACK.tools.includes(tool)
      ? ['tool', tool] : [null, null];
  }
  for (const [which, slug] of Object.entries(WORKSPACE_SLUGS)) {
    if (slug === name && !HELD_BACK.windows.includes(which)) {
      return [which, null];
    }
  }
  return [null, null];
}

/* True while the address bar is driving, so the handler that
   answers it does not push the entry it is answering. */
let followingHistory = false;

function recordWorkspace(which, tool) {
  if (followingHistory) return;
  const hash = workspaceHash(which, tool);
  const at = location.hash;
  if (hash === at) return;
  // Opening a window is somewhere new; closing one is going back to
  // where you were, and should not leave a trail of empty entries.
  if (hash) history.pushState({ ws: which, tool }, '', hash);
  else history.pushState({ ws: null }, '', location.pathname);
}

async function openWorkspace(which) {
  const spec = WORKSPACES[which];
  if (!spec || HELD_BACK.windows.includes(which)) return;
  // 'tool' records itself from openToolWorkspace, which is the only
  // place that knows which tool is being opened.
  if (which !== 'tool') recordWorkspace(which, null);
  openWorkspaceName = which;
  for (const [name, s] of Object.entries(WORKSPACES)) {
    $(s.pane).hidden = name !== which;
  }
  $('ws-title').textContent = spec.title;
  // Which molecule, in every window. They all ask you to pick one
  // and then never say which you picked, and the title bar that
  // would have said is behind the window.
  $('ws-sub').textContent = state.record
    ? `${state.record.name} · ${state.record.length.toLocaleString()} bp`
      + ` · ${state.record.circular ? 'circular' : 'linear'}`
    : '';
  fillWorkspaceJump(which);
  $('workspace').hidden = false;
  document.body.classList.add('in-workspace');
  syncWorkspaceSave();
  await refreshWorkspaceMolecules();
  // The cloning window now opens with nothing chosen, so both piece
  // columns are empty. Empty under a heading reads as a result, and
  // the result it reads as is "no pieces"; these say what to do.
  if (which === 'rc') {
    await rcCut('vector');
    await rcCut('insert');
  }
  // Likewise: an empty Amplicon heading reads as "no product", which
  // is an answer, and nothing has been asked yet.
  if (which === 'pcr') await pcrRun();
}

function closeWorkspace() {
  recordWorkspace(null, null);
  if (openWorkspaceName === 'tool') returnToolHome();
  if (openWorkspaceName === 'pd') {
    const host = $('pd-host'), shelf = $('tool-panes');
    if (host && shelf) {
      for (const pane of [...host.children]) {
        pane.hidden = true;
        shelf.append(pane);
      }
    }
  }
  openWorkspaceName = '';
  $('workspace').hidden = true;
  document.body.classList.remove('in-workspace');
}

/* ── primer design, all of it in one place ────────────────────────

   Designing a pair, checking what a pair will actually amplify, and
   designing the oligos for a point change are three questions about
   one thing, and they were three separate entries opening three
   separate windows. A person who has just designed a pair wants to
   check it next; sending them back to a menu to do that makes the
   two look unrelated.

   The three panes are moved here rather than rebuilt. Rebuilding
   them would mean two copies of every field and every renderer, and
   the copies would drift. */

const PD_PANES = {
  primers: {
    heading: 'Design a pair over a region',
    blurb: 'Give the span you want to amplify. Pairs are ranked, with '
      + 'the melting temperatures and anything that would make them '
      + 'misbehave.',
  },
  inspect: {
    heading: 'Inspect an oligo you already have',
    blurb: 'Most primers arrive in an email or an order confirmation '
      + 'rather than being designed fresh. What it is, and where it '
      + 'lands on the molecule you have open.',
  },
  mutagenesis: {
    heading: 'Oligos for one change',
    blurb: 'A substitution, an insertion or a deletion, as the pair of '
      + 'oligos that makes it.',
  },
};

let pdOpen = 'primers';

/* Tm is a function of the reaction, not a property of the sequence.
   The window quoted one and gave no way to change it, which is a
   number for somebody else's PCR. These ride along on every call
   that reports one. */
const COND_DEFAULTS = { primer: 500, na: 50, mg: 1.5, dntp: 0.2 };

function conditionsQuery() {
  const n = (id, fallback) => {
    const el = $(id);
    const value = el ? Number(el.value) : NaN;
    return Number.isFinite(value) ? value : fallback;
  };
  return `primer_nm=${n('cond-primer', 500)}`
       + `&na_mm=${n('cond-na', 50)}`
       + `&mg_mm=${n('cond-mg', 1.5)}`
       + `&dntp_mm=${n('cond-dntp', 0.2)}`;
}

/* The divalent correction, mirrored from Conditions.monovalent_equivalent
   so the panel can show its own arithmetic without a round trip.
   Magnesium stabilises a duplex far more than sodium, and dNTPs
   chelate it, so the free magnesium is what counts. */
function showEquivalent() {
  const line = $('cond-equiv');
  if (!line) return;
  const na = Number($('cond-na').value) || 0;
  const free = Math.max((Number($('cond-mg').value) || 0)
                        - (Number($('cond-dntp').value) || 0), 0);
  const eq = na + (free > 0 ? 120 * Math.sqrt(free) : 0);
  line.textContent = `= ${eq.toFixed(0)} mM monovalent equivalent`;
}

function resetConditions() {
  $('cond-primer').value = COND_DEFAULTS.primer;
  $('cond-na').value = COND_DEFAULTS.na;
  $('cond-mg').value = COND_DEFAULTS.mg;
  $('cond-dntp').value = COND_DEFAULTS.dntp;
  showEquivalent();
}

/* ── one oligo, read end to end ──────────────────────────────────

   The window could design a pair and run a pair, and could say
   nothing about an oligo somebody already has. Binding sites are
   part of the answer rather than a separate question: whether it
   anneals and whether it anneals in three places are the same
   decision. */
async function inspectOligo() {
  const holder = $('oligo-results');
  const oligo = ($('oligo-seq').value || '').trim();
  holder.innerHTML = '<p class="muted">Looking…</p>';
  try {
    const d = await getJSON(`/api/primers/inspect?seq=`
      + `${encodeURIComponent(oligo)}&${conditionsQuery()}`);
    if (!d.ok) {
      holder.innerHTML = `<p class="muted">${escapeHtml(d.why)}</p>`;
      return;
    }
    const num = (v, unit = '') =>
      v === null || v === undefined ? '&mdash;' : `${v}${unit}`;
    /* With a tail, the whole-oligo Tm is not the one that sets the
       first annealing step -- the tail has nothing to pair with
       until the second cycle. Both belong on screen, labelled. */
    const tailed = d.sites.find(b => b.annealing_tm !== null
                                  && b.annealing_tm !== undefined);
    const rows = [
      ['Length', `${d.length} nt`],
      [tailed ? 'Tm, whole oligo' : 'Tm', num(d.tm, ' &deg;C')],
      ...(tailed ? [['Tm, annealing part',
                     num(tailed.annealing_tm, ' &deg;C')]] : []),
      ['GC', `${Math.round(d.gc * 100)}%`],
      ["3' clamp", `${d.gc_clamp}/5 G or C`],
      ['Self-dimer', `${d.self_dimer} bp`],
      ['Hairpin', `${d.hairpin} bp`],
    ].map(([k, v]) => `<div class="prop"><dt>${k}</dt><dd>${v}</dd></div>`);

    const warned = (d.warnings || []).map(
      w => `<li>${escapeHtml(w)}</li>`).join('');

    const sites = d.sites.length ? `
      <table class="oligo-sites">
        <thead><tr><th>Position</th><th>Strand</th><th>Match</th></tr></thead>
        <tbody>${d.sites.map(b => `
          <tr class="${b.perfect ? 'exact' : 'loose'}">
            <td>${b.from.toLocaleString()}&ndash;${b.to.toLocaleString()}</td>
            <td>${b.strand}</td>
            <td>${b.perfect ? 'exact'
                : [b.mismatches ? `${b.mismatches} mismatch`
                    + (b.mismatches > 1 ? 'es' : '') : '',
                   b.tail ? `${b.tail} nt 5' tail` : '']
                  .filter(Boolean).join(', ')}</td>
          </tr>`).join('')}</tbody>
      </table>` : '';

    holder.innerHTML = `
      <p class="oligo-bases mono">${escapeHtml(d.seq)}</p>
      <dl class="oligo-props">${rows.join('')}</dl>
      ${warned ? `<ul class="oligo-warn">${warned}</ul>` : ''}
      <p class="oligo-verdict">${escapeHtml(d.verdict)}</p>
      ${sites}
      <p class="small muted">${escapeHtml(d.conditions)}</p>`;
  } catch (err) {
    holder.innerHTML = `<p class="muted">${escapeHtml(err.message)}</p>`;
  }
}

function pdShow(which) {
  if (!PD_PANES[which]) return;
  pdOpen = which;
  const host = $('pd-host');
  if (!host) return;
  // Whatever is here goes home first, so a pane is never in two
  // places and never left hidden in the wrong parent.
  const shelf = $('tool-panes');
  for (const pane of [...host.children]) {
    pane.hidden = true;
    if (shelf) shelf.append(pane);
  }
  const pane = document.querySelector(`.tool-pane[data-tool="${which}"]`);
  if (pane) { pane.hidden = false; host.append(pane); }

  for (const tab of document.querySelectorAll('#pd-tabs [data-pd]')) {
    tab.setAttribute('aria-selected',
                     String(tab.dataset.pd === which));
  }
  $('pd-heading').textContent = PD_PANES[which].heading;
  $('pd-blurb').textContent = PD_PANES[which].blurb;
  pdNote();
}

/* The primer tools all read the molecule the rest of the page has
   open, so choosing one here has to switch it rather than pretend
   this window keeps its own. */
async function pdPick(key) {
  if (!key) return;
  try {
    await openInTab(() => getJSON(`/api/switch?key=${encodeURIComponent(key)}`));
  } catch (err) {
    /* The note below says what is open; a toast as well is noise. */
  }
  pdNote();
}

function pdNote() {
  const note = $('pd-note');
  if (!note) return;
  if (!state.record) {
    note.textContent = 'Nothing is open. Open or paste a sequence first.';
    return;
  }
  note.textContent = `Working on ${state.record.name} — `
    + `${state.record.length.toLocaleString()} bp.`;
  const sel = $('pd-molecule');
  if (sel && state.key !== undefined
      && [...sel.options].some(o => o.value === String(state.key))) {
    sel.value = String(state.key);
  }
}

function wirePrimerDesign() {
  const open = $('open-pd');
  if (open) {
    open.addEventListener('click', () => {
      openWorkspace('pd');
      pdShow(pdOpen);
    });
  }
  /* PCR and Mutagenesis are named in the Action menu as well, because
     that is where you look for a thing to do to the molecule you have
     open. They are the same window at a different tab, not a second
     copy: two implementations of one question is how the two come to
     disagree. */
  /* PCR has a window of its own: a diagram, a ribbon and a band
     list do not fit in a tab. Mutagenesis is still one, so its entry
     opens this window at that tab rather than growing a second copy
     of it. */
  const pcr = $('open-pcr');
  if (pcr) pcr.addEventListener('click', () => openWorkspace('pcr'));
  const mut = $('open-mut');
  if (mut) {
    mut.addEventListener('click', () => {
      openWorkspace('pd');
      pdShow('mutagenesis');
    });
  }
  for (const tab of document.querySelectorAll('#pd-tabs [data-pd]')) {
    tab.addEventListener('click', () => pdShow(tab.dataset.pd));
  }
  const sel = $('pd-molecule');
  if (sel) sel.addEventListener('change', () => pdPick(sel.value));

  const oligo = $('btn-oligo');
  if (oligo) oligo.addEventListener('click', inspectOligo);
  const field = $('oligo-seq');
  if (field) {
    field.addEventListener('input', () => {
      oligo.disabled = !field.value.trim();
    });
    field.addEventListener('keydown', event => {
      if (event.key === 'Enter' && field.value.trim()) inspectOligo();
    });
  }

  for (const id of ['cond-primer', 'cond-na', 'cond-mg', 'cond-dntp']) {
    const box = $(id);
    if (box) box.addEventListener('input', showEquivalent);
  }
  const reset = $('cond-reset');
  if (reset) {
    reset.addEventListener('click', event => {
      event.preventDefault();          // it sits inside a <details>
      resetConditions();
    });
  }
  showEquivalent();
}

/* ── clone check ─────────────────────────────────────────────────

   You send the clone for sequencing and the reads come back. The
   engine could align them, quality-trim them, tell a confident
   difference from a noisy peak and say how much of the construct
   anybody actually looked at -- and the Help described all of it --
   but there was no way into any of it from the page.

   Coverage is given the same weight as the verdict. "No differences"
   over a quarter of the molecule is not a clone that passed; it is a
   clone that was mostly not checked, and the two read the same if
   only one number is on screen. */

let ccFiles = [];

function ccNote() {
  const note = $('cc-note');
  if (!note) return;
  if (!state.record) {
    note.textContent = 'Nothing is open. Open the construct you expect first.';
  } else {
    const n = ccFiles.length;
    note.textContent = `Against ${state.record.name} — `
      + `${state.record.length.toLocaleString()} bp.`
      + (n ? ` ${n} file${n > 1 ? 's' : ''} ready.` : '');
  }
  const sel = $('cc-molecule');
  if (sel && state.key !== undefined
      && [...sel.options].some(o => o.value === String(state.key))) {
    sel.value = String(state.key);
  }
  ccSyncButton();
}

function ccSyncButton() {
  const go = $('cc-run');
  if (!go) return;
  const pasted = ($('cc-paste') && $('cc-paste').value || '').trim();
  go.disabled = !state.record || (!ccFiles.length && !pasted);
}

function ccListFiles() {
  const list = $('cc-chosen');
  if (!list) return;
  list.innerHTML = ccFiles.map((f, i) =>
    `<li><span>${escapeHtml(f.name)}</span>`
    + `<button type="button" class="cc-drop-one" data-i="${i}"`
    + ` title="Leave this one out">&times;</button></li>`).join('');
  for (const button of list.querySelectorAll('.cc-drop-one')) {
    button.addEventListener('click', () => {
      ccFiles.splice(Number(button.dataset.i), 1);
      ccListFiles();
      ccNote();
    });
  }
}

function ccAdd(files) {
  for (const file of files) ccFiles.push(file);
  ccListFiles();
  ccNote();
}

async function ccRun() {
  const holder = $('cc-results');
  holder.innerHTML = '<p class="muted">Aligning…</p>';
  try {
    const reads = await Promise.all(ccFiles.map(
      async f => ({ name: f.name, data: await readAsBase64(f) })));
    const pasted = ($('cc-paste') && $('cc-paste').value) || '';
    const d = await postJSON('/api/validate', { reads, pasted });
    ccRender(d);
  } catch (err) {
    holder.innerHTML = `<p class="muted">${escapeHtml(err.message)}</p>`;
  }
}

function ccRender(d) {
  const holder = $('cc-results');
  const pct = Math.round((d.coverage || 0) * 1000) / 10;

  const verdict = !d.results.length
    ? ['cc-none', 'Nothing to go on', 'No read aligned to this molecule.']
    : d.passed && d.coverage >= 0.999
      ? ['cc-pass', 'Verified',
         'Every base of the construct was read, and every read matches.']
      : d.passed
        ? ['cc-part', 'No differences, but not all of it was read',
           `The reads cover ${pct}% of the construct.`
           + ' A clone is not verified where nobody looked.']
        : ['cc-fail', 'Differences found',
           'At least one read does not match the construct you expect.'];

  const reads = d.results.map(r => {
    const where = r.aligned
      ? `${(r.ref_start + 1).toLocaleString()}–${r.ref_end.toLocaleString()}`
        + ` · ${r.strand === -1 ? 'reverse' : 'forward'}`
        + ` · ${Math.round(r.identity * 1000) / 10}% identity`
      : 'did not align';
    const confident = r.differences.filter(x => x.confident);
    const noisy = r.differences.filter(x => !x.confident);
    // A read taken off the wrong reference disagrees in hundreds of
    // places. The first dozen say everything the rest would, and
    // printing them all pushes the other colonies off the screen.
    const SHOWN = 12;
    const listed = confident.slice(0, SHOWN);
    const over = confident.length - listed.length;

    /* describe() ends in the base's quality score. A pasted read
       has none, and "(Q?)" beside every difference is a question
       the panel has already answered by saying there is no
       chromatogram. */
    const row = (x) => `
      <li class="${x.confident ? 'sure' : 'noisy'}">
        <code>${escapeHtml(r.has_trace ? x.describe
                                       : x.describe.replace(' (Q?)', ''))}</code>
        ${x.confident ? '' : '<em>low quality — probably the read, '
                             + 'not the clone</em>'}
        ${r.has_trace ? `<button type="button" class="btn ghost small"
            data-read="${r.index}" data-at="${x.read_index}">Peaks</button>`
          : ''}
      </li>`;

    return `
      <section class="cc-read ${r.passed ? 'ok' : 'bad'}">
        <h3>${escapeHtml(r.name)}
          <span>${r.passed ? 'matches' : 'does not match'}</span></h3>
        <p class="muted small">${where}
          ${r.trimmed_length ? `· ${r.trimmed_length.toLocaleString()} bases `
            + `after trimming` : ''}
          ${r.mean_quality ? `· mean Q${r.mean_quality}` : ''}
          ${r.has_trace ? '' : '· no chromatogram'}</p>
        ${r.note ? `<p class="cc-note-line">${escapeHtml(r.note)}</p>` : ''}
        ${confident.length || noisy.length
          ? `<ul class="cc-diffs">${listed.map(row).join('')}
             ${over > 0 ? `<li class="sure"><code>and ${over} more</code>
                <em>too many to list — check the read is off the right
                reference</em></li>` : ''}
             ${noisy.length ? `<li class="noisy"><code>${noisy.length}
                low-quality mismatch${noisy.length === 1 ? '' : 'es'}</code>
                <em>set aside as sequencing error, not the clone</em>
                ${r.has_trace ? `<button type="button"
                   class="btn ghost small" data-read="${r.index}"
                   data-at="${noisy[0].read_index}">Peaks</button>` : ''}
                </li>` : ''}</ul>`
          : '<p class="muted small">No differences in what it read.</p>'}
      </section>`;
  }).join('');

  const unreadable = (d.unreadable || []).length ? `
    <section class="cc-read bad">
      <h3>Could not be read<span></span></h3>
      <ul class="cc-diffs">${d.unreadable.map(f =>
        `<li class="sure"><code>${escapeHtml(f.name)}</code>
         <em>${escapeHtml(f.error)}</em></li>`).join('')}</ul>
    </section>` : '';

  holder.innerHTML = `
    <div class="cc-verdict ${verdict[0]}">
      <strong>${verdict[1]}</strong>
      <p>${verdict[2]}</p>
    </div>
    <div class="cc-coverage">
      <div class="cc-bar"><span style="width:${Math.min(pct, 100)}%"></span></div>
      <p class="muted small">${pct}% of ${d.results.length ? 'the construct '
        + 'was read' : 'the construct'}${pct < 100
        ? ' — the rest was not checked at all' : ''}</p>
    </div>
    ${reads}${unreadable}`;

  // The chromatogram lives outside this holder, so a fresh run
  // leaves no stale peaks from the last one on screen.
  const peaks = $('cc-peaks');
  peaks.hidden = true;
  $('cc-canvas').innerHTML = '';
  $('cc-trace-title').textContent = '';
  trace.read = null;

  for (const button of holder.querySelectorAll('[data-read]')) {
    button.addEventListener('click', () => ccPeaks(
      Number(button.dataset.read), Number(button.dataset.at)));
  }
}

/** The chromatogram behind one difference, from the very trace that
    reported it -- not a second upload that may not be the same file. */
async function ccPeaks(read, at) {
  trace.read = read;
  trace.at = at;
  trace.mark = at;
  const box = $('cc-peaks');
  box.hidden = false;
  await ccDrawPeaks();
  box.scrollIntoView({ behavior: 'smooth', block: 'nearest' });
}

async function ccDrawPeaks() {
  await drawTraceInto($('cc-canvas'), $('cc-trace-title'));
}

/** Wider or narrower. A difference is called by comparing a peak with
    its neighbours, so how many fit across the strip is the one setting
    that matters. */
function ccZoom(factor) {
  if (trace.read === null) return;
  trace.bases = Math.max(TRACE_MIN,
    Math.min(TRACE_MAX, Math.round(trace.bases * factor)));
  ccDrawPeaks();
}

function wireCloneCheck() {
  const open = $('open-cc');
  if (open) open.addEventListener('click', () => {
    openWorkspace('cc');
    ccNote();
  });
  const pick = $('cc-pick'), input = $('cc-files');
  if (pick && input) {
    pick.addEventListener('click', () => input.click());
    input.addEventListener('change', () => {
      ccAdd(input.files);
      input.value = '';          // so the same file can be chosen again
    });
  }
  const drop = $('cc-drop');
  if (drop) {
    for (const name of ['dragenter', 'dragover']) {
      drop.addEventListener(name, (e) => {
        e.preventDefault();
        drop.classList.add('over');
      });
    }
    for (const name of ['dragleave', 'drop']) {
      drop.addEventListener(name, (e) => {
        e.preventDefault();
        drop.classList.remove('over');
      });
    }
    drop.addEventListener('drop', (e) => {
      if (e.dataTransfer && e.dataTransfer.files.length) {
        ccAdd(e.dataTransfer.files);
      }
    });
  }
  const paste = $('cc-paste');
  if (paste) paste.addEventListener('input', ccSyncButton);
  const go = $('cc-run');
  if (go) go.addEventListener('click', ccRun);
  const wider = $('cc-wider'), narrower = $('cc-narrower');
  if (wider) wider.addEventListener('click', () => ccZoom(1.6));
  if (narrower) narrower.addEventListener('click', () => ccZoom(1 / 1.6));
  const sel = $('cc-molecule');
  if (sel) sel.addEventListener('change', async () => {
    await pdPick(sel.value);
    ccNote();
  });
}

/* ── the guide ───────────────────────────────────────────────────── */

/* Written into the page rather than fetched: it is part of the program,
   it has to match the version you are running, and a help page that can
   fail to load is a help page you cannot trust. */

function openHelp(topic) {
  openWorkspace('help');
  // The subtitle belongs to the tool windows, which name the molecule.
  $('ws-sub').textContent = '';
  const wanted = topic ? $(topic) : null;
  const main = $('help-main');
  // Measured against the box on screen rather than through offsetTop,
  // which answers in whatever ancestor happens to be positioned.
  main.scrollTop = wanted
    ? main.scrollTop + wanted.getBoundingClientRect().top
      - main.getBoundingClientRect().top
    : 0;
  markHelpTopic(wanted ? topic : $('help-nav').firstElementChild
    ?.firstElementChild?.dataset.topic);
  // So the arrow keys scroll the guide rather than whatever was behind it.
  main.focus({ preventScroll: true });
}

function markHelpTopic(topic) {
  for (const link of document.querySelectorAll('#help-nav .help-link')) {
    link.classList.toggle('on', link.dataset.topic === topic);
  }
}

function wireHelp() {
  const nav = $('help-nav');
  if (!nav) return;
  nav.addEventListener('click', (event) => {
    const link = event.target.closest('.help-link');
    if (link) openHelp(link.dataset.topic);
  });
  $('mi-help-guide').addEventListener('click', () => openHelp());
  $('mi-help-keys').addEventListener('click', () => openHelp('help-keys'));
  $('mi-help-about').addEventListener('click', showAbout);

  /* The list follows the reading, not only the clicking: whichever topic
     is nearest the top of the page is the one marked. */
  const main = $('help-main');
  const topics = [...document.querySelectorAll('.help-topic')];
  main.addEventListener('scroll', () => {
    const top = main.getBoundingClientRect().top + 8;
    let here = topics[0];
    for (const section of topics) {
      if (section.getBoundingClientRect().top <= top) here = section;
    }
    if (here) markHelpTopic(here.id);
  }, { passive: true });
}

wireHelp();

/* ── the other tools, in the same full-screen shell ──────────────── */

/* The panes are moved, not copied. Rebuilding each tool's markup
   inside the workspace would mean two of everything -- two sets of
   element ids, so every $() lookup becomes ambiguous, and two copies
   of markup to keep in step. Moving the one that exists keeps all the
   wiring that is already attached to it. */
function returnToolHome() {
  const main = $('ws-tool-main');
  const panes = $('tool-panes');
  for (const pane of [...main.children]) {
    pane.hidden = true;
    panes.append(pane);
  }
  const side = $('ws-tool-side');
  const left = side.querySelector('.panel-left');
  if (left) $('layout').insertBefore(left, $('layout').firstChild);
}

function openToolWorkspace(name) {
  const pane = document.querySelector(
    `.tool-pane[data-tool="${name}"]`);
  if (!pane) return false;

  returnToolHome();
  pane.hidden = false;
  $('ws-tool-main').append(pane);

  const side = $('ws-tool-side');
  const wants = TOOLS_NEEDING_ENZYMES.has(name);
  if (wants) {
    const left = document.querySelector('.panel-left');
    if (left) side.append(left);
  }
  side.hidden = !wants;
  $('ws-tool').classList.toggle('no-side', !wants);

  recordWorkspace('tool', name);
  openWorkspace('tool');
  $('ws-title').textContent = TOOL_TITLES[name] || 'Tool';
  $('ws-sub').textContent = state.record
    ? `${state.record.name} — ${state.record.length.toLocaleString()} bp`
    : '';
  return true;
}

/* ── molecule and enzyme pickers ─────────────────────────────────── */

/* What is open, by key. The pickers hold the same list, but an
   <option>'s text is a label -- "name — 5,500 bp circular" -- and
   taking a molecule's name back out of one means guessing where the
   label ends, which fails on the first name with a dash in it. */
const workspaceMolecules = new Map();

async function refreshWorkspaceMolecules() {
  let molecules = [];
  try {
    molecules = (await getJSON('/api/molecules')).molecules;
  } catch (err) {
    molecules = [];
  }
  workspaceMolecules.clear();
  for (const m of molecules) workspaceMolecules.set(String(m.key), m);

  const fill = (id, { blank = false } = {}) => {
    const sel = $(id);
    if (!sel) return;
    const had = sel.value;
    sel.innerHTML = '';
    if (blank) {
      const none = document.createElement('option');
      none.value = '';
      none.textContent = '— none —';
      sel.append(none);
    }
    for (const m of molecules) {
      const opt = document.createElement('option');
      opt.value = String(m.key);
      opt.textContent =
        `${m.name} — ${m.length.toLocaleString()} bp `
        + `${m.circular ? 'circular' : 'linear'}`;
      sel.append(opt);
    }
    if (had && molecules.some(m => String(m.key) === had)) sel.value = had;
    else if (blank) sel.value = '';
    else if (molecules.length) sel.value = String(molecules[0].key);
  };

  fill('ws-molecule');
  fill('pd-molecule');
  fill('cc-molecule');
  fill('pcr-molecule');
  /* Both start at none. They used to start at the first two tabs
     open, which is a cloning nobody asked for: the window came up
     having already decided what goes into what, and the two names
     sitting there read as a choice that had been made rather than
     one waiting to be. */
  fill('rc-vector', { blank: true });
  fill('rc-insert', { blank: true });

  const enough = molecules.length > 0;
  $('ws-hint').textContent = enough
    ? 'Pick a plasmid and an enzyme. Turn on Double digest for a '
      + 'second one. Buffer advice follows either way.'
    : 'Nothing is open. Open or paste a sequence first.';
  // #rc-hint belongs to the wizard's nav bar now: it says which
  // step is blocked, which is a different thing from how many
  // molecules are open, and two writers would fight over it.

  fillWorkspaceEnzymes();
  syncWorkspaceSave();
  if (!enough) return;
  if (openWorkspaceName === 'dd') runWorkbench();
  // The wizard starts at its first step rather than running the
  // whole cloning at once: nothing has been chosen yet.
  if (openWorkspaceName === 'rc') rcGoto(RC.step);
  if (openWorkspaceName === 'pd') pdNote();
  if (openWorkspaceName === 'cc') ccNote();
}

/* Fill a hidden <select> with the whole catalogue.
 *
 * It is never dropped down, so its length costs nothing: the
 * combobox over it is what anyone reads, and that shows what the
 * typing matches. Holding all 652 here is what lets the popup
 * narrow without the choice underneath it ever disappearing. */
function enzymeOptionsFor(select, { blank = false, taken = '' } = {}) {
  const had = select.value;
  select.innerHTML = '';
  let shown = 0;
  if (blank) {
    const none = document.createElement('option');
    none.value = '';
    none.textContent = '— none —';
    select.append(none);
  }
  for (const e of state.enzymes) {
    const opt = document.createElement('option');
    opt.value = opt.textContent = e.name;
    if (!e.available) opt.classList.add('unsold');
    // Already chosen in the other dropdown. Shown rather than dropped:
    // "greyed out because you have it" is an answer, and a name that
    // vanishes from a list is a question.
    if (taken && e.name === taken) {
      opt.disabled = true;
      opt.textContent = `${e.name} — in the other`;
    }
    select.append(opt);
    shown += 1;
  }
  if (had && [...select.options].some(o => o.value === had)) {
    select.value = had;
  }
  return shown;
}

/* The enzyme pickers in the cloning window.
 *
 * Two comboboxes a side, not two dropdowns behind a search box and a
 * set filter. The search box sat above shut dropdowns, so typing in
 * it changed nothing you could see; the set filter asked "which
 * enzymes are worth considering" a third time, after the main window
 * and the digest window had each asked it, and about a different
 * molecule again. Typing a name is the shorter road to the same
 * place, so that is all this is now.
 */

const RC_SIDES = {
  // Two single pickers rather than one multi-select: a double digest
  // is two named slots, and "pick several from a list of 652" does
  // not say that. Empty is how a single digest is asked for, which is
  // a real if non-directional cloning.
  vector: { slots: ['rc-venz1', 'rc-venz2'], molecule: 'rc-vector' },
  insert: { slots: ['rc-ienz1', 'rc-ienz2'], molecule: 'rc-insert' },
};

function fillCloningList(side) {
  const { slots } = RC_SIDES[side];
  // Each slot greys out what the other holds: the same enzyme twice
  // is one digest written as two, and a list that simply dropped the
  // name would leave the reader wondering where it went.
  const held = slots.map((id) => ($(id) ? $(id).value : ''));
  slots.forEach((id, i) => {
    const select = $(id);
    if (!select) return;
    // Unfiltered: the whole catalogue lives in the hidden select and
    // the popup narrows it as you type, so nothing you have chosen
    // can be hidden out from under you.
    const had = select.value;
    enzymeOptionsFor(select, { blank: true, taken: held[1 - i] });
    if (had && [...select.options].some((o) => o.value === had)) {
      select.value = had;
    }
    showComboValue(id);
  });
}

function fillWorkspaceEnzymes() {
  for (const side of Object.keys(RC_SIDES)) fillCloningList(side);
  // Nothing is chosen to begin with. A digest that runs itself on two
  // enzymes you did not pick is a result you have to check before you
  // can trust, and the first thing it teaches is to ignore it.
  syncWorkbenchPickers();
}

/* Off is one enzyme, on is two. The switch sits between the pickers
   because that is the question it answers: whether there is a second
   enzyme at all. */
let workbenchDouble = false;

function setWorkbenchDouble(on) {
  workbenchDouble = !!on;
  const button = $('ws-double');
  const field = $('ws-enz2-field');
  const second = $('ws-enz2');
  const search = $('ws-enz2-search');
  if (button) button.setAttribute('aria-checked', workbenchDouble
    ? 'true' : 'false');
  if (field) field.classList.toggle('is-off', !workbenchDouble);
  for (const el of [second, search]) {
    if (el) el.disabled = !workbenchDouble;
  }
  if (!workbenchDouble) closeCombo('ws-enz2');
  // Switched off, the second enzyme is let go rather than remembered:
  // a digest that quietly keeps a second enzyme it is not showing is
  // a gel you cannot account for.
  if (!workbenchDouble && second) second.value = '';
  if (search && !workbenchDouble) search.value = '';
}

/* The two dropdowns, rebuilt against each other: whatever one holds,
   the other will not offer. Without that the same enzyme can be chosen
   twice, which looks like a double digest and is a single one. */
function syncWorkbenchPickers() {
  const first = $('ws-enz1');
  const second = $('ws-enz2');
  if (!first || !second) return;
  // Unfiltered: the whole catalogue lives in the select, and the
  // search narrows the list that drops down, not the select behind
  // it. Filtering both meant a name could be chosen and then hidden.
  enzymeOptionsFor(first, { blank: true, taken: second.value });
  enzymeOptionsFor(second, { blank: true, taken: first.value });
  for (const id of ['ws-enz1', 'ws-enz2']) showComboValue(id);
  showChosenWorkbenchEnzymes();
}

/* ── the enzyme comboboxes ────────────────────────────────────────
 *
 * A search box above a shut dropdown searches nothing you can see:
 * the matches are inside the dropdown, which is closed, so typing
 * looks broken. This is the same control with the list brought out
 * where the typing is. The <select> stays, hidden, because it is
 * what the digest, the tests and every other part of this window
 * read -- the combobox only drives it.
 */
const COMBO_SHOWN = 80;

function comboParts(selectId) {
  return {
    select: $(selectId),
    input: $(`${selectId}-search`),
    list: $(`${selectId}-list`),
  };
}

/** Put the chosen name in the box, which is where a dropdown shows it. */
function showComboValue(selectId) {
  const { select, input } = comboParts(selectId);
  if (!select || !input || input.dataset.typing === 'yes') return;
  input.value = select.value;
}

function comboOptions(selectId, text) {
  const { select } = comboParts(selectId);
  const want = (text || '').trim().toLowerCase();
  const all = [...select.options].filter((o) => o.value !== '');
  const hits = want
    ? all.filter((o) => o.value.toLowerCase().includes(want))
    : all;
  /* Searching "eco" means EcoRI, not Eco1836I. The enzyme whose
     name is what you typed comes first, then the ones that start
     with it shortest-first -- a short name that begins with your
     letters is almost always the one meant -- then the rest. */
  if (want) {
    const rank = (name) => {
      const lower = name.toLowerCase();
      if (lower === want) return 0;
      return lower.startsWith(want) ? 1 : 2;
    };
    hits.sort((a, b) =>
      rank(a.value) - rank(b.value)
      || a.value.length - b.value.length
      || a.value.localeCompare(b.value));
  }
  return hits;
}

function openCombo(selectId, text) {
  const { select, input, list } = comboParts(selectId);
  if (!select || input.disabled) return;
  const hits = comboOptions(selectId, text);
  list.innerHTML = '';

  // Always a way back to nothing, which for the second enzyme is how
  // a double digest becomes a single one.
  const none = document.createElement('li');
  none.className = 'combo-option combo-none';
  none.setAttribute('role', 'option');
  none.dataset.value = '';
  none.textContent = '— none —';
  list.append(none);

  for (const option of hits.slice(0, COMBO_SHOWN)) {
    const item = document.createElement('li');
    item.className = 'combo-option';
    item.setAttribute('role', 'option');
    item.dataset.value = option.value;
    if (option.disabled) {
      // Taken by the other picker. Shown, because a name that
      // vanishes from a list is a question.
      item.classList.add('is-taken');
      item.setAttribute('aria-disabled', 'true');
    }
    if (option.classList.contains('unsold')) item.classList.add('unsold');
    item.textContent = option.textContent;
    list.append(item);
  }

  if (!hits.length) {
    const empty = document.createElement('li');
    empty.className = 'combo-empty';
    empty.textContent = `No enzyme matches “${(text || '').trim()}”.`;
    list.append(empty);
  } else if (hits.length > COMBO_SHOWN) {
    const more = document.createElement('li');
    more.className = 'combo-empty';
    more.textContent =
      `${(hits.length - COMBO_SHOWN).toLocaleString()} more — keep typing.`;
    list.append(more);
  }

  list.hidden = false;
  input.setAttribute('aria-expanded', 'true');
  markComboActive(selectId, list.querySelector(
    '.combo-option:not(.is-taken):not(.combo-none)') || none);
}

function closeCombo(selectId) {
  const { input, list } = comboParts(selectId);
  if (!list) return;
  list.hidden = true;
  list.innerHTML = '';
  input.setAttribute('aria-expanded', 'false');
  input.removeAttribute('aria-activedescendant');
  delete input.dataset.typing;
  showComboValue(selectId);
}

function markComboActive(selectId, item) {
  const { input, list } = comboParts(selectId);
  for (const other of list.querySelectorAll('.is-active')) {
    other.classList.remove('is-active');
  }
  if (!item) {
    input.removeAttribute('aria-activedescendant');
    return;
  }
  item.classList.add('is-active');
  if (!item.id) item.id = `${selectId}-opt-${[...list.children].indexOf(item)}`;
  input.setAttribute('aria-activedescendant', item.id);
  item.scrollIntoView({ block: 'nearest' });
}

function pickCombo(selectId, value) {
  const { select, input } = comboParts(selectId);
  const option = [...select.options].find((o) => o.value === value);
  if (value && (!option || option.disabled)) return;
  select.value = value;
  delete input.dataset.typing;
  closeCombo(selectId);
  input.value = value;
  select.dispatchEvent(new Event('change', { bubbles: true }));
}

function wireCombo(selectId) {
  const { input, list } = comboParts(selectId);
  if (!input || !list) return;

  input.addEventListener('input', () => {
    input.dataset.typing = 'yes';
    openCombo(selectId, input.value);
  });
  input.addEventListener('focus', () => {
    // The whole list on focus, which is what clicking a dropdown
    // does; typing narrows it from there.
    openCombo(selectId, '');
    input.select();
  });
  input.addEventListener('blur', () => {
    // Late, so a click on the list lands before the list goes.
    setTimeout(() => closeCombo(selectId), 120);
  });
  input.addEventListener('keydown', (event) => {
    const items = [...list.querySelectorAll('.combo-option:not(.is-taken)')];
    const at = items.indexOf(list.querySelector('.is-active'));
    if (event.key === 'ArrowDown' || event.key === 'ArrowUp') {
      event.preventDefault();
      if (list.hidden) { openCombo(selectId, input.value); return; }
      const step = event.key === 'ArrowDown' ? 1 : -1;
      const next = Math.min(Math.max(at + step, 0), items.length - 1);
      markComboActive(selectId, items[next]);
    } else if (event.key === 'Enter') {
      event.preventDefault();
      const active = list.querySelector('.is-active');
      if (active) pickCombo(selectId, active.dataset.value);
    } else if (event.key === 'Escape') {
      if (!list.hidden) { event.stopPropagation(); closeCombo(selectId); }
    }
  });
  list.addEventListener('mousedown', (event) => {
    // mousedown, not click: blur would have closed the list first.
    const item = event.target.closest('.combo-option');
    if (!item || item.classList.contains('is-taken')) return;
    event.preventDefault();
    pickCombo(selectId, item.dataset.value);
  });
}

/** The enzymes to digest with: one of them, both, or neither. */
function workbenchEnzymes() {
  return [$('ws-enz1'), workbenchDouble ? $('ws-enz2') : null]
    .map((sel) => (sel ? sel.value : ''))
    .filter(Boolean);
}

function showChosenWorkbenchEnzymes() {
  const box = $('ws-enz-chosen');
  if (!box) return;
  const names = workbenchEnzymes();
  box.textContent = names.length === 2
    ? `${names.join(' + ')} — double digest`
    : (names.length
       ? `${names[0]} — single digest`
       : (workbenchDouble ? 'pick two enzymes' : 'pick an enzyme'));
  box.classList.toggle('empty', !names.length);
}

/* ── the double digestion workspace ──────────────────────────────── */

let workbenchData = null;

async function runWorkbench() {
  const key = $('ws-molecule').value;
  const names = workbenchEnzymes();
  syncWorkbenchPickers();
  if (!key) return;
  /* Nothing chosen yet. The molecule is still worth drawing -- it is
     the thing you are about to cut -- but a fragment table, a gel and
     a buffer verdict for no enzymes would all be answers to a
     question nobody asked. */
  if (!names.length) {
    workbenchData = null;
    const molecule = $('ws-molecule').selectedOptions[0];
    if (molecule) $('ws-sub').textContent = molecule.textContent;
    await drawWorkbenchMap(key, [], null);
    const asked = workbenchDouble
      ? 'Pick two enzymes to digest with.'
      : 'Pick an enzyme to digest with, or turn on Double digest for two.';
    for (const [id, text] of [
      ['ws-fragments', asked],
      ['ws-gel', 'Nothing to run yet.'],
      ['ws-ladder-why', ''],
      ['ws-conditions', 'Pick an enzyme to see which buffer to cut it in.'],
    ]) {
      const box = $(id);
      if (!box) continue;
      box.innerHTML = '';
      if (!text) continue;
      const p = document.createElement('p');
      p.className = 'muted small';
      p.textContent = text;
      box.append(p);
    }
    // An empty marker dropdown is a control that looks broken. It
    // comes back with the digest it belongs to.
    const row = document.querySelector('.ws-ladder');
    if (row) row.hidden = true;
    const ladder = $('ws-ladder');
    if (ladder) ladder.innerHTML = '';
    syncWorkspaceSave();
    return;
  }
  const row = document.querySelector('.ws-ladder');
  if (row) row.hidden = false;

  let data;
  try {
    data = await getJSON(
      `/api/workbench?key=${encodeURIComponent(key)}`
      + names.map(n => `&enzymes=${encodeURIComponent(n)}`).join('')
      // The source picked in the main window, not a second picker
      // here: two pickers over one state is how they disagree.
      + (state.dnaSource
         ? `&dna=${encodeURIComponent(state.dnaSource)}` : ''));
  } catch (err) {
    $('ws-fragments').textContent = String(err.message || err);
    return;
  }
  workbenchData = data;

  $('ws-sub').textContent =
    `${data.molecule.name} — ${data.molecule.length.toLocaleString()} bp`;
  await drawWorkbenchMap(key, names, null);
  renderWorkbenchFragments(data);
  fillLadderPicker(data);
  renderWorkbenchGel(data, data.ladder.name);
  renderWorkbenchConditions(data);
  syncWorkspaceSave();
}

/* One band off the gel, as a molecule. It arrives as a tab of its
   own and is switched to, the way a cloning product is: leaving it
   behind the window that found it means exporting it is a puzzle. */
async function keepFragment(index) {
  const chosen = wsMolecule();
  const names = workbenchEnzymes();
  if (index < 0 || !chosen || !names.length) return;
  const route = `/api/digest/save?key=${encodeURIComponent(chosen.key)}`
    + `&piece=${index}`
    + names.map(n => `&enzymes=${encodeURIComponent(n)}`).join('')
    + (state.dnaSource ? `&dna=${encodeURIComponent(state.dnaSource)}` : '');
  const opened = await openInTab(() => getJSON(route));
  if (!opened) return;
  await refreshWorkspaceMolecules();
  toast(`${opened.name} is open in a tab of its own. `
        + 'Close this window to see it.');
}

async function drawWorkbenchMap(key, names, selection) {
  const parts = [`/api/map?key=${encodeURIComponent(key)}&cut=1`];
  for (const n of names) parts.push(`&enzymes=${encodeURIComponent(n)}`);
  if (selection) {
    parts.push(`&sel_start=${selection[0]}&sel_end=${selection[1]}`);
  }
  try {
    const res = await fetch(parts.join(''));
    $('ws-map').innerHTML = await res.text();
  } catch (err) {
    $('ws-map').textContent = String(err.message || err);
  }
}

function renderWorkbenchFragments(d) {
  const box = $('ws-fragments');
  box.innerHTML = '';

  if (d.uncut) {
    const p = document.createElement('p');
    p.className = 'warn-line';
    const m = d.methylation;
    /* "Does not cut" and "cannot cut here" are different facts, and
       the second one is actionable: grow the plasmid in another
       strain and the same enzyme works. Saying the first when the
       sites are there and methylated is confidently wrong. */
    if (m && m.site_count && !m.cutting) {
      const systems = [...new Set((m.affected || []).map(a => a.system))]
        .filter(Boolean);
      p.textContent =
        `${d.enzymes.join(', ')} ${d.enzymes.length === 1 ? 'has' : 'have'} `
        + `${m.site_count} site${m.site_count === 1 ? '' : 's'} here, but `
        + `${systems.length ? systems.join(' and ') + ' methylation'
                            : 'methylation'} blocks `
        + `${m.site_count === 1 ? 'it' : 'every one'} in `
        + `${m.source_label}, so nothing is cut. Grown in a strain `
        + 'without it, the digest works.';
    } else {
      p.textContent =
        `${d.enzymes.join(', ')} `
        + `${d.enzymes.length === 1 ? 'does' : 'do'} not cut this molecule, `
        + 'so there is nothing to run on a gel.';
    }
    box.append(p);

    const blockedFoot = methylationFootnote(d.methylation);
    if (blockedFoot) {
      const holder = document.createElement('div');
      holder.innerHTML = blockedFoot;
      box.append(holder);
    }
    return;
  }

  /* What the digest came to, before fifteen rows of it: the numbers
     you would read off a gel photograph and write in a notebook. */
  const total = d.fragments.reduce((sum, f) => sum + f.length, 0);
  const lengths = d.fragments.map((f) => f.length);
  const summary = document.createElement('p');
  summary.className = 'ws-digest-summary';
  const bits = [
    [`${d.cuts != null ? d.cuts : d.fragments.length}`,
      d.cuts === 1 ? 'cut' : 'cuts'],
    [`${d.fragments.length}`,
      d.fragments.length === 1 ? 'fragment' : 'fragments'],
  ];
  if (d.fragments.length > 1) {
    bits.push(
      [`${Math.max(...lengths).toLocaleString()} bp`, 'largest'],
      [`${Math.min(...lengths).toLocaleString()} bp`, 'smallest']);
  }
  if (d.gel.length !== d.fragments.length) {
    // Only when it differs: "17 fragments, 17 bands" is a line that
    // says nothing, and hides the one time it matters.
    bits.push([`${d.gel.length}`, 'bands the gel resolves']);
  }
  bits.push([`${total.toLocaleString()} bp`, 'in all']);
  for (const [value, label] of bits) {
    const span = document.createElement('span');
    span.innerHTML = '';
    const b = document.createElement('b');
    b.textContent = value;
    span.append(b, ` ${label}`);
    summary.append(span);
  }
  box.append(summary);

  const table = document.createElement('table');
  table.className = 'dd-table ws-frags';
  const head = document.createElement('tr');
  for (const h of ['Size', 'Share', 'From', 'To', 'Cut by', '', '']) {
    const th = document.createElement('th');
    th.textContent = h;
    head.append(th);
  }
  table.append(head);

  /* Sorted as the gel runs them, so the table and the lane beside it
     read in the same order. */
  const ordered = [...d.fragments].sort((a, b) => b.length - a.length);
  for (const f of ordered) {
    const tr = document.createElement('tr');
    tr.className = 'frag-row';
    const size = document.createElement('td');
    size.textContent = `${f.length.toLocaleString()} bp`;
    tr.append(size);

    /* How much of the molecule this piece is, drawn rather than
       described: on a gel the long band is the backbone and the
       short ones are what came out of it, and a column of numbers
       makes the reader work that out. */
    const share = document.createElement('td');
    share.className = 'frag-share';
    const bar = document.createElement('span');
    bar.className = 'frag-bar';
    bar.style.width = `${Math.max(2, Math.round(84 * f.length / total))}px`;
    bar.title = `${(100 * f.length / total).toFixed(1)}% of the molecule`;
    share.append(bar);
    tr.append(share);

    const cells = [
      (f.start + 1).toLocaleString(),
      f.end.toLocaleString(),
      `${f.left_enzyme || '—'} / ${f.right_enzyme || '—'}`,
      d.linearised ? 'the whole molecule, opened at the cut'
        : (f.wraps_origin ? 'crosses the origin' : ''),
    ];
    for (const text of cells) {
      const td = document.createElement('td');
      td.textContent = text;
      tr.append(td);
    }
    /* And it can be taken out of the gel. The band is what the next
       step uses -- it gets ligated, sequenced or run again -- and up
       to now the only way to have it was to read two coordinates off
       this row and cut the sequence out again by hand somewhere else.
       The row is numbered by the digest, not by this table, which is
       sorted the way the gel runs. */
    const keep = document.createElement('td');
    const open = document.createElement('button');
    open.type = 'button';
    open.className = 'frag-keep';
    open.textContent = 'Open';
    open.title = `Open this ${f.length.toLocaleString()} bp fragment as a `
      + 'molecule of its own';
    open.addEventListener('click', (event) => {
      event.stopPropagation();       // not also "show it on the map"
      keepFragment(d.fragments.indexOf(f));
    });
    keep.append(open);
    tr.append(keep);

    /* Clicking a fragment shows it apart on the map. This is the
       "dikhao us part ko alag" part: the size alone does not tell
       you which piece of the plasmid you are looking at. */
    tr.addEventListener('click', () => {
      for (const other of table.querySelectorAll('.frag-row')) {
        other.classList.remove('picked');
      }
      tr.classList.add('picked');
      drawWorkbenchMap($('ws-molecule').value, d.enzymes,
                       [f.start, f.end]);
      highlightGelBand(f.length);
    });
    table.append(tr);
  }
  box.append(table);

  /* How many pieces, and which enzymes cut exactly once. The unique
     cutters are what you navigate a plasmid by, and they were the one
     thing the standalone digest table said that this panel did not. */
  if (d.linearised) {
    const line = document.createElement('p');
    line.className = 'dd-verdict ok';
    line.textContent =
      `${d.enzymes.join(' and ')} cut${d.enzymes.length === 1 ? 's' : ''} `
      + `this plasmid once, so it is linearised: one piece of `
      + `${d.fragments[0].length.toLocaleString()} bp, not circular any more.`;
    box.append(line);
  } else if (d.enzymes.length === 1) {
    /* A single enzyme cutting more than once is the case this window
       used to answer badly: on a circle the number of cuts and the
       number of pieces are the same, so "4 fragments" never said that
       one enzyme had cut four times. */
    const line = document.createElement('p');
    line.className = 'dd-verdict';
    const sizes = [...d.bands].map((b) => `${b.toLocaleString()} bp`);
    line.textContent =
      `Single digest: ${d.enzymes[0]} cuts this `
      + `${d.molecule.circular ? 'plasmid' : 'molecule'} ${countWord(d.cuts)}, `
      + `giving ${d.fragments.length} fragments — `
      + `${sizes.slice(0, 8).join(', ')}`
      + (sizes.length > 8 ? `, and ${sizes.length - 8} more.` : '.');
    box.append(line);
  }

  /* What methylation did to this digest. The fragments above already
     have it applied, so without this line a blocked site is an
     invisible reason the bands came out as they did. */
  const foot = methylationFootnote(d.methylation);
  if (foot) {
    const holder = document.createElement('div');
    holder.innerHTML = foot;
    box.append(holder);
  }

  /* Only for a digest with two enzymes. With one, the verdict above
     has already said how many times it cut and into how many pieces,
     and "none of these cuts exactly once" reads as a second finding
     about some other set of enzymes. */
  if (d.enzymes.length === 1) return;

  const note = document.createElement('p');
  note.className = 'muted small';
  // The count is in the summary above; this line is only here for
  // the thing the summary cannot say -- which of the two navigates
  // the plasmid, and which of them cuts it to pieces.
  note.textContent = d.unique && d.unique.length
    ? `Unique cutter${d.unique.length === 1 ? '' : 's'}: `
      + `${d.unique.join(', ')}.`
    : 'Neither of these cuts exactly once.';
  box.append(note);
}

function countWord(n) {
  return n === 1 ? 'once' : (n === 2 ? 'twice' : `${n} times`);
}

function fillLadderPicker(d) {
  const sel = $('ws-ladder');
  sel.innerHTML = '';
  for (const l of d.ladder.choices) {
    const opt = document.createElement('option');
    opt.value = opt.textContent = l.name;
    sel.append(opt);
  }
  sel.value = d.ladder.name;
  $('ws-ladder-why').textContent = d.ladder.why;
}

/* ── the gel ─────────────────────────────────────────────────────── */

/* Distance travelled goes with the log of the size: that is what a gel
   does, and a linear axis would put every plasmid-sized band in a heap
   at the top. The scale is set from the ladder and the sample together
   so the two lanes can be read against each other. */
function gelPosition(size, low, high, top, bottom) {
  const span = Math.log10(high) - Math.log10(low) || 1;
  const along = (Math.log10(high) - Math.log10(size)) / span;
  return top + along * (bottom - top);
}

/* One gel, drawn for whoever asks. The digest window and the PCR
   window both want the same picture -- a marker lane, a sample lane,
   bands on a log scale with their sizes beside them -- and two
   copies of it would drift apart until the two windows disagreed
   about what an agarose gel looks like.

   `sample` is [{size, count, lengths, label}], already collapsed into
   the bands a gel can tell apart; this draws what it is given. */
function drawGel(box, { ladder, sample, markerLane, sampleLane, pick }) {
  box.innerHTML = '';
  const sizes = sample.map(b => b.size);
  if (!sizes.length) return;
  const all = [...ladder.bands, ...sizes];
  const low = Math.min(...all), high = Math.max(...all);
  /* Sized for the widest the labels can be -- "10,000" on the left,
     "5,269 bp x2" on the right -- and tall enough that a seventeen
     fragment digest spreads out instead of being nudged apart. */
  const TOP = 30, BOTTOM = 380, W = 330;
  const MARKER_X = 52, SAMPLE_X = 166, LANE_W = 84;

  const ns = 'http://www.w3.org/2000/svg';
  const svg = document.createElementNS(ns, 'svg');
  svg.setAttribute('class', 'wsg');

  const lane = (x, w, label) => {
    const rect = document.createElementNS(ns, 'rect');
    rect.setAttribute('x', x); rect.setAttribute('y', TOP - 8);
    rect.setAttribute('width', w);
    rect.setAttribute('height', BOTTOM - TOP + 20);
    rect.setAttribute('class', 'wsg-lane');
    svg.append(rect);
    const text = document.createElementNS(ns, 'text');
    text.setAttribute('x', x + w / 2); text.setAttribute('y', TOP - 14);
    text.setAttribute('class', 'wsg-lane-label');
    text.setAttribute('text-anchor', 'middle');
    text.textContent = label;
    svg.append(text);
  };

  // Named, not just "marker": which ladder is the first thing asked
  // of a gel photograph.
  lane(MARKER_X, LANE_W, markerLane);
  // Named, so a printed gel says what it is a picture of.
  lane(SAMPLE_X, LANE_W, sampleLane);

  /* Many bands crowd the small end of the gel, where two can be
     three pixels apart. The bands stay where they belong -- that is
     the picture -- and the sizes beside them are pushed down just
     enough to be read, with a hairline back to the band each names. */
  let lastLabel = -Infinity;
  const band = (x, w, size, cls, label, lengths) => {
    const y = gelPosition(size, low, high, TOP, BOTTOM);
    const rect = document.createElementNS(ns, 'rect');
    rect.setAttribute('x', x + 4); rect.setAttribute('y', y - 1.6);
    rect.setAttribute('width', w - 8); rect.setAttribute('height', 3.2);
    rect.setAttribute('class', cls);
    // Every length in this band, not the band's own size: a
    // co-migrating pair is drawn at their mean, which is neither of
    // the lengths a row beside the gel would ask for.
    if (label) rect.setAttribute('data-sizes', (lengths || [size]).join(' '));
    svg.append(rect);
    if (!label) return rect;
    const at = Math.max(y, lastLabel + 9.5);
    lastLabel = at;
    if (at - y > 1) {
      const tie = document.createElementNS(ns, 'path');
      tie.setAttribute('d', `M ${x + w - 3} ${y} L ${x + w + 2} ${at}`);
      tie.setAttribute('class', 'wsg-tie');
      svg.append(tie);
    }
    const text = document.createElementNS(ns, 'text');
    text.setAttribute('x', x + w + 6);
    text.setAttribute('y', at + 3.5);
    text.setAttribute('class', 'wsg-size');
    text.textContent = label;
    svg.append(text);
    return rect;
  };

  let lastRung = -Infinity;
  for (const size of ladder.bands) {
    band(MARKER_X, LANE_W, size, 'wsg-band marker', null);
    const y = gelPosition(size, low, high, TOP, BOTTOM);
    // A 50 bp ladder has rungs a pixel apart at the top. Same rule as
    // the sample sizes: the rung stays, its number moves.
    const at = Math.max(y, lastRung + 9.5);
    lastRung = at;
    if (at - y > 1) {
      const tie = document.createElementNS(ns, 'path');
      tie.setAttribute('d', `M ${MARKER_X + 3} ${y} L ${MARKER_X - 2} ${at}`);
      tie.setAttribute('class', 'wsg-tie');
      svg.append(tie);
    }
    const text = document.createElementNS(ns, 'text');
    text.setAttribute('x', MARKER_X - 6);
    text.setAttribute('y', at + 3.5);
    text.setAttribute('class', 'wsg-rung');
    text.setAttribute('text-anchor', 'end');
    text.textContent = size.toLocaleString();
    svg.append(text);
  }
  /* One band per thing the gel can tell apart, not one per fragment:
     two of the same size run together as one brighter band, and
     drawing two on top of each other claims a resolution no gel has.
     The count is written beside it, because "2,100 bp x2" is the
     difference between four bands and five fragments. */
  sample.forEach((b, i) => {
    const rect = band(SAMPLE_X, LANE_W, b.size,
      `wsg-band sample${b.count > 1 ? ' double' : ''}${b.cls ? ' ' + b.cls : ''}`,
      b.label, b.lengths);
    if (!pick) return;
    rect.classList.add('pickable');
    rect.addEventListener('click', () => pick(i, b));
  });
  // Tall enough for whatever the nudging pushed below the gel, so a
  // crowded lane is not a picture with its smallest sizes cut off.
  svg.setAttribute('viewBox',
    `0 0 ${W} ${Math.max(BOTTOM + 22,
                         Math.ceil(Math.max(lastLabel, lastRung)) + 18)}`);
  box.append(svg);
}

function renderWorkbenchGel(d, ladderName) {
  const box = $('ws-gel');
  box.innerHTML = '';
  if (d.uncut || !d.bands.length) return;
  const ladder = d.ladder.choices.find(l => l.name === ladderName)
    || d.ladder.choices[0];
  drawGel(box, {
    ladder,
    markerLane: shortLadder(ladder.name),
    sampleLane: d.enzymes.join(' + ') || 'digest',
    sample: d.gel.map(g => ({
      size: g.size,
      count: g.fragments,
      lengths: g.lengths,
      label: `${g.size.toLocaleString()} bp`
        + (g.fragments > 1 ? ` \u00d7${g.fragments}` : ''),
    })),
  });
}

/* Shortened to what fits the lane, which is narrower than the names
   the suppliers use. */
function shortLadder(name) {
  return name
    .replace(/ DNA Ladder$/, '')
    .replace(/^Lambda DNA-(\w+) Digest$/, '\u03bb/$1');
}

function highlightGelBand(size) {
  for (const rect of document.querySelectorAll('#ws-gel .wsg-band.sample')) {
    rect.classList.toggle('lit',
      (rect.dataset.sizes || '').split(' ').includes(String(size)));
  }
}

function renderWorkbenchConditions(d) {
  const box = $('ws-conditions');
  box.innerHTML = '';
  if (!d.conditions) {
    const p = document.createElement('p');
    p.className = 'muted small';
    p.textContent = d.enzymes.length
      ? 'Buffer advice is for one enzyme or two. With '
        + `${d.enzymes.length} there is no single recommendation to give.`
      : 'Pick an enzyme to see which buffer to cut it in.';
    box.append(p);
    return;
  }
  if (d.conditions.kind === 'single') {
    renderSingleDigestConditions(d.conditions, box);
    return;
  }
  renderDoubleDigest(d.conditions, box);
}

/* A single digest has a buffer question too, and it is not the same
   question: not "which one runs both" but "which one is this enzyme
   supplied with, and what do I incubate it at". */
function renderSingleDigestConditions(d, box) {
  if (!d.answerable) {
    const p = document.createElement('p');
    p.className = 'muted';
    p.textContent = d.why;
    box.append(p);
    return;
  }

  const verdict = document.createElement('p');
  verdict.className = 'dd-verdict ok';
  verdict.textContent = d.verdict;
  box.append(verdict);

  if (d.own_buffer) {
    /* The line people skip when they reach for CutSmart out of
       habit: this enzyme's buffer is its own, not one of the four. */
    const own = document.createElement('p');
    own.className = 'muted small';
    own.textContent =
      `${d.supplied} is ${d.enzyme}'s own buffer, not one of the four `
      + 'standard ones below. Those are what it manages elsewhere — read '
      + 'them before adding a second enzyme.';
    box.append(own);
  }

  if (d.temperature.note) {
    const t = document.createElement('p');
    t.className = 'warn-line';
    t.textContent = d.temperature.note;
    box.append(t);
  }

  const table = document.createElement('table');
  table.className = 'dd-table';
  const head = document.createElement('tr');
  for (const label of ['Buffer', d.enzyme, '']) {
    const th = document.createElement('th');
    th.textContent = label;
    head.append(th);
  }
  table.append(head);

  for (const o of d.options) {
    const tr = document.createElement('tr');
    if (o.supplied || o.usable) tr.className = 'works';
    for (const text of [o.buffer, o.label]) {
      const td = document.createElement('td');
      td.textContent = text;
      tr.append(td);
    }
    const last = document.createElement('td');
    if (o.supplied) {
      last.className = 'dd-ok';
      last.textContent = 'supplied in this';
    } else if (o.warning) {
      last.className = 'dd-warn';
      last.textContent = o.warning;
    } else if (o.usable) {
      last.className = 'dd-ok';
      last.textContent = 'works';
    }
    tr.append(last);
    table.append(tr);
  }
  box.append(table);

  const how = document.createElement('p');
  how.className = 'muted small';
  how.textContent =
    `Incubate at ${d.temperature.incubation}. Heat inactivation — `
    + `${d.heat_inactivation}.`;
  box.append(how);

  for (const note of d.notes) {
    const p = document.createElement('p');
    p.className = 'muted small';
    p.textContent = note;
    box.append(p);
  }

  const who = document.createElement('p');
  who.className = 'muted small';
  who.textContent = `${d.supplier}. ${d.approximate}`;
  box.append(who);
}

/* ── wiring ──────────────────────────────────────────────────────── */

function wireWorkspaces() {
  const back = $('ws-back');
  if (!back) return;
  back.addEventListener('click', closeWorkspace);
  // The same door, at the end of the bar where a window's close box
  // is. Back reads as "up one level", which is not what a box over
  // the whole page looks like it needs.
  const shut = $('ws-close');
  if (shut) shut.addEventListener('click', closeWorkspace);
  for (const id of ['open-dd']) {
    const button = $(id);
    if (button) button.addEventListener('click', () => openWorkspace('dd'));
  }
  const rc = $('open-rc');
  if (rc) rc.addEventListener('click', () => openWorkspace('rc'));

  document.addEventListener('keydown', (event) => {
    if (event.key === 'Escape' && openWorkspaceName
        && !document.querySelector('dialog[open]')) {
      closeWorkspace();
    }
  });

  for (const id of ['ws-molecule', 'ws-enz1', 'ws-enz2']) {
    const el = $(id);
    if (el) el.addEventListener('change', runWorkbench);
  }
  for (const id of ['ws-enz1', 'ws-enz2']) wireCombo(id);
  const double = $('ws-double');
  if (double) {
    double.addEventListener('click', () => {
      setWorkbenchDouble(!workbenchDouble);
      runWorkbench();
    });
  }
  setWorkbenchDouble(false);
  for (const side of Object.keys(RC_SIDES)) {
    const input = $(RC_SIDES[side].search);
    // Through fillCloningList, so the search narrows what the set
    // left rather than going back to all six hundred.
    if (input) input.addEventListener('input', () => fillCloningList(side));
  }
  const ladder = $('ws-ladder');
  if (ladder) {
    ladder.addEventListener('change', () => {
      if (workbenchData) renderWorkbenchGel(workbenchData, ladder.value);
    });
  }
}

wireWorkspaces();

/* ── the restriction cloning wizard ──────────────────────────────

   Three steps, because the experiment has three. Shown all at once
   the window asks for nine decisions before answering anything, and
   the one that decides whether the cloning works -- which piece of
   each digest you actually want -- gets made last, by a default. */

let cloningChoice = { vector: null, insert: null, orient: 0 };

const RC = {
  step: 1,
  //: The last /api/clonecut answer per side, so a step can be
  //: re-entered without cutting again.
  cut: { vector: null, insert: null },
  product: null,
  saved: null,
};

/** The enzymes chosen on one side, without blanks or a repeat. */
function rcEnzymes(side) {
  const ids = side === 'vector' ? ['rc-venz1', 'rc-venz2']
                                : ['rc-ienz1', 'rc-ienz2'];
  const names = ids.map((i) => ($(i) ? $(i).value : '')).filter(Boolean);
  return [...new Set(names)];
}

const COMPLEMENT = { A: 'T', T: 'A', G: 'C', C: 'G', N: 'N' };
const complement = (s) =>
  [...s].map((b) => COMPLEMENT[b.toUpperCase()] || b).join('');

/* What to write over one end of a piece: who cut it, and what it
   left behind. "end" where nothing cut it -- the molecule was
   already linear and this is where it stopped. */
function endCaption(end) {
  if (!end) return '';
  const who = end.enzyme || 'end';
  const over = end.overhang || '';
  if (!over) return `${who} · blunt`;
  return `${who} · ${over.length}-base ${end.kind || ''} ${over}`
    .replace(/\s+/g, ' ').trim();
}

/* A sticky end drawn as what it is: a stagger between two strands.
   Which strand sticks out is the whole point -- two 5' ends anneal,
   a 5' and a 3' do not, however alike the letters look written in
   one line. */
function stickyHtml(sticky, side, { labels = true, caption = '' } = {}) {
  /* The enzyme and the kind of end, written over the strands they
     belong to. The two ends of a piece used to be two blocks of
     bases with the enzymes named together on a line below, which
     left you to work out that the first name went with the first
     block -- and the two blocks, side by side with no gap between
     them, read as one sequence with a stray 5' in the middle. */
  const cap = caption
    ? `<div class="sticky-cap">${escapeHtml(caption)}</div>` : '';
  if (!sticky || !sticky.strand) {
    return `<div class="sticky blunt">${cap}`
      + '<span class="muted small">blunt</span></div>';
  }
  const n = sticky.overhang.length;
  const pad = '\u00a0'.repeat(n);
  const topOver = sticky.strand === 'top' ? sticky.overhang : pad;
  const botOver = sticky.strand === 'top' ? pad : complement(sticky.overhang);
  const topFlank = sticky.flank;
  const botFlank = complement(sticky.flank);
  const cls = (s) => (s.trim() ? 'over' : 'gap');
  const run = (over, flank, ell) => (side === 'left'
    ? `<span class="${cls(over)}">${over}</span>${flank}${ell}`
    : `${ell}${flank}<span class="${cls(over)}">${over}</span>`);
  const ell = '<span class="muted">\u2026</span>';
  // The right-hand half of a junction drops its 5'/3' labels: the
  // two strands are the same two, and a second pair in the middle of
  // the picture reads as two molecules rather than one join.
  const tag = (mark) => (labels ? `<i>${mark}</i>` : '');
  return `<div class="sticky ${side}" aria-label="${
    escapeHtml(caption ? caption + ', ' : '')}${
    escapeHtml(sticky.kind)} overhang ${escapeHtml(sticky.overhang)}">`
    + cap
    + `<div class="sticky-row">${tag("5'")}${run(topOver, topFlank, ell)}</div>`
    + `<div class="sticky-row">${tag("3'")}${run(botOver, botFlank, ell)}</div>`
    + `</div>`;
}

function rcWarnings(box, list) {
  box.innerHTML = '';
  for (const w of list || []) {
    const p = document.createElement('p');
    p.className = w.kind === 'single' ? 'warn-line' : 'dd-verdict none';
    p.textContent = w.text;
    box.append(p);
  }
}

/** Cut one side's molecule and draw what came out. */
/* What to say under a molecule that has been picked but not yet cut.
   Circular and linear are different problems, and which one you have
   decides what to do next, so the note says which it is rather than
   asking for an enzyme and leaving you to work out why. */
function rcUncutNote(side, known) {
  const circular = known ? known.circular : null;
  const size = known ? `${known.length.toLocaleString()} bp ` : '';
  if (side === 'vector') {
    if (circular === false) {
      return `<p class="muted small">This vector is already linear `
        + `(${size}long). Cut it if you want ends that match the `
        + `insert; choose the enzymes above.</p>`;
    }
    return `<p class="muted small">A ${size}circle. Choose the enzymes `
      + 'that open it, and the pieces appear here.</p>';
  }
  if (circular === false) {
    return `<p class="muted small">This insert is already linear `
      + `(${size}long) — a PCR product or a fragment. Cut it with the `
      + 'enzymes whose ends match the vector, and the pieces appear '
      + 'here.</p>';
  }
  return `<p class="muted small"><b>This insert is circular</b> `
    + `(${size}long), so it cannot be ligated as it is: it has to be `
    + 'cut out first. Choose the enzymes that flank the piece you '
    + 'want — the same pair as the vector, where you can, so the ends '
    + 'meet.</p>';
}

async function rcCut(side) {
  const key = $(side === 'vector' ? 'rc-vector' : 'rc-insert').value;
  const names = rcEnzymes(side);
  const warnBox = $(side === 'vector' ? 'rc-vwarn' : 'rc-iwarn');
  const pieceBox = $(side === 'vector' ? 'rc-vfrags' : 'rc-ifrags');
  // Nothing picked yet. Said, rather than left blank: an empty
  // column under a heading reads as a result, and the result it
  // reads as is "no pieces".
  const mapBox = $(side === 'vector' ? 'rc-map' : 'rc-imap');
  if (!key) {
    RC.cut[side] = null;
    warnBox.innerHTML = '';
    if (mapBox) mapBox.innerHTML = '';
    pieceBox.innerHTML =
      `<p class="muted small">Choose ${side === 'vector' ? 'a vector'
        : 'an insert'} and an enzyme, and the pieces appear here.</p>`;
    rcSyncNav();
    return;
  }
  if (!names.length) {
    RC.cut[side] = null;
    warnBox.innerHTML = '';
    /* The map goes up the moment a molecule is picked, with nothing
       marked on it. Waiting for an enzyme as well meant picking a
       vector from the list changed nothing you could see, and an
       empty panel beside a chosen plasmid reads as "no molecule"
       rather than "no enzymes yet". The PCR window already works
       this way. */
    await rcDrawMap(side, key, []);
    const known = workspaceMolecules.get(String(key));
    pieceBox.innerHTML = rcUncutNote(side, known);
    rcSyncNav();
    return;
  }
  let d;
  try {
    d = await getJSON(
      `/api/clonecut?key=${encodeURIComponent(key)}&side=${side}`
      + names.map((n) => `&enzymes=${encodeURIComponent(n)}`).join('')
      + (state.dnaSource ? `&dna=${encodeURIComponent(state.dnaSource)}` : ''));
  } catch (err) {
    warnBox.textContent = String(err.message || err);
    return;
  }
  RC.cut[side] = d;
  rcTips(side, d);

  /* The two sides have to be cut with ends that meet. Said here,
     while the second digest is being chosen, rather than two steps
     later when the ligation quietly produces nothing. */
  const extra = [];
  if (side === 'insert' && RC.cut.vector) {
    const v = RC.cut.vector.enzymes.join(' + ');
    const i = d.enzymes.join(' + ');
    if (v && i && v !== i) {
      extra.push({
        kind: 'mismatch',
        text: `The vector was cut with ${v} and the insert with ${i}. `
          + 'Different enzymes can still leave matching ends -- BamHI and '
          + 'BglII do -- but most do not, and step 3 will say so. Use the '
          + "same pair unless you meant this.",
      });
    }
  }
  rcWarnings(warnBox, [...(d.warnings || []), ...extra]);
  rcRenderPieces(side, d);
  await rcDrawMap(side, key, names);
  rcSyncNav();
}

/* The piece you keep is the decision this step exists for, so it is
   a choice on screen and not a default applied quietly. Largest
   first: a backbone and an insert are usually among the big pieces,
   and a site that repeats can bury them under a dozen small ones. */
function rcRenderPieces(side, d) {
  const box = $(side === 'vector' ? 'rc-vfrags' : 'rc-ifrags');
  box.innerHTML = '';
  if (!d.fragments.length) {
    const p = document.createElement('p');
    p.className = 'muted small';
    p.textContent = 'Nothing was cut, so there are no pieces to choose.';
    box.append(p);
    return;
  }
  // A sensible first guess, left changeable: the backbone is the big
  // piece of a vector digest, the insert the big piece of its own.
  if (cloningChoice[side] === null) {
    cloningChoice[side] = d.fragments.reduce(
      (best, f) => (f.length > d.fragments[best].length ? f.index : best), 0);
  }
  const ordered = [...d.fragments].sort((a, b) => b.length - a.length);
  for (const f of ordered) {
    const card = document.createElement('label');
    card.className = 'rc-piece'
      + (f.index === cloningChoice[side] ? ' picked' : '');
    const radio = document.createElement('input');
    radio.type = 'radio';
    radio.name = `rc-piece-${side}`;
    radio.checked = f.index === cloningChoice[side];
    radio.addEventListener('change', () => {
      cloningChoice[side] = f.index;
      cloningChoice.orient = 0;
      rcRenderPieces(side, d);
      rcSyncNav();
    });
    const body = document.createElement('div');
    body.className = 'rc-piece-body';

    const head = document.createElement('p');
    head.className = 'rc-piece-head';
    head.innerHTML = `<b>${f.length.toLocaleString()} bp</b>`
      + (f.from ? ` <span class="muted small">${f.from.toLocaleString()}–`
                  + `${f.to.toLocaleString()}</span>` : '');
    body.append(head);

    if (f.features.length) {
      const what = document.createElement('p');
      what.className = 'muted small rc-piece-what';
      what.textContent = f.features.slice(0, 6).join(', ')
        + (f.features.length > 6 ? ` +${f.features.length - 6} more` : '');
      body.append(what);
    }

    const ends = document.createElement('div');
    ends.className = 'rc-piece-ends';
    ends.innerHTML =
      stickyHtml(f.left.sticky, 'left', { caption: endCaption(f.left) })
      + stickyHtml(f.right.sticky, 'right', { caption: endCaption(f.right) });
    body.append(ends);

    card.append(radio, body);
    box.append(card);
  }
}

async function rcDrawMap(side, key, names) {
  const box = $(side === 'vector' ? 'rc-map' : 'rc-imap');
  if (!box) return;
  try {
    const res = await fetch(
      `/api/map?mol=${encodeURIComponent(key)}&cut=1&enzymes=`
      + names.map(encodeURIComponent).join('&enzymes=')
      + (state.dnaSource ? `&dna=${encodeURIComponent(state.dnaSource)}` : ''));
    box.innerHTML = await res.text();
  } catch (err) {
    box.textContent = String(err.message || err);
  }
}
function renderOrientation(d) {
  const box = $('rc-orientation');
  box.innerHTML = '';
  const p = d.product;
  if (!p || !p.choices.length) return;

  const line = document.createElement('p');
  line.className = 'rc-orient-line';
  line.textContent = p.sense > 0
    ? 'The insert is in the same sense as the molecule it came from.'
    : 'The insert went in reversed from the molecule it came from.';
  box.append(line);

  if (p.choices.length < 2) return;

  const row = document.createElement('div');
  row.className = 'rc-orient';
  const label = document.createElement('span');
  label.className = 'muted small';
  label.textContent = 'Both ways round ligate:';
  row.append(label);
  for (const c of p.choices) {
    const b = document.createElement('button');
    b.type = 'button';
    b.className = 'rc-orient-btn' + (c.index === p.orientation ? ' picked' : '');
    b.textContent = c.label;
    b.addEventListener('click', () => {
      cloningChoice.orient = c.index;
      runCloning();
    });
    row.append(b);
  }
  box.append(row);
}

/* The orientation only means something if something reads it. */
function renderReading(d) {
  const box = $('rc-reading');
  box.innerHTML = '';
  const p = d.product;
  if (!p || !p.needs_reading) return;

  const line = document.createElement('p');
  if (!p.reading) {
    line.className = 'warn-line';
    line.textContent =
      'Nothing on the product transcribes the insert in this '
      + 'orientation: there is no promoter upstream of it on its own '
      + 'strand.';
  } else if (p.reading.blocked_by) {
    line.className = 'warn-line';
    line.textContent =
      `The nearest promoter upstream is ${p.reading.promoter}, `
      + `${p.reading.gap.toLocaleString()} bp away, but ${p.reading.blocked_by} `
      + 'lies between them and ends the transcript first.';
  } else if (p.reading.behind) {
    line.className = 'warn-line';
    line.textContent =
      `${p.reading.promoter} is ${p.reading.gap.toLocaleString()} bp upstream, `
      + `but ${p.reading.behind} sits between them. A promoter reads the `
      + 'first thing after it, so the insert is downstream of that, not '
      + 'expressed from this promoter.';
  } else {
    line.className = 'dd-verdict ok';
    line.textContent =
      `${p.reading.promoter} reads it, ${p.reading.gap.toLocaleString()} bp `
      + 'upstream on the same strand.';
  }
  box.append(line);
}

function renderProductFeatures(d) {
  const box = $('rc-product-features');
  box.innerHTML = '';
  const p = d.product;
  if (!p) return;

  if (!p.placed) {
    /* The ligation worked but the fragments could not be located in
       the product sequence, so features were not carried. Better to
       say so than to show a map that looks complete and is not. */
    const warn = document.createElement('p');
    warn.className = 'warn-line';
    warn.textContent =
      'The product sequence is right, but the pieces could not be '
      + 'located in it, so no annotations were carried over.';
    box.append(warn);
  }

  if (p.features.length) {
    const h = document.createElement('h3');
    h.className = 'rc-sub';
    h.textContent = `${p.features.length} features carried over`;
    const list = document.createElement('ul');
    list.className = 'rc-feats';
    for (const f of p.features) {
      const li = document.createElement('li');
      const kind = document.createElement('span');
      kind.className = 'rc-ftype';
      kind.textContent = f.type;
      const name = document.createElement('span');
      name.textContent = f.label || '(unnamed)';
      const where = document.createElement('span');
      where.className = 'rc-fat';
      where.textContent =
        `${(f.start + 1).toLocaleString()}–${f.end.toLocaleString()}`
        + (f.strand < 0 ? ' ←' : '');
      li.append(kind, name, where);
      list.append(li);
    }
    box.append(h, list);
  }

  /* An annotation the enzyme cut through is gone from the product.
     The user put it there, so losing one silently would make the map
     quietly wrong. */
  /* Whole features of the vector that went out with the fragment
     that was not kept. Only the vector's: its other fragments are
     the thing being kept, while the insert molecule's were never
     wanted. */
  if (p.removed && p.removed.length) {
    const warn = document.createElement('p');
    warn.className = 'warn-line';
    warn.textContent =
      'Cutting the vector removed '
      + p.removed.map(r => r.label || r.type).join(', ')
      + ', which is not on the product.';
    box.append(warn);
  }

  if (p.broken.length) {
    const warn = document.createElement('p');
    warn.className = 'warn-line';
    warn.textContent =
      'A cut went through '
      + p.broken.map(b => `${b.label || b.type} (${b.from})`).join(', ')
      + `, so ${p.broken.length === 1 ? 'it is' : 'they are'} not on the product.`;
    box.append(warn);
  }
}

async function fillInsertTypes() {
  const sel = $('rc-itype');
  if (!sel || sel.options.length) return;
  try {
    const d = await getJSON('/api/inserttypes');
    for (const t of d.types) {
      const o = document.createElement('option');
      o.value = t.key;
      o.textContent = `${t.name} (${t.key})`;
      sel.append(o);
    }
    sel.value = 'CDS';
  } catch (err) {
    /* The picker is a convenience; without it the product still
       builds, with the default type. */
  }
}


/* ── step 3: the ligation ──────────────────────────────────────── */

async function drawProductMap(url, d) {
  const box = $('rc-pmap'), note = $('rc-pmap-note');
  if (!d.ready) {
    box.innerHTML = '';
    // "No product yet" is true of every state before the last one.
    // Which step is outstanding is the thing worth saying.
    note.textContent = cloningNextStep(d);
    return;
  }
  try {
    const res = await fetch(url);
    box.innerHTML = await res.text();
  } catch (err) {
    box.textContent = String(err.message || err);
    return;
  }
  const p = d.product;
  if (!p) { note.textContent = ''; return; }
  const sign = p.grew_by >= 0 ? '+' : '−';
  note.textContent =
    `${p.length.toLocaleString()} bp — ${sign}${Math.abs(p.grew_by).toLocaleString()} bp`
    + ` on the ${p.vector_length.toLocaleString()} bp vector.`;
}

/** What is still missing, in the order it has to be supplied. */
function cloningNextStep(d) {
  if (!d.vector.enzymes.length || !d.insert.enzymes.length) {
    return 'Go back and cut both molecules, and the product appears here.';
  }
  if (!d.vector.fragments.length || !d.insert.fragments.length) {
    const which = !d.vector.fragments.length ? 'vector' : 'insert';
    return `Those enzymes do not cut the ${which}.`;
  }
  if (!d.chosen) return 'Choose which piece to use from each digest.';
  return d.why || 'Those ends will not ligate.';
}

async function runCloning() {
  const vector = $('rc-vector').value, insert = $('rc-insert').value;
  const venz = rcEnzymes('vector'), ienz = rcEnzymes('insert');
  if (!vector || !insert) return;

  const parts = [`/api/cloning?vector=${encodeURIComponent(vector)}`,
                 `&insert=${encodeURIComponent(insert)}`];
  for (const n of venz) parts.push(`&venz=${encodeURIComponent(n)}`);
  for (const n of ienz) parts.push(`&ienz=${encodeURIComponent(n)}`);
  if (cloningChoice.vector !== null) parts.push(`&vpiece=${cloningChoice.vector}`);
  if (cloningChoice.insert !== null) parts.push(`&ipiece=${cloningChoice.insert}`);
  const itype = $('rc-itype').value, ilabel = $('rc-ilabel').value.trim();
  if (itype) parts.push(`&itype=${encodeURIComponent(itype)}`);
  if (ilabel) parts.push(`&ilabel=${encodeURIComponent(ilabel)}`);
  parts.push(`&orient=${cloningChoice.orient}`);
  const url = parts.join('');

  let d;
  try {
    d = await getJSON(url);
  } catch (err) {
    $('rc-compat').textContent = String(err.message || err);
    return;
  }
  RC.product = d.ready ? url : null;
  renderCloningResult(d);
  rcJunctions(d);
  rcSizes(d);
  rcProtocol(d);
  rcScheme();
  await drawProductMap(url.replace('/api/cloning?', '/api/cloningmap?'), d);
  // What used to be three buttons here is the window's Save menu and
  // its Done button now, and syncWorkspaceSave reads RC.product.
  syncWorkspaceSave();
}

function renderCloningResult(d) {
  // The band is drawn once before this runs, when the product is
  // not yet known, and again here once it is. Drawing it only
  // beforehand left the arrow and the product permanently missing.
  RC.lastProduct = (d && d.product) || null;
  const compat = $('rc-compat');
  const product = $('rc-product');
  compat.innerHTML = '';
  product.innerHTML = '';

  /* A line the colour of a failure, shown before the first choice,
     reads as one. Amber is for a choice that did not work. */
  if (d.why) {
    const p = document.createElement('p');
    p.className = (d.ready || d.waiting) ? 'muted' : 'dd-verdict none';
    p.textContent = d.why;
    compat.append(p);
  }

  if (d.same_molecule) {
    const p = document.createElement('p');
    p.className = 'warn-line';
    p.textContent =
      'The vector and the insert are the same molecule. Go back to step 2 '
      + 'and choose or paste the other one, unless you really mean to move '
      + 'a piece of this plasmid within itself.';
    compat.append(p);
  }

  renderOrientation(d);
  renderReading(d);
  renderProductFeatures(d);

  /* The warnings are the point of this view. Both describe reactions
     that succeed and give you the wrong thing, which a product list
     cannot show you -- every product in it is real. */
  for (const w of d.warnings || []) {
    const p = document.createElement('p');
    p.className = 'warn-line';
    p.textContent = w.text;
    compat.append(p);
  }
}

/* What to do at the bench with the enzymes just chosen.

   Advice, not a finding: a standard recipe reads as something
   measured off this molecule if it sits among the warnings, so it
   gets a box of its own, labelled. */
function rcTips(side, d) {
  const box = $(side === 'vector' ? 'rc-vtips' : 'rc-itips');
  if (!box) return;
  const tips = (d && d.tips) || [];
  if (!tips.length) { box.hidden = true; box.innerHTML = ''; return; }
  box.innerHTML = '<h4>At the bench</h4>';
  for (const t of tips) {
    const row = document.createElement('p');
    row.className = 'rc-tip';
    const head = document.createElement('b');
    head.textContent = t.head;
    const body = document.createElement('span');
    body.textContent = t.text;
    row.append(head, body);
    box.append(row);
  }
  box.hidden = false;
}

/* The bench steps for the cloning just designed, once there is one.

   Shown only on a ligation that works. A protocol under a product
   that will not form is a recipe for an experiment nobody can run. */
function rcProtocol(d) {
  const box = $('rc-protocol');
  if (!box) return;
  const steps = (d && d.protocol) || [];
  if (!steps.length) { box.hidden = true; box.innerHTML = ''; return; }
  box.innerHTML = '<h4>Suggested protocol</h4>';
  const ol = document.createElement('ol');
  for (const st of steps) {
    const li = document.createElement('li');
    const head = document.createElement('b');
    head.textContent = `${st.title}. `;
    li.append(head, document.createTextNode(st.text));
    ol.append(li);
  }
  const caveat = document.createElement('p');
  caveat.className = 'rc-caveat';
  caveat.textContent = 'A starting point, not a validated protocol. '
    + 'Buffer and temperature are from NEB\u2019s chart; the masses '
    + 'follow from the two lengths at a 3:1 molar ratio.';
  box.append(ol, caveat);
  box.hidden = false;
}

/* The two joins, drawn as the ends that make them. A ligation is
   two annealings, and seeing the letters line up is the check a
   person can actually make.

   The verdicts come from the server, which knows which way round the
   piece went in. Worked out again here, a diagram would always draw
   the unflipped pairing and call a ligation that works a mismatch. */
function rcJunctions(d) {
  const box = $('rc-junctions');
  box.innerHTML = '';
  for (const j of d.junctions || []) {
    const row = document.createElement('div');
    row.className = 'rc-junction' + (j.anneals ? ' fits' : ' misfits');
    const h = document.createElement('p');
    h.className = 'rc-junction-head';
    h.textContent = j.title;
    const pair = document.createElement('div');
    pair.className = 'rc-junction-pair';
    pair.innerHTML = stickyHtml(j.left.sticky, 'right')
                   + stickyHtml(j.right.sticky, 'left', { labels: false });
    const verdict = document.createElement('p');
    verdict.className = 'muted small';
    verdict.textContent = j.anneals
      ? `${j.left.label} meets ${j.right.label} — these anneal.`
      : `${j.left.label} against ${j.right.label} — these do not.`;
    row.append(h, pair, verdict);
    box.append(row);
  }
}

/* What went in and what came out. The number people check first is
   the total, and the number that tells them it worked is the
   difference, so both are given rather than left to be subtracted. */
function rcSizes(d) {
  const dl = $('rc-sizes');
  dl.innerHTML = '';
  const v = RC.cut.vector, i = RC.cut.insert, p = d.product;
  RC.lastProduct = p || null;
  const vf = v && v.fragments.find(f => f.index === cloningChoice.vector);
  const pf = i && i.fragments.find(f => f.index === cloningChoice.insert);
  const bp = (n) => `${Number(n).toLocaleString()} bp`;
  const rows = [];
  if (v) rows.push(['Vector, whole', bp(v.length)]);
  if (vf) rows.push(['Backbone kept', bp(vf.length)]);
  if (v && vf) rows.push(['Vector dropped', bp(v.length - vf.length)]);
  if (i) rows.push(['Insert source', bp(i.length)]);
  if (pf) rows.push(['Insert piece', bp(pf.length)]);
  if (p) {
    rows.push(['Product', bp(p.length)
      + (p.circular ? ' circular' : ' linear')]);
    const sign = p.grew_by >= 0 ? '+' : '−';
    rows.push(['Change on the vector',
               `${sign}${Math.abs(p.grew_by).toLocaleString()} bp`]);
  }
  for (const [k, val] of rows) {
    const dt = document.createElement('dt');
    dt.textContent = k;
    const dd = document.createElement('dd');
    dd.textContent = val;
    dl.append(dt, dd);
  }
}

/* A product you can see but not open is a picture of an experiment,
   not its result. */
async function rcSave() {
  if (!RC.product) return;
  try {
    const d = await openInTab(
      () => getJSON(RC.product.replace('/api/cloning?', '/api/cloningsave?')));
    if (!d) return;
    RC.saved = d;
    await refreshWorkspaceMolecules();
    $('rc-save-note').textContent =
      `Opened as "${d.name}", in a tab of its own.`;
  } catch (err) {
    $('rc-save-note').textContent = String(err.message || err);
  }
}

/* ── pasting an insert ─────────────────────────────────────────── */

/* The common case: the insert is a PCR product or a synthesised
   gene that was never a tab. */
async function rcPasteInsert() {
  const text = $('rc-paste-seq').value.trim();
  const note = $('rc-paste-note');
  if (!text) { note.textContent = 'Paste a sequence first.'; return; }
  const name = $('rc-paste-name').value.trim() || 'insert';
  const body = text.startsWith('>') ? text : `>${name}\n${text}`;
  try {
    // The same path a file takes, so the pasted insert becomes a
    // real molecule with a tab of its own rather than a string this
    // window holds privately.
    const record = await openInTab(
      () => postJSON('/api/open', { name, text: body }));
    if (!record) { note.textContent = 'That did not read as DNA.'; return; }
    await refreshWorkspaceMolecules();
    const picker = $('rc-insert');
    const match = [...picker.options].find(
      (o) => Number(o.value) === Number(record.key));
    if (match) picker.value = match.value;
    note.textContent = `Opened "${name}". It is chosen as the insert.`;
    $('rc-paste-box').open = false;
    cloningChoice.insert = null;
    fillCloningList('insert');
    await rcCut('insert');
  } catch (err) {
    note.textContent = String(err.message || err);
  }
}

/* ── the stepper ───────────────────────────────────────────────── */

//: What each step needs before the next one means anything.
function rcStepDone(step) {
  if (step === 1) {
    return !!(RC.cut.vector && RC.cut.vector.ready
              && cloningChoice.vector !== null);
  }
  if (step === 2) {
    return !!(RC.cut.insert && RC.cut.insert.ready
              && cloningChoice.insert !== null);
  }
  return true;
}

function rcWhyBlocked(step) {
  const d = RC.cut[step === 1 ? 'vector' : 'insert'];
  const what = step === 1 ? 'vector' : 'insert';
  if (!d) return `Choose the ${what} and an enzyme to cut it with.`;
  if (d.absent.length) {
    return `${d.absent.join(' and ')} ${d.absent.length === 1 ? 'does' : 'do'}`
      + ` not cut the ${what}. Choose an enzyme that does.`;
  }
  if (!d.fragments.length) return `The ${what} was not cut.`;
  return `Choose which piece of the ${what} to use.`;
}

/* The whole cloning as one picture, under all three steps.

   The steps are a list of decisions and a list does not show that
   the three are one operation: a piece comes out of the vector, a
   piece comes out of the insert, and one goes where the other was.
   The band fills in as they are decided rather than appearing
   finished at the end, so the picture is of this experiment at this
   moment and not of cloning in general. */
async function rcScheme() {
  const fig = $('rc-scheme'), art = $('rc-scheme-art');
  if (!fig || !art) return;
  const v = RC.cut.vector, i = RC.cut.insert;
  const vf = v && v.fragments.find(f => f.index === cloningChoice.vector);
  if (!vf) { fig.hidden = true; art.innerHTML = ''; return; }

  const q = new URLSearchParams();
  q.set('blen', vf.length);
  q.set('bleft', vf.left.enzyme || '');
  q.set('bright', vf.right.enzyme || '');
  q.set('bname', v.name || '');
  q.set('dropped', Math.max(0, v.length - vf.length));
  // Which strand protrudes is already settled where the fragment
  // was cut. Sent rather than re-derived: a convention worked out
  // twice is a convention that disagrees with itself.
  q.set('blstrand', vf.left.sticky.strand);
  q.set('brstrand', vf.right.sticky.strand);
  q.set('blover', vf.left.sticky.overhang);
  q.set('brover', vf.right.sticky.overhang);

  const pf = i && i.fragments.find(f => f.index === cloningChoice.insert);
  if (pf) {
    q.set('ilen', pf.length);
    q.set('ileft', pf.left.enzyme || '');
    q.set('iright', pf.right.enzyme || '');
    q.set('iname', $('rc-ilabel') && $('rc-ilabel').value.trim()
                   || i.name || '');
    q.set('ilstrand', pf.left.sticky.strand);
    q.set('irstrand', pf.right.sticky.strand);
    q.set('ilover', pf.left.sticky.overhang);
    q.set('irover', pf.right.sticky.overhang);
    // Only once it is real: a product drawn from the two pieces
    // before they are known to join would be a promise, not a result.
    if (RC.step === 3 && RC.lastProduct) {
      q.set('plen', RC.lastProduct.length);
    }
  }

  try {
    const res = await fetch(`/api/cloningscheme?${q}`);
    if (!res.ok) { fig.hidden = true; return; }
    art.innerHTML = await res.text();
    fig.hidden = false;
  } catch {
    fig.hidden = true;
  }
}

function rcSyncNav() {
  for (const li of document.querySelectorAll('#rc-steps li')) {
    const n = Number(li.dataset.step);
    li.classList.toggle('current', n === RC.step);
    li.classList.toggle('done', n < RC.step && rcStepDone(n));
  }
  for (const section of document.querySelectorAll('.rc-stage')) {
    section.hidden = Number(section.dataset.step) !== RC.step;
  }
  const back = $('rc-back'), next = $('rc-next'), hint = $('rc-hint');
  if (back) back.disabled = RC.step === 1;
  if (next) {
    next.hidden = RC.step === 3;
    next.disabled = !rcStepDone(RC.step);
  }
  if (hint) {
    hint.textContent = RC.step === 3 ? ''
      : (rcStepDone(RC.step) ? '' : rcWhyBlocked(RC.step));
  }
  rcScheme();
}

async function rcGoto(step) {
  RC.step = Math.min(3, Math.max(1, step));
  rcSyncNav();
  if (RC.step === 3) await runCloning();
  if (RC.step === 2 && !RC.cut.insert) await rcCut('insert');
}

/* ── wiring ────────────────────────────────────────────────────── */

function wireCloning() {
  fillInsertTypes();

  for (const side of Object.keys(RC_SIDES)) {
    for (const id of RC_SIDES[side].slots) wireCombo(id);
  }

  for (const [id, side] of [['rc-venz1', 'vector'], ['rc-venz2', 'vector'],
                            ['rc-ienz1', 'insert'], ['rc-ienz2', 'insert']]) {
    const el = $(id);
    if (!el) continue;
    el.addEventListener('change', () => {
      // A different digest makes the old fragment index meaningless:
      // piece 2 of one digest is not piece 2 of another, and keeping
      // it would silently clone something else.
      cloningChoice[side] = null;
      cloningChoice.orient = 0;
      fillCloningList(side);
      rcCut(side);
    });
  }

  for (const [id, side] of [['rc-vector', 'vector'], ['rc-insert', 'insert']]) {
    const el = $(id);
    if (!el) continue;
    el.addEventListener('change', () => {
      cloningChoice[side] = null;
      cloningChoice.orient = 0;
      fillCloningList(side);
      rcCut(side);
    });
  }

  for (const id of ['rc-itype', 'rc-ilabel']) {
    const el = $(id);
    if (el) el.addEventListener('change', () => {
      if (RC.step === 3) runCloning();
    });
  }

  const same = $('rc-same-enz');
  if (same) {
    same.addEventListener('click', () => {
      const names = rcEnzymes('vector');
      $('rc-ienz1').value = names[0] || '';
      $('rc-ienz2').value = names[1] || '';
      // The boxes are what the reader sees; the selects behind them
      // are only the model, so a copied choice that does not reach
      // the boxes has not happened as far as anyone can tell.
      fillCloningList('insert');
      cloningChoice.insert = null;
      rcCut('insert');
    });
  }

  const open = $('pcr-open');
  if (open) open.addEventListener('click', () => keepAmplicon(false));
  const grab = $('pcr-download');
  if (grab) grab.addEventListener('click', () => keepAmplicon(true));

  const go = $('rc-paste-go');
  if (go) go.addEventListener('click', rcPasteInsert);
  const back = $('rc-back'), next = $('rc-next');
  if (back) back.addEventListener('click', () => rcGoto(RC.step - 1));
  if (next) next.addEventListener('click', () => rcGoto(RC.step + 1));
  for (const li of document.querySelectorAll('#rc-steps li')) {
    li.addEventListener('click', () => {
      const n = Number(li.dataset.step);
      // Forward only as far as the steps before it allow.
      if (n <= RC.step || rcStepDone(RC.step)) rcGoto(n);
    });
  }
  rcSyncNav();
}

wireCloning();
wirePrimerDesign();
wireCloneCheck();
wireWorkspaceJump();
wireWorkspaceSave();

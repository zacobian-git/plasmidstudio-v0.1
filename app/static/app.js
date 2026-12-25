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
  record: null,
  enzymes: [],          // catalogue from /api/enzymes
  selected: new Set(),  // enzyme names currently ticked
  counts: {},           // enzyme name -> number of sites in this record
  view: 'circular',
  selectedFeature: null,
};

const $ = (id) => document.getElementById(id);

/* ── helpers ──────────────────────────────────────────────────── */

const bp = (n) => n.toLocaleString('en-US');

function toast(message) {
  const el = $('toast');
  el.textContent = message;
  el.hidden = false;
  clearTimeout(toast._timer);
  toast._timer = setTimeout(() => { el.hidden = true; }, 4200);
}

async function getJSON(url) {
  const response = await fetch(url);
  const data = await response.json().catch(() => ({ error: 'bad response' }));
  if (!response.ok) throw new Error(data.error || response.statusText);
  return data;
}

async function postJSON(url, payload) {
  const response = await fetch(url, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(payload),
  });
  const data = await response.json().catch(() => ({ error: 'bad response' }));
  if (!response.ok) throw new Error(data.error || response.statusText);
  return data;
}

function enzymeQuery() {
  return [...state.selected].map((n) => `enzymes=${encodeURIComponent(n)}`).join('&');
}

/* ── enzyme panel ─────────────────────────────────────────────── */

async function loadEnzymes() {
  const data = await getJSON('/api/enzymes');
  state.enzymes = data.enzymes;
  state.selected = new Set(data.default_selection);
  $('enzyme-count').textContent = `${data.total} in table`;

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
  } else {
    banner.className = 'banner ok';
    banner.innerHTML =
      `All ${data.total} cut positions checked against ` +
      `<strong>${data.validated_against}</strong>. ` +
      `Re-run <code>tools/validate_enzymes.py</code> against a newer release ` +
      `before work that matters.`;
  }
  banner.hidden = false;
  $('layout').classList.add('has-banner');

  renderEnzymes();
}

function renderEnzymes() {
  const filter = $('enzyme-filter').value.trim().toLowerCase();
  const list = $('enzyme-list');
  list.innerHTML = '';

  for (const enzyme of state.enzymes) {
    if (filter && !enzyme.name.toLowerCase().includes(filter)
        && !enzyme.site.toLowerCase().includes(filter)) continue;

    const count = state.counts[enzyme.name];
    const li = document.createElement('li');
    const label = document.createElement('label');
    label.className = 'enzyme-row';

    const box = document.createElement('input');
    box.type = 'checkbox';
    box.checked = state.selected.has(enzyme.name);
    box.addEventListener('change', () => {
      if (box.checked) state.selected.add(enzyme.name);
      else state.selected.delete(enzyme.name);
      refreshAnalysis();
    });

    const name = document.createElement('span');
    name.className = 'nm';
    name.textContent = enzyme.name;

    label.append(box, name);

    if (count !== undefined && count > 0) {
      const badge = document.createElement('span');
      badge.className = 'count';
      badge.textContent = count === 1 ? 'unique' : `${count}×`;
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

function applyPreset(preset) {
  if (preset === 'none') {
    state.selected.clear();
  } else if (preset === 'common') {
    getJSON('/api/enzymes').then((d) => {
      state.selected = new Set(d.default_selection);
      renderEnzymes();
      refreshAnalysis();
    });
    return;
  } else if (preset === 'unique') {
    // Keep only those cutting exactly once in this record.
    state.selected = new Set(
      Object.entries(state.counts).filter(([, c]) => c === 1).map(([n]) => n),
    );
  }
  renderEnzymes();
  refreshAnalysis();
}

/* ── record loading ───────────────────────────────────────────── */

function adoptRecord(record) {
  state.record = record;
  state.selectedFeature = null;
  $('record-title').textContent =
    `${record.name} · ${bp(record.length)} bp · ${record.circular ? 'circular' : 'linear'}`;
  for (const id of ['btn-export', 'btn-annotate', 'btn-traces', 'btn-design']) {
    $(id).disabled = false;
  }
  $('primer-end').value = Math.min(500, record.length);
  $('primer-start').max = record.length;
  $('primer-end').max = record.length;
  $('clone-results').innerHTML = '<p class="muted">No traces loaded.</p>';
  $('primer-results').innerHTML = '';
  renderSummary();
  renderFeatureList();
  refreshAnalysis();
}

async function openFile(file) {
  const text = await file.text();
  try {
    const record = await fetch('/api/open', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ text, name: file.name }),
    }).then(async (r) => {
      const d = await r.json();
      if (!r.ok) throw new Error(d.error || 'could not open');
      return d;
    });
    adoptRecord(record);
  } catch (err) {
    toast(err.message);
  }
}

/* ── analysis refresh ─────────────────────────────────────────── */

async function refreshAnalysis() {
  if (!state.record) return;
  try {
    const [sites, digest] = await Promise.all([
      getJSON(`/api/sites?${enzymeQuery()}`),
      getJSON(`/api/digest?${enzymeQuery()}`),
    ]);

    state.counts = {};
    for (const site of sites.sites) {
      state.counts[site.name] = (state.counts[site.name] || 0) + 1;
    }
    renderEnzymes();
    renderDigest(digest, sites);
    renderGel(digest);
    await renderView();
  } catch (err) {
    toast(err.message);
  }
}

/* ── views ────────────────────────────────────────────────────── */

async function renderView() {
  const mapHolder = $('map-holder');
  const seqHolder = $('sequence-holder');

  if (state.view === 'sequence') {
    mapHolder.hidden = true;
    seqHolder.hidden = false;
    await renderSequence();
    return;
  }

  seqHolder.hidden = true;
  mapHolder.hidden = false;
  const linear = state.view === 'linear' ? '1' : '0';
  const response = await fetch(`/api/map?linear=${linear}&${enzymeQuery()}`);
  mapHolder.innerHTML = await response.text();
  wireMapInteractions();
}

function wireMapInteractions() {
  // Both the drawn arrow and the name that labels it answer to the same
  // feature: aiming at a 20 bp sliver is hard, and its name is a much
  // bigger target.
  const parts = $('map-holder').querySelectorAll('.feature, .feature-label');
  for (const part of parts) {
    const index = Number(part.dataset.feature);
    if (!Number.isInteger(index) || index < 0) continue;
    part.addEventListener('click', () => selectFeature(index));
    part.addEventListener('dblclick', (event) => {
      event.preventDefault();
      openFeatureDialog(index);
    });
  }
  highlightSelection();
}

/* Numbered, grouped sequence lines -- one implementation, used by the
 * Sequence tab and by the feature dialog, so the two cannot drift. Residues
 * are grouped in tens and numbered per line, the convention every sequence
 * viewer uses, because a biologist counts bases by eye off those groups. */
function sequenceBlock(residues, { width = 60, group = 10, covered = null } = {}) {
  const frag = document.createDocumentFragment();
  for (let i = 0; i < residues.length; i += width) {
    const line = document.createElement('div');
    line.className = 'seq-line';

    const num = document.createElement('span');
    num.className = 'seq-num';
    num.textContent = String(i + 1);

    const body = document.createElement('span');
    body.className = 'seq-bases';
    const chunk = residues.slice(i, i + width);
    for (let j = 0; j < chunk.length; j += group) {
      const span = document.createElement('span');
      if (covered && covered.has(i + j)) span.className = 'hit';
      span.textContent = chunk.slice(j, j + group) + ' ';
      body.append(span);
    }

    line.append(num, body);
    frag.append(line);
  }
  return frag;
}

async function renderSequence() {
  const data = await getJSON('/api/sequence');
  const holder = $('sequence-holder');
  holder.innerHTML = '';

  // Mark bases covered by the selected feature, so clicking the map and
  // switching to this view shows the same span.
  const feature = state.selectedFeature !== null
    ? state.record.features[state.selectedFeature] : null;

  const covered = new Set();
  if (feature) {
    const n = state.record.length;
    if (feature.wraps_origin) {
      for (let i = feature.start; i < n; i++) covered.add(i);
      for (let i = 0; i < feature.end; i++) covered.add(i);
    } else {
      for (let i = feature.start; i < feature.end; i++) covered.add(i);
    }
  }

  holder.append(sequenceBlock(data.bases, { covered }));
}

/* ── right panel ──────────────────────────────────────────────── */

function renderSummary() {
  const r = state.record;
  $('summary').innerHTML = `
    <dl>
      <dt>Length</dt><dd>${bp(r.length)} bp</dd>
      <dt>Topology</dt><dd>${r.circular ? 'circular' : 'linear'}</dd>
      <dt>GC content</dt><dd>${(r.gc_fraction * 100).toFixed(1)}%</dd>
      <dt>Features</dt><dd>${r.features.length}</dd>
    </dl>`;
}

function renderDigest(digest, sites) {
  const holder = $('digest');
  if (!digest.enzymes.length) {
    holder.innerHTML = '<p class="muted">No enzymes selected.</p>';
    return;
  }
  if (digest.uncut) {
    holder.innerHTML = `<p class="muted">Uncut — none of the ${digest.enzymes.length}
      selected enzymes cuts this molecule.</p>`;
    return;
  }

  const rows = digest.fragments.map((f) => `
    <tr>
      <td class="num">${bp(f.length)}</td>
      <td>${f.left_enzyme || 'end'}</td>
      <td>${f.right_enzyme || 'end'}</td>
    </tr>`).join('');

  const uniqueNames = sites.unique.map((s) => s.name);
  holder.innerHTML = `
    <table class="data">
      <thead><tr><th class="num">bp</th><th>from</th><th>to</th></tr></thead>
      <tbody>${rows}</tbody>
    </table>
    <p class="muted" style="margin-top:8px">
      ${digest.fragments.length} fragment${digest.fragments.length === 1 ? '' : 's'}.
      ${uniqueNames.length ? `Unique cutters: ${uniqueNames.join(', ')}.` : ''}
    </p>`;
}

function renderGel(digest) {
  const holder = $('gel');
  const bands = digest.bands || [];
  if (!bands.length) {
    holder.innerHTML = '<p class="gel-empty">No bands — nothing to run.</p>';
    return;
  }

  // Migration is roughly linear in log(length), which is why a gel is read
  // on a log scale. Map the band range onto the lane the same way.
  const maxBand = Math.max(...bands, 1);
  const minBand = Math.min(...bands, maxBand);
  const hi = Math.log10(Math.max(maxBand, 2));
  const lo = Math.log10(Math.max(minBand * 0.6, 1));

  const lane = bands.map((length) => {
    const t = (hi - Math.log10(Math.max(length, 1))) / Math.max(hi - lo, 0.0001);
    const top = Math.min(Math.max(t, 0), 1) * 92 + 4;
    return `<div class="gel-band" style="top:${top.toFixed(1)}%">
              <span>${bp(length)}</span>
            </div>`;
  }).join('');

  holder.innerHTML = `<div class="gel-lane">${lane}</div>`;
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

    li.title = 'Double-click for this feature’s sequence';
    li.addEventListener('click', () => selectFeature(index));
    li.addEventListener('dblclick', () => openFeatureDialog(index));
    list.append(li);
  });
}

function featureColors() {
  const colors = {};
  for (const path of document.querySelectorAll('#map-holder .feature')) {
    colors[Number(path.dataset.feature)] = path.getAttribute('fill');
  }
  return colors;
}

/* ── selection ────────────────────────────────────────────────── */

function selectFeature(index) {
  state.selectedFeature = (index === state.selectedFeature) ? null : index;
  highlightSelection();
  for (const li of $('feature-list').children) {
    li.classList.toggle('selected', Number(li.dataset.index) === state.selectedFeature);
  }
  if (state.view === 'sequence') renderSequence();
}

function highlightSelection() {
  for (const path of $('map-holder').querySelectorAll('.feature')) {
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
    for (const key of ['gene', 'product', 'note']) {
      const values = f.qualifiers && f.qualifiers[key];
      if (values && values.length) rows.push([key, values.join('; ')]);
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
    seq.append(sequenceBlock(f.bases));

    const protein = f.translation || '';
    $('fd-protein-section').hidden = !protein;
    if (protein) {
      const holder = $('fd-protein');
      holder.innerHTML = '';
      holder.append(sequenceBlock(protein));
    }

    dialog.dataset.bases = f.bases;
    dialog.dataset.protein = protein;
    dialog.dataset.name = f.label;
    if (!dialog.open) dialog.showModal();
  } catch (err) {
    toast(err.message);
  }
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
      `/api/primers/design?start=${start}&end=${end}&limit=4`);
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
  holder.innerHTML = data.pairs.map((pair) => `
    <div class="primer-pair">
      ${primerRow(pair.forward, 'F')}
      ${primerRow(pair.reverse, 'R')}
      <div class="meta">product ${bp(pair.product_length)} bp ·
        ΔTm ${pair.tm_difference.toFixed(1)} C</div>
    </div>`).join('')
    + `<p class="muted">${data.conditions}</p>`;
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

async function checkClones(files) {
  const holder = $('clone-results');
  holder.innerHTML = `<p class="muted">Reading ${files.length} trace(s)…</p>`;
  try {
    const reads = [];
    for (const file of files) {
      reads.push({ name: file.name, data: await readAsBase64(file) });
    }
    renderClones(await postJSON('/api/validate', { reads }));
  } catch (err) {
    holder.innerHTML = '';
    toast(err.message);
  }
}

function renderClones(data) {
  const holder = $('clone-results');
  const blocks = [];

  for (const result of data.results) {
    if (!result.aligned) {
      blocks.push(`
        <div class="clone unknown">
          <div><span class="verdict">?</span> ${result.name}</div>
          <div class="meta muted">${result.note}</div>
        </div>`);
      continue;
    }
    const confident = result.differences.filter((d) => d.confident);
    const faint = result.differences.filter((d) => !d.confident);
    const strand = result.strand > 0 ? '+' : '−';
    blocks.push(`
      <div class="clone ${result.passed ? 'pass' : 'fail'}">
        <div><span class="verdict">${result.passed ? '✓' : '✗'}</span>
          ${result.name}</div>
        <div class="muted">${result.ref_start + 1}..${result.ref_end}${strand} ·
          ${(result.identity * 100).toFixed(1)}% ·
          ${result.trimmed_length} nt after trimming ·
          mean Q ${result.mean_quality.toFixed(0)}</div>
        ${confident.map((d) => `<div class="diff">${d.describe}</div>`).join('')}
        ${faint.length ? `<div class="diff faint">${faint.length} low-quality
          mismatch${faint.length === 1 ? '' : 'es'} ignored as sequencing
          error</div>` : ''}
      </div>`);
  }

  for (const bad of data.unreadable || []) {
    blocks.push(`
      <div class="clone fail">
        <div><span class="verdict">✗</span> ${bad.name}</div>
        <div class="muted">${bad.error}</div>
      </div>`);
  }

  // Coverage is part of the verdict: a clone is not verified where nobody
  // looked, so never let a row of ticks imply the whole construct is right.
  const percent = (data.coverage * 100).toFixed(1);
  blocks.push(data.coverage < 1
    ? `<div class="coverage-note">${percent}% of the construct was read.
        The rest was not checked.</div>`
    : `<p class="muted">Whole construct covered.</p>`);

  holder.innerHTML = blocks.join('');
}

/* ── wiring ───────────────────────────────────────────────────── */

function init() {
  $('btn-open').addEventListener('click', () => $('file-input').click());
  $('file-input').addEventListener('change', (e) => {
    if (e.target.files[0]) openFile(e.target.files[0]);
    e.target.value = '';
  });

  $('btn-demo').addEventListener('click', async () => {
    try { adoptRecord(await getJSON('/api/demo')); }
    catch (err) { toast(err.message); }
  });

  $('btn-export').addEventListener('click', () => {
    // Downloading from the local server keeps the file on this machine.
    const a = document.createElement('a');
    a.href = '/api/export/genbank';
    a.download = `${state.record.name}.gb`;
    a.click();
  });

  $('btn-annotate').addEventListener('click', autoAnnotate);
  $('btn-design').addEventListener('click', designPrimers);

  $('btn-traces').addEventListener('click', () => $('trace-input').click());
  $('trace-input').addEventListener('change', (e) => {
    if (e.target.files.length) checkClones([...e.target.files]);
    e.target.value = '';
  });

  const dialog = $('feature-dialog');
  $('fd-close').addEventListener('click', () => dialog.close());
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

  for (const tab of document.querySelectorAll('.tab')) {
    tab.addEventListener('click', () => {
      for (const other of document.querySelectorAll('.tab')) {
        other.classList.toggle('active', other === tab);
      }
      state.view = tab.dataset.view;
      renderView();
    });
  }

  loadEnzymes().catch((err) => toast(err.message));
}

document.addEventListener('DOMContentLoaded', init);

/* Defense demo site — gene and summary data in data/*.json. */
let GENES = [];
let SUMMARY = null;
let sortKey = 'symbol';
let sortDir = 1;

const $ = (id) => document.getElementById(id);

/* ---------- formatting ---------- */
function fmtFC(v) {
  if (v === null || v === undefined) return '—';
  return (v > 0 ? '+' : '') + v.toFixed(3);
}
function fmtSci(p) {
  // thesis-style scientific notation: 1 decimal mantissa, signed 2-digit exponent
  const e = p.toExponential(1); // e.g. "2.5e-5" or "2.7e-13"
  const m = e.match(/^([\d.]+)e([+-]?\d+)$/);
  if (!m) return e;
  const exp = parseInt(m[2], 10);
  return m[1] + 'e' + (exp < 0 ? '-' : '+') + String(Math.abs(exp)).padStart(2, '0');
}
function fmtPadj(p) {
  if (p === null || p === undefined) return '—';
  if (p < 0.001) return fmtSci(p);
  if (p > 0.999) return '≈ 1.000';
  return p.toFixed(3);
}
function fmtAUC(v) {
  if (v === null || v === undefined) return '—';
  return v.toFixed(3);
}
function fcClass(v) {
  if (v === null || v === undefined) return '';
  return v > 0 ? 'pos' : 'neg';
}
function dirWord(d) { return d === 'up' ? 'up' : 'down'; }

/* ---------- plain-language reading for one gene ---------- */
function plainReading(g) {
  const parts = [];
  const sameAll = g.d2m_direction === g.d1_direction && g.d2f_direction === g.d1_direction;
  if (sameAll) {
    parts.push('Same direction everywhere: ' + dirWord(g.d1_direction) +
      ' in D1, D2 male and D2 female.');
  } else {
    parts.push(dirWord(g.d1_direction) + ' in D1, ' + dirWord(g.d2m_direction) +
      ' in D2 male, ' + dirWord(g.d2f_direction) + ' in D2 female.');
  }
  if (g.d3_padj !== null && g.d3_padj !== undefined && g.d3_padj < 0.05) {
    parts.push('Also significant in D3 (PCOS granulosa), so it may be relevant to fertility.');
  }
  if (g.symbol === 'FASN') {
    parts.push('Male-specific: strong in males (AUC 0.933) but fails in females (AUC 0.467).');
  } else if (g.d2f_auc_dir !== null && g.d2f_auc_dir < 0.5) {
    parts.push('Weak in females (AUC ' + fmtAUC(g.d2f_auc_dir) + ').');
  } else if (g.d2f_auc_dir !== null && g.d2f_auc_dir >= 0.8) {
    parts.push('Strong in females (AUC ' + fmtAUC(g.d2f_auc_dir) + ').');
  }
  if (g.origin === 'female') parts.push('Female-origin gene — it came from the D2 female overlap.');
  if (g.origin === 'both') parts.push('It was found in both the male and female overlaps.');
  return parts.join(' ');
}

/* ---------- pipeline section ---------- */
function renderPipeline(s) {
  const cards = $('dataset-cards');
  cards.innerHTML = s.datasets.map((d) => {
    const n = d.n_ethanol > 0
      ? 'n = ' + d.n_control + ' control + ' + d.n_ethanol + ' ethanol'
      : 'n = ' + d.n_control + ' normal + ' + d.n_pcos + ' PCOS';
    return '<div class="card"><h3>' + d.accession + ' — ' + d.role + '</h3>' +
      '<p class="acc">' + d.species + ' · ' + d.tissue + '</p>' +
      '<p>' + d.design + '</p><p>' + n + '</p>' +
      '<p><code>' + d.file + '</code></p></div>';
  }).join('');

  $('flow-numbers').innerHTML =
    stat(s.d1_degs.total, 'DEGs in D1') +
    stat(s.d2_degs['male_p_lt_0.05'].toLocaleString(), 'D2 male genes (p < 0.05)') +
    stat(s.overlap.common, 'genes in overlap') +
    stat(s.overlap.same_direction, 'same direction') +
    stat(s.consensus.n, 'consensus signature') +
    stat(s.classifier.l1_logistic.all.auc.toFixed(3), 'L1 AUC (D2 all)') +
    stat(s.classifier.random_forest.all.auc.toFixed(3), 'RF AUC (D2 all)');

  $('d1-num').textContent = s.d1_degs.total + ' DEGs — ' + s.d1_degs.up + ' up, ' + s.d1_degs.down + ' down';
  $('d2-num').textContent = 'Male: ' + s.d2_degs['male_p_lt_0.05'].toLocaleString() + ' genes at p < 0.05 (' +
    s.d2_degs.male_padj + ' at padj < 0.05) · Female: ' + s.d2_degs['female_p_lt_0.05'] +
    ' at p < 0.05 (' + s.d2_degs.female_padj + ' at padj) · Pooled: ' + s.d2_degs.pooled_padj + ' padj DEGs';
  $('ov-num').textContent = s.overlap.common + ' common · ' + s.overlap.same_direction + ' same direction · ' +
    s.overlap.opposite + ' opposite · p = ' + s.overlap.hypergeometric_p + ' (not significant)';
  $('cons-num').textContent = s.consensus.n + ' genes — ' + s.consensus.male_origin + ' male-origin + ' +
    s.consensus.female_origin + ' female-origin − 1 shared (CHD7)';
  $('clf-num').textContent = 'L1 AUC ' + s.classifier.l1_logistic.all.auc.toFixed(3) +
    ' (D2 all) · RF AUC ' + s.classifier.random_forest.all.auc.toFixed(3) + ' · FASN-only male AUC ' +
    s.classifier.fasn_only.male.auc.toFixed(3);
  $('d3-num').textContent = s.d3_check.total_degs + ' DEGs in D3 · only ' +
    s.d3_check.hits_in_consensus.join(' and ') + ' of the 36 are significant';
}
function stat(big, label) {
  return '<div class="stat"><b>' + big + '</b><span>' + label + '</span></div>';
}

/* ---------- gene table ---------- */
function filteredGenes() {
  const q = $('gene-search').value.trim().toUpperCase();
  const org = $('origin-filter').value;
  const dir = $('direction-filter').value;
  let list = GENES.filter((g) => {
    if (q && g.symbol.indexOf(q) === -1) return false;
    if (org !== 'all' && g.origin !== org) return false;
    if (dir !== 'all' && g.d1_direction !== dir) return false;
    return true;
  });
  list = list.slice().sort((a, b) => {
    const av = a[sortKey], bv = b[sortKey];
    if (av === null || av === undefined) return 1;
    if (bv === null || bv === undefined) return -1;
    if (typeof av === 'string') return av.localeCompare(bv) * sortDir;
    return (av - bv) * sortDir;
  });
  return list;
}

function renderTable() {
  const list = filteredGenes();
  $('table-count').textContent = list.length + ' of ' + GENES.length + ' consensus genes shown';
  $('gene-tbody').innerHTML = list.map((g) => {
    const d3hit = SUMMARY && SUMMARY.d3_check.hits_in_consensus.indexOf(g.symbol) !== -1;
    const note = d3hit ? '<span class="badge">D3 fertility hit</span>' :
      (g.symbol === 'FASN' ? '<span class="badge">male-specific</span>' : '');
    return '<tr data-symbol="' + g.symbol + '">' +
      '<td class="gene">' + g.symbol + '</td>' +
      '<td class="origin-' + g.origin + '">' + g.origin + '</td>' +
      '<td class="' + fcClass(g.d1_log2fc) + '">' + fmtFC(g.d1_log2fc) + '</td>' +
      '<td class="' + fcClass(g.d2m_log2fc) + '">' + fmtFC(g.d2m_log2fc) + '</td>' +
      '<td class="' + fcClass(g.d2f_log2fc) + '">' + fmtFC(g.d2f_log2fc) + '</td>' +
      '<td class="' + fcClass(g.d3_log2fc) + '">' + fmtFC(g.d3_log2fc) + '</td>' +
      '<td>' + note + '</td></tr>';
  }).join('');
  document.querySelectorAll('#gene-tbody tr').forEach((tr) => {
    tr.addEventListener('click', () => showGene(tr.dataset.symbol));
  });
}

function sigBadge(p) {
  if (p === null || p === undefined) return '<span class="nonsig">not detected</span>';
  return p < 0.05
    ? '<span class="sig">significant (padj &lt; 0.05)</span>'
    : '<span class="nonsig">not significant</span>';
}
function cell(label, value, sub) {
  return '<div class="cell"><b>' + label + '</b><span class="v">' + value + '</span>' +
    (sub ? '<br>' + sub : '') + '</div>';
}

function showGene(symbol) {
  const g = GENES.find((x) => x.symbol === symbol.toUpperCase());
  if (!g) return;
  document.querySelectorAll('#gene-tbody tr').forEach((tr) =>
    tr.classList.toggle('selected', tr.dataset.symbol === g.symbol));
  const d3hit = SUMMARY && SUMMARY.d3_check.hits_in_consensus.indexOf(g.symbol) !== -1;
  const d3val = (g.d3_log2fc === null || g.d3_log2fc === undefined)
    ? 'not detected in D3 annotation' : fmtFC(g.d3_log2fc);
  const d3sub = (g.d3_padj === null || g.d3_padj === undefined)
    ? 'not detected in D3 annotation' : 'padj ' + fmtPadj(g.d3_padj) + ' · ' + sigBadge(g.d3_padj);
  $('gene-detail').classList.remove('hidden');
  $('gene-detail').innerHTML =
    '<h3>' + g.symbol + (d3hit ? ' <span class="badge">D3 fertility hit</span>' : '') +
    (g.symbol === 'FASN' ? ' <span class="badge">male-specific</span>' : '') + '</h3>' +
    '<p>Origin: <strong>' + g.origin + '</strong> · D1 direction: <strong>' + dirWord(g.d1_direction) + '</strong></p>' +
    '<p class="reading">' + plainReading(g) + '</p>' +
    '<div class="detail-grid">' +
    cell('D1 — human trophoblast', fmtFC(g.d1_log2fc), 'padj ' + fmtPadj(g.d1_padj) + ' · ' + sigBadge(g.d1_padj)) +
    cell('D2 male — mouse placenta', fmtFC(g.d2m_log2fc), 'padj ' + fmtPadj(g.d2m_padj) + ' · ' + sigBadge(g.d2m_padj)) +
    cell('D2 female — mouse placenta', fmtFC(g.d2f_log2fc), 'padj ' + fmtPadj(g.d2f_padj) + ' · ' + sigBadge(g.d2f_padj)) +
    cell('D3 — PCOS granulosa', d3val, d3sub) +
    cell('Single-gene AUC — D2 male', fmtAUC(g.d2m_auc_dir), 'direction-corrected') +
    cell('Single-gene AUC — D2 female', fmtAUC(g.d2f_auc_dir), 'direction-corrected') +
    '</div>';
  $('gene-detail').scrollIntoView({ behavior: 'smooth', block: 'nearest' });
}

/* ---------- classifier table ---------- */
function clfRow(model, test, r) {
  const dash = '—';
  return '<tr><td>' + model + '</td><td>' + test + '</td>' +
    '<td class="auc">' + (r.auc !== undefined ? r.auc.toFixed(3) : dash) + '</td>' +
    '<td>' + (r.acc !== undefined ? r.acc.toFixed(3) : dash) + '</td>' +
    '<td>' + (r.tn !== undefined ? r.tn : dash) + '</td>' +
    '<td>' + (r.fp !== undefined ? r.fp : dash) + '</td>' +
    '<td>' + (r.fn !== undefined ? r.fn : dash) + '</td>' +
    '<td>' + (r.tp !== undefined ? r.tp : dash) + '</td></tr>';
}
function renderClassifier(s) {
  const c = s.classifier;
  let html = '';
  html += clfRow('L1 Logistic Regression', 'D2 male (n=8)', c.l1_logistic.male);
  html += clfRow('L1 Logistic Regression', 'D2 all (n=16)', c.l1_logistic.all);
  html += clfRow('L1 Logistic Regression', 'D2 female (n=8)', c.l1_logistic.female);
  html += clfRow('L1 Logistic Regression', 'LOOCV on D1', { auc: c.l1_logistic.loocv_auc, acc: c.l1_logistic.loocv_acc });
  html += clfRow('Random Forest', 'D2 male (n=8)', c.random_forest.male);
  html += clfRow('Random Forest', 'D2 all (n=16)', c.random_forest.all);
  html += clfRow('Random Forest', 'D2 female (n=8)', c.random_forest.female);
  html += clfRow('Random Forest', 'LOOCV on D1', { auc: c.random_forest.loocv_auc, acc: c.random_forest.loocv_acc });
  html += clfRow('FASN only', 'D2 male (n=8)', c.fasn_only.male);
  html += clfRow('FASN only', 'D2 all (n=16)', c.fasn_only.all);
  html += clfRow('FASN only', 'D2 female (n=8)', c.fasn_only.female);
  $('clf-tbody').innerHTML = html;

  const e = s.enrichment_gprofiler;
  $('enrichment-stats').innerHTML =
    '<div class="stat"><b>' + e.d1_terms + '</b> significant GO/KEGG terms in D1 (g:Profiler)</div>' +
    '<div class="stat"><b>' + e.d2_male_terms + '</b> significant terms in D2 male</div>' +
    '<div class="stat"><b>' + e.d3_terms + '</b> significant terms in D3</div>' +
    '<div class="stat"><b>' + e.shared_kegg.join(' + ') + '</b> shared KEGG pathways (D1 ∩ D2)</div>' +
    '<div class="stat"><b>' + s.string.edges + ' edges / ' + s.string.nodes + ' nodes</b> STRING network of the 36 genes</div>';

  const extra = [
    'Overlap hypergeometric p = ' + s.overlap.hypergeometric_p + ' is not significant — single-gene replication is weak; the classifier pattern is the strong evidence.',
    'FASN is male-specific (female AUC 0.467); the full 36-gene signature still separates females (AUC 1.000).',
    'D1 gives 521 DEGs in Colab vs 523 locally (two genes sit within ~0.001 of padj = 0.05); the headline stays 523, footnoted in the thesis.',
    'D2 sex was inferred from Xist / Ddx3y (Ddx3y < 1 CPM = female); GEO has no sex metadata.',
    'D3 is a fertility-relevance hint only — D3 has no alcohol, so it cannot prove alcohol causes infertility.',
    'Small sample sizes: D1 n = 3+3, D2 n = 6+10, D3 n = 3+3. No qPCR validation has been done yet.'
  ];
  $('limits-list').innerHTML = extra.map((t) => '<li>' + t + '</li>').join('');
}

/* ---------- events ---------- */
function bindEvents() {
  $('gene-search').addEventListener('input', () => {
    renderTable();
    const q = $('gene-search').value.trim().toUpperCase();
    const exact = GENES.find((g) => g.symbol === q);
    if (exact) showGene(exact.symbol);
  });
  $('gene-search').addEventListener('keydown', (ev) => {
    if (ev.key === 'Enter') {
      const q = $('gene-search').value.trim().toUpperCase();
      const hit = GENES.find((g) => g.symbol === q) ||
        GENES.find((g) => g.symbol.indexOf(q) === 0);
      if (hit) showGene(hit.symbol);
    }
  });
  $('origin-filter').addEventListener('change', renderTable);
  $('direction-filter').addEventListener('change', renderTable);
  document.querySelectorAll('#gene-table th[data-sort]').forEach((th) => {
    th.addEventListener('click', () => {
      const key = th.dataset.sort;
      if (sortKey === key) { sortDir = -sortDir; } else { sortKey = key; sortDir = 1; }
      renderTable();
    });
  });
  document.querySelectorAll('.chip').forEach((chip) => {
    chip.addEventListener('click', () => {
      $('gene-search').value = chip.dataset.gene;
      renderTable();
      showGene(chip.dataset.gene);
    });
  });
}

/* ---------- boot ---------- */
Promise.all([
  fetch('data/gene_data.json').then((r) => { if (!r.ok) throw new Error('gene_data.json failed'); return r.json(); }),
  fetch('data/summary.json').then((r) => { if (!r.ok) throw new Error('summary.json failed'); return r.json(); })
]).then(([genes, summary]) => {
  GENES = genes;
  SUMMARY = summary;
  renderPipeline(summary);
  renderClassifier(summary);
  bindEvents();
  renderTable();
}).catch((err) => {
  document.querySelector('main').insertAdjacentHTML('afterbegin',
    '<p style="color:#b3261e;font-weight:bold">Could not load data files (' + err.message +
    '). Please serve this folder with a static server (e.g. python3 -m http.server) or deploy it — opening index.html directly from disk blocks fetch().</p>');
});

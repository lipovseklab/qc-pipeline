// The QC report. All numbers come from the JSON in #report-data (bin/qc_report.py, reports/qc_page.py).
// Words for the data come from D.labels: the batch column's name, the doublet unit and the QC map.
// Shared helpers: Report.ui (base.js).
(async () => {
  await Report.library('plotly-gz');
  const D = JSON.parse(await Report.unpack('report-data'));
  const {$, css, esc, bullets, n0, axis, draw, blank, map, catColour, catText, DIV: DIVS, divAt, median, buttons, subtabs} = Report.ui;
  const pct = (a, b) => b ? `${(100 * a / b).toFixed(1)}%` : '';
  const L = D.labels, BATCH = L.batch, ALL = 'all';

  // text with sources as '(Author year, doi:<doi>)': the source becomes a link to the paper (species file reasons)
  const DOI = /\(([^()]*?),\s*doi:(10\.[^\s()]+)\)/g;
  const doiHtml = s => esc(s).replace(DOI, (_, who, doi) => `(<a href="https://doi.org/${encodeURI(doi)}" target="_blank" rel="noopener">${who}</a>)`);

  // a plain table with the shared tool row (downloads); rows already in their default order. links: cells of these
  // columns show their DOIs as links (the downloads keep the text)
  function table(id, head, rows, order, full, links = []) {
    const host = $(id), t = document.createElement('table');
    const tr = cells => { const r = document.createElement('tr');
      cells.forEach((c, j) => { const td = document.createElement(cells === head ? 'th' : 'td');
        if (cells !== head && links.includes(j)) td.innerHTML = doiHtml(c); else td.textContent = c;
        if (typeof rows[0]?.[j] === 'number') td.className = 'num'; r.append(td); }); return r; };
    const th = document.createElement('thead'); th.append(tr(head));
    const tb = document.createElement('tbody'); rows.forEach(r => tb.append(tr(r.map(v => typeof v !== 'number' ? v
      : Number.isInteger(v) || Math.abs(v) >= 100 ? n0(v) : v.toLocaleString('en-GB', {maximumFractionDigits: 2})))));
    t.append(th, tb); host.replaceChildren(t);
    Report.tableTools(host, {name: host.dataset.name, order, data: full || (() => [head, rows])});
  }

  // continuous colour: the UCL diverging scale, white at the median of the values (heritage blue below, purple above)
  const cscale = (vals, lo, hi) => ({colorscale: divAt((median(vals) - lo) / Math.max(hi - lo, 1e-9)), lo, hi});
  const plateColour = (plates) => Object.fromEntries(plates.map((p, i) => [p, ['#4b2e83', '#0097a9', '#ea7600', '#8f993e', '#d50032', '#6c1f80'][i % 6]]));


  // --- Steps -------------------------------------------------------------------------------------------------------
  let stepsBy = 'n';
  Report.segmented($('steps-by'), v => { stepsBy = v; Report.redraw(); });
  const ST = D.step_table;                    // all nuclei, and each batch apart (a batch may be named 'all')
  const curBatch = buttons('steps-batch', [['', 'all batches'], ...Object.keys(ST.batches).map(b => [b, b])], () => Report.redraw());
  const STEP_HEAD = ['step', 'what it does', 'settings', 'nuclei in', 'nuclei out', 'removed', 'reads kept', 'median genes', 'median transcripts'];
  Report.onShow('steps', () => {
    const pick = curBatch(), scope = pick ? `${BATCH} ${pick}` : 'all batches';
    const rows = pick ? ST.batches[pick] : ST.all;
    const fr = rows.filter(r => !String(r[0]).endsWith('(flag only)'));    // flag rows remove nothing: table only
    draw('steps-funnel', [{type: 'funnel', y: fr.map(r => r[0]), x: fr.map(r => stepsBy === 'n' ? r[4] : r[6]),
      texttemplate: '%{x:,} (%{percentInitial:.0%})', marker: {color: css('--accent')}, connector: {line: {color: css('--line')}},
      hovertemplate: `%{y}<br>%{x:,} ${stepsBy === 'n' ? 'nuclei' : 'reads'}<extra></extra>`}],
      {margin: {l: 130, r: 10, t: 30, b: 10}, yaxis: axis({}),
       title: {text: `${stepsBy === 'n' ? 'Nuclei' : 'Reads'} left after each step: ${scope}`, font: {size: 13}, x: 0.01}});
    bullets('steps-note', ['One row per step, in pipeline order. The outlier step has one row per rule, in rule order.',
      'Outlier rows: a nucleus counts under the first rule it fails, so each row starts from the nuclei left by the row above.',
      'Rows marked "(flag only)" add a flag and remove no nucleus. They are in the table, not the plot.',
      `Use the buttons to count nuclei or reads, and to choose one ${BATCH} or all. The choice changes the plot and the table.`,
      `Downloads hold every scope (all batches, and each ${BATCH}), with a scope column.`]);
    table('steps-table', STEP_HEAD, rows.map(r => r.map(v => v ?? '')), 'pipeline order',
      () => [['scope', ...STEP_HEAD], [['all batches', ST.all], ...Object.entries(ST.batches)]
        .flatMap(([k, rs]) => rs.map(r => [k, ...r.map(v => v ?? '')]))]);
  });

  // --- CellBender ---------------------------------------------------------------------------------------------------
  const B = D.cellbender;           // null when the cellbender stage did not run: no tab
  if (B) { const PC = plateColour(B.plates);
  const knees = $('cb-knees');
  B.plates.forEach(() => { const d = document.createElement('div'); d.style.height = '280px'; knees.append(d); });
  Report.onShow('cellbender', () => {
    bullets('cellbender-note', [`CellBender runs once per ${BATCH}. It gives each barcode a cell probability and estimates the share of ambient RNA in each nucleus.`,
      'The counts stay raw. The report uses the ambient estimate only (ambient RNA flag, Outliers tab).',
      `A barcode with probability above ${B.min_probability} is kept as a nucleus.`]);
    B.plates.forEach((p, i) => {
      const K = B.knee[p], an = K.p.map((v, j) => v === null ? null : j).filter(j => j !== null);
      draw(knees.children[i], [
        {type: 'scattergl', mode: 'lines', x: K.rank, y: K.umis, line: {color: css('--text'), width: 1.5}, name: 'transcripts',
         hovertemplate: 'rank %{x:,}<br>%{y:,} transcripts<extra></extra>'},
        {type: 'scattergl', mode: 'markers', x: an.map(j => K.rank[j]), y: an.map(j => K.p[j]), yaxis: 'y2', name: 'cell probability',
         marker: {size: 3, color: '#e2001a', opacity: 0.35}, hovertemplate: 'rank %{x:,}<br>cell probability %{y:.2f}<extra></extra>'}],
        {title: {text: `${p}: ${n0(B.called.called[B.called.plate.indexOf(p)])} nuclei called`, font: {size: 13}, x: 0.01},
         xaxis: axis({title: 'barcode rank', type: 'log'}), yaxis: axis({title: 'raw transcripts', type: 'log'}),
         yaxis2: axis({title: 'cell probability', overlaying: 'y', side: 'right', range: [-0.02, 1.02], showline: false}),
         margin: {l: 52, r: 40, t: 30, b: 44}});
    });
    bullets('cb-knee-note', [`One plot per ${BATCH}. Line: raw transcripts of every barcode, largest first (log scales).`,
      `Red dots: CellBender's cell probability (right axis) for the barcodes it analysed. A sample of up to 6,000 per ${BATCH}.`,
      'Expected shape: probability near 1 on the plateau, then a sharp drop near the knee of the line.']);
    const F = B.called, parts = [['kept', css('--accent')], ['outliers', '#9a94a3'], ['doublets', '#c9c4cf'], ['minimal filter', css('--line')]];
    draw('cb-fate', parts.map(([k, colour]) => ({type: 'bar', orientation: 'h', name: k, y: F.plate, x: F[k],
      marker: {color: colour}, hovertemplate: `%{y}<br>${k}: %{x:,}<extra></extra>`})),
      {barmode: 'stack', annotations: F.plate.map((p, i) => ({x: F.called[i], y: p, xanchor: 'left', showarrow: false,
         text: ` ${pct(F.kept[i], F.called[i])} kept`, font: {size: 12, color: css('--text')}})), showlegend: true, legend: {orientation: 'h', y: 1.15}, xaxis: axis({title: 'nuclei called by CellBender'}),
       yaxis: axis({autorange: 'reversed'}), margin: {l: 40, r: 10, t: 40, b: 44}});
    bullets('cb-fate-note', [`One bar = the nuclei CellBender called in one ${BATCH}.`,
      'Purple: kept after all QC; the percentage kept is written after the bar. Greys: removed later, by the minimal filter, as doublets, or as outliers.']);
    draw('cb-curves', B.plates.flatMap(p => { const C = B.curves[p]; return C ? [
      {type: 'scatter', mode: 'lines', x: C.train_epoch, y: C.train_elbo, name: `${p} train`, line: {color: PC[p], width: 1.5}},
      {type: 'scatter', mode: 'markers', x: C.test_epoch, y: C.test_elbo, name: `${p} test`, marker: {color: PC[p], size: 5}}] : []; }),
      {showlegend: true, legend: {orientation: 'h', y: 1.18}, xaxis: axis({title: 'epoch'}), yaxis: axis({title: 'ELBO (higher = better fit)'}),
       margin: {l: 64, r: 10, t: 40, b: 44}});
    bullets('cb-curves-note', ['Training curves: line = training ELBO per epoch, dots = test ELBO.',
      'A curve that is flat at the end has converged. A test curve that falls while training rises means over-fitting.']);
    table('cb-metrics', B.metrics.header.map(h => h.replace(/_/g, ' ')), B.metrics.rows, BATCH);
    bullets('cb-metrics-note', [`CellBender's own summary, one row per ${BATCH}. Found cells: barcodes above probability ${B.min_probability}.`,
      'Convergence indicator: CellBender\'s check of the last epochs. Lower is better; above about 1 can mean a run should be longer.',
      ...(B.metrics.header.some(h => h.startsWith('median ambient')) ? ['Median ambient share: the median share of a nucleus\'s raw transcripts that CellBender estimates to be ambient RNA. "Nuclei": after the minimal filter. "Kept": after all QC.'] : [])]);
  });
  }

  // --- Doublets -----------------------------------------------------------------------------------------------------
  const DB = D.doublets, short = c => c ? c.replace(/^doublet_/, '').replace(/_calls$/, '') : '';
  const WELLS = Object.keys(DB.by_well).length > 0;     // doublet rates per unit: only when a unit was set
  const plateCur = WELLS ? buttons('db-plate', Object.keys(DB.by_well).map(p => [p, p]), () => Report.redraw()) : () => null;
  const vennCur = buttons('db-venn-plate', [['', ALL], ...Object.keys(DB.agree_plate || {}).map(p => [p, p])], () => Report.redraw());
  const dbMaps = $('db-maps');
  const FEAT = [['call', `Doublet calls: ${short(DB.well_caller)}`], ...DB.map_metrics.map(([col, label]) => [col, `${label} (log10)`])];
  FEAT.forEach(() => dbMaps.append(document.createElement('div')));
  const q99 = v => { const s2 = [...v].sort((x, y) => x - y); return s2[Math.floor(0.99 * (s2.length - 1))]; };
  Report.onShow('doublets', () => {
    const M = DB.map;
    FEAT.forEach(([k, title], i) => {
      const V = k === 'call' ? M?.call : M?.values[k];
      if (!V) return;
      // doublet calls on the two sides of the diverging palette: singlets light heritage blue, doublets purple
      const colour = k === 'call' ? {color: M.call.map(c => c ? DIVS[5] : DIVS[2])}
        : (s => ({color: V, colorscale: s.colorscale, cmin: s.lo, cmax: s.hi, colorbar: {thickness: 8, len: 0.7}}))(cscale(V, Math.min(...V), q99(V)));
      map(dbMaps.children[i], M, colour, k === 'call' ? M.call.map(c => c ? 'doublet' : 'singlet') : V.map(v => `${title} ${v}`),
        {title: {text: title, font: {size: 12}, x: 0.02}});
    });
    bullets('db-map-note', [`One dot = one nucleus (a sample). First map: purple = called a doublet, light blue = singlet. Other maps: ${DB.map_metrics.map(m => m[1]).join(', ')} per nucleus (log10).`,
      'Colour limit: the 99th percentile of each value. Nuclei above it get the top colour.',
      'Colour: centred on the median (white). Blue = below the median, purple = above.',
      'Doublets often have more genes, transcripts and reads than their neighbours. A purple patch with high counts is a doublet cluster, not a cell type.']);
    // Venn of the two callers
    const A = vennCur() ? DB.agree_plate[vennCur()] : DB.agree;
    if (A) {
      const [a, b] = DB.callers.map(short);
      draw('db-venn', [{type: 'scatter', mode: 'markers', x: [0, 10], y: [0, 6.2], marker: {opacity: 0}, hoverinfo: 'skip'}],
        {xaxis: {visible: false, range: [0, 10], fixedrange: true}, yaxis: {visible: false, range: [0, 6.2], fixedrange: true, scaleanchor: 'x', constrain: 'domain'},
        shapes: [{type: 'circle', x0: 1.2, x1: 5.8, y0: 0.7, y1: 5.3, line: {color: DIVS[5], width: 2}, fillcolor: DIVS[5], opacity: 0.15},
                 {type: 'circle', x0: 4.2, x1: 8.8, y0: 0.7, y1: 5.3, line: {color: '#24a0bf', width: 2}, fillcolor: '#24a0bf', opacity: 0.15}],
        annotations: [[2.6, 3, n0(A.only_a)], [5, 3, n0(A.both)], [7.4, 3, n0(A.only_b)], [3.5, 5.7, a], [6.5, 5.7, b]]
          .map(([x, y, t]) => ({x, y, text: t, showarrow: false, font: {size: 14, color: css('--text')}})),
        margin: {l: 4, r: 4, t: 10, b: 4}});
      bullets('db-agree', [`Nuclei called doublets by ${a} only, by both, and by ${b} only (${vennCur() || ALL}). Neither: ${n0(A.neither)}.`,
        `Jaccard index of the two doublet sets: ${(A.both / (A.both + A.only_a + A.only_b)).toFixed(2)}.`,
        'A nucleus is a doublet if either method calls it.']);
    }
    // units (e.g. wells) as a plate grid, when they have well-like names (letter row, number column)
    if (WELLS) {
    const W = (DB.by_well[plateCur()] || []).filter(w => /^[A-Z]+\d+$/.test(w[0]));   // skip missing or odd labels
    const rows = [...new Set(W.map(w => w[0].match(/^[A-Z]+/)[0]))].sort();
    const cols = [...new Set(W.map(w => +w[0].match(/\d+$/)[0]))].sort((x, y) => x - y);
    const at = Object.fromEntries(W.map(w => [w[0], w]));
    const z = rows.map(r => cols.map(c => at[`${r}${c}`] ? at[`${r}${c}`][2] : null));
    const zf = z.flat().filter(v => v !== null), ws = cscale(zf, Math.min(...zf), Math.max(...zf));
    draw('db-wells', [{type: 'heatmap', x: cols.map(String), y: rows, z, colorscale: ws.colorscale, zmin: ws.lo, zmax: ws.hi, xgap: 2, ygap: 2,
      text: rows.map(r => cols.map(c => at[`${r}${c}`] ? `${at[`${r}${c}`][2].toFixed(0)}` : '')), texttemplate: '%{text}',
      customdata: rows.map(r => cols.map(c => at[`${r}${c}`] ? at[`${r}${c}`][1] : 0)),
      hovertemplate: `${esc(L.unit)} %{y}%{x}<br>%{z:.1f}% doublets of %{customdata:,} nuclei<extra></extra>`, colorbar: {title: '%', thickness: 8}}],
      {xaxis: axis({side: 'top', type: 'category'}), yaxis: axis({autorange: 'reversed', type: 'category'}), margin: {l: 30, r: 10, t: 30, b: 10}});
    bullets('db-wells-note', [`The ${L.unit} grid of one ${BATCH}: letters = rows, numbers = columns. Each box: % of its nuclei called doublets.`,
      L.called_in === L.unit ? `Doublets were called within each ${L.unit}. Hover for the number of nuclei.`
        : `Doublets were called within each ${L.called_in || BATCH}, not each ${L.unit}: the grid only shows where they are. Hover for the number of nuclei.`]);
    }
    table('db-table', [BATCH, 'nuclei', ...DB.callers.map(c => `% doublets: ${short(c)}`)],
      DB.by_plate.map(p => [p.plate, p.n, ...DB.callers.map(c => p[c])]), BATCH);
  });

  // --- Outliers ------------------------------------------------------------------------------------------------------
  // Dots coloured by the first rule that removes the nucleus. Sub-tabs: limits per cluster, scatter, map, table.
  // O.rules: [{key, label, colour}] in rule order; O.metrics: [{column, label, log}]; both from reports/qc_page.py
  const O = D.outliers, P = O.points, T0 = O.totals, MED = O.medians;
  const LOW = '#1f6fd1';
  const SYM = ['circle-open', 'square-open', 'diamond-open', 'triangle-up-open', 'x-thin-open', 'star-open'];
  const SYM_TEXT = ['○', '□', '◇', '△', '×', '☆'];
  const jitter = i => (((i * 2654435761) >>> 0) % 1000 / 1000 - 0.5) * 0.7;
  const ORDER = [0, ...O.rules.map((_, k) => O.rules.length - k)];         // kept at the bottom, first rule on top
  const byReason = k => P.reason.flatMap((r, i) => r === k ? [i] : []);
  const IDX = Object.fromEntries(ORDER.map(k => [k, byReason(k)]));
  const reasonLabel = k => k ? 'removed: ' + O.rules[k - 1].label : 'kept';
  const dotStyle = k => ({size: k ? 3.5 : 2.5, color: k ? O.rules[k - 1].colour : css('--rule'), opacity: k ? 0.9 : 0.6});
  const metric = col => O.metrics.find(m => m.column === col);
  const curMetric = buttons('ol-metric', O.metrics.map(m => [m.column, m.label]), () => Report.redraw());
  const curShow = buttons('ol-show', [['all', 'all nuclei'], ['kept', 'kept nuclei only']], () => Report.redraw());
  const A = O.ambient, AMB = A ? A.column : null, FLAG = A ? new Set(A.flagged) : new Set();
  const flagged = i => P.reason[i] === 0 && FLAG.has(O.clusters[P.cluster[i]]);
  const curMapRule = buttons('ol-map-rule', [['all', 'all rules'], ...O.rules.map(r => [r.key, r.label]),
    ...(A ? [['ambient', 'ambient RNA flag']] : [])], () => Report.redraw());
  const tickText = () => O.clusters.map(c => FLAG.has(c) ? `<b><span style="color:${DIVS[5]}">${c}</span></b>` : c);
  // cluster label with its kept nuclei under it: the number, then the % of the cluster's singlets
  const tickKept = () => tickText().map((t, i) => `${t}<br><span style="font-size:10px;color:${css('--muted')}">` +
    `${n0(O.kept[i][0])}<br>${O.kept[i][1].toFixed(0)}%</span>`);
  const axisLabel = m => m.log ? `log1p ${m.label}` : m.label;
  O.metrics.forEach(m => { $('ol-x').add(new Option(axisLabel(m), m.column)); $('ol-y').add(new Option(axisLabel(m), m.column)); });
  $('ol-x').value = O.metrics[0].column; $('ol-y').value = O.metrics[Math.min(1, O.metrics.length - 1)].column;
  O.clusters.forEach(c => $('ol-cluster').add(new Option(c, c)));
  ['ol-x', 'ol-y', 'ol-cluster'].forEach(id => $(id).addEventListener('change', () => Report.redraw()));
  const tv = (m, v) => v == null ? null : metric(m).log ? Math.log1p(v) : v;   // missing stays missing

  subtabs('outliers', {
    common: cur => {
      bullets('ol-note', [`Kept: ${n0(T0.kept)} of ${n0(T0.singlets)} singlets. A singlet is removed if it fails any rule. See Methods for the rules.`,
        ...(A ? [A.flagged.length
          ? `Ambient RNA flag: QC cluster ${A.flagged.map(c => `${c} (median ambient share ${A.medians[c].toFixed(2)})`).join(', ')}, ${n0(A.n)} passing nuclei. They are flagged, not removed. On the plots, a flagged cluster has a purple number.`
          : `Ambient RNA flag: no QC cluster has a median ambient share above ${A.max_median}.`] : [])]);
      $('ol-legend').innerHTML = 'Removal step: ' + O.rules.map(r => `<span><i style="background:${r.colour}"></i>${esc(r.label)} (${n0(T0[r.key])})</span>`).join('') +
        `<span><i style="background:${css('--rule')}"></i>kept</span>`;
      $('ol-symkey').innerHTML = MED && cur === 'plots' ? `${esc(BATCH)} medians: ` +
        MED.groups.map((g, j) => `<span>${SYM_TEXT[j % 6]} ${esc(g)}</span>`).join('') : '';
    },
    plots: () => {
      const m = curMetric(), {label, log} = metric(m), keptOnly = curShow() === 'kept';
      const traces = (keptOnly ? [0] : ORDER).map(k => ({type: 'scattergl', mode: 'markers', x: IDX[k].map(i => P.cluster[i] + jitter(i)),
        y: IDX[k].map(i => P.values[m][i]), customdata: IDX[k].map(i => O.clusters[P.cluster[i]]), marker: dotStyle(k),
        hovertemplate: `cluster %{customdata}<br>${label} %{y:,}<br>${reasonLabel(k)}<extra></extra>`}));
      if (MED) MED.groups.forEach((g, j) => traces.push({type: 'scattergl', mode: 'markers',
        x: O.clusters.map((_, i) => i + (j - (MED.groups.length - 1) / 2) * 0.16), y: MED.values[m].map(row => row[j]),
        customdata: O.clusters.map((c, i) => [c, MED.n[i][j]]), marker: {symbol: SYM[j % 6], size: 8, color: css('--text'), line: {width: 1.5}},
        hovertemplate: `cluster %{customdata[0]}<br>${esc(BATCH)} ${esc(g)}: median ${label} %{y:,}<br>%{customdata[1]:,} singlets<extra></extra>`}));
      const shapes = [];
      O.thresholds[m].forEach(([lo, hi], i) => [[lo, LOW], [hi, css('--text')]].forEach(([v, colour]) => {
        if (v !== null && (!log || v > 0)) shapes.push({type: 'line', xref: 'x', yref: 'y', x0: i - 0.45, x1: i + 0.45, y0: v, y1: v, line: {color: colour, width: 1.5}}); }));
      const isAmb = m === AMB;
      if (isAmb) {
        shapes.push({type: 'line', xref: 'paper', yref: 'y', x0: 0, x1: 1, y0: A.max_median, y1: A.max_median, line: {color: css('--text'), width: 1.2, dash: 'dash'}});
        O.clusters.forEach((c, i) => { const v = A.medians[c]; if (v == null) return;
          if (FLAG.has(c)) shapes.push({type: 'line', xref: 'x', yref: 'y', x0: i - 0.47, x1: i + 0.47, y0: v, y1: v, line: {color: css('--text'), width: 5}});
          shapes.push({type: 'line', xref: 'x', yref: 'y', x0: i - 0.45, x1: i + 0.45, y0: v, y1: v, line: {color: FLAG.has(c) ? '#ffffff' : css('--text'), width: 2.5}}); });
      }
      draw('ol-plot', traces, {shapes, xaxis: axis({title: 'QC cluster (under it: kept nuclei, % of its singlets)',
        range: [-0.6, O.clusters.length - 0.4], tickvals: O.clusters.map((_, i) => i), ticktext: tickKept()}),
        yaxis: axis({title: label, type: log ? 'log' : 'linear'}), margin: {l: 64, r: 10, t: 14, b: 80}});
      const under = 'Under each cluster number: its kept nuclei, and their share of the cluster\'s singlets.';
      const show = keptOnly ? `Dots: up to ${O.sample} kept nuclei per cluster ("kept nuclei only").`
        : `Dots: every removed nucleus and up to ${O.sample} kept nuclei per cluster. Colour: the first rule that removes the nucleus, in the legend order.`;
      if (isAmb) return bullets('ol-read', ['One column = one QC cluster; dots spread at random inside it.', show, under,
        'Ambient share: the share of a nucleus\'s transcripts that CellBender estimates to be ambient RNA (0 = none, 1 = all).',
        `Thick line: the median of the cluster's passing nuclei. Dashed line: the label limit, ${A.max_median}.`,
        'A cluster with its median above the limit is flagged: white line with a dark edge, and a purple cluster number. The flag removes no nucleus.',
        `Open symbols: the median of each ${BATCH} in the cluster, from all of its singlets: ` + (MED ? MED.groups.map((g, j) => `${SYM_TEXT[j % 6]} ${g}`).join(', ') : '') + '.',
        'The share differs between cell types, so the flag works per cluster, not per nucleus.']);
      bullets('ol-read', ['One column = one QC cluster; dots spread at random inside it. Choose the metric, and all nuclei or the kept ones only, with the buttons.',
        show, under,
        'Lines: the cluster\'s limits. Dark line: upper limit. Blue line: lower limit.',
        `Open symbols: the median of each ${BATCH} in the cluster, from all of its singlets: ` +
        (MED ? MED.groups.map((g, j) => `${SYM_TEXT[j % 6]} ${g}`).join(', ') : '') + '.']);
    },
    scatter: () => {
      const mx = $('ol-x').value, my = $('ol-y').value, cl = $('ol-cluster').value, ci = O.clusters.indexOf(cl);
      const lx = axisLabel(metric(mx)), ly = axisLabel(metric(my));
      const traces = ORDER.map(k => { const idx = IDX[k].filter(i => ci < 0 || P.cluster[i] === ci);
        return {type: 'scattergl', mode: 'markers', x: idx.map(i => tv(mx, P.values[mx][i])), y: idx.map(i => tv(my, P.values[my][i])),
          customdata: idx.map(i => [O.clusters[P.cluster[i]], P.values[mx][i], P.values[my][i]]), marker: dotStyle(k),
          hovertemplate: `cluster %{customdata[0]}<br>${lx.replace('log1p ', '')} %{customdata[1]:,}<br>${ly.replace('log1p ', '')} %{customdata[2]:,}<br>${reasonLabel(k)}<extra></extra>`}; });
      const shapes = [];
      if (ci >= 0) [[mx, 'x'], [my, 'y']].forEach(([m, ax]) => (O.thresholds[m] ? O.thresholds[m][ci] : []).forEach((v, j) => {
        if (v === null) return; const t = tv(m, v);
        shapes.push(ax === 'x' ? {type: 'line', xref: 'x', yref: 'paper', x0: t, x1: t, y0: 0, y1: 1, line: {color: j ? css('--text') : LOW, width: 1.2, dash: 'dot'}}
                               : {type: 'line', xref: 'paper', yref: 'y', y0: t, y1: t, x0: 0, x1: 1, line: {color: j ? css('--text') : LOW, width: 1.2, dash: 'dot'}}); }));
      draw('ol-scatter', traces, {shapes, xaxis: axis({title: lx}), yaxis: axis({title: ly}), margin: {l: 64, r: 10, t: 16, b: 50}});
      bullets('ol-scatter-note', ['One dot = one singlet. Choose the two metrics and, if you want, one QC cluster.',
        'log1p = log(1 + value), the scale of the reads and genes limits. Hover shows the raw values.',
        'With one cluster chosen, dotted lines show its limits: dark = upper, blue = lower.']);
    },
    map: () => {
      const r = curMapRule(), M = P;
      if (!M.x.length) return;
      if (r === 'ambient') {
        const on = M.reason.flatMap((_, i) => flagged(i) ? [i] : []), off = M.reason.flatMap((_, i) => flagged(i) ? [] : [i]);
        draw('ol-map', [[off, {size: 2.5, color: css('--line'), opacity: 0.25}, 'not flagged'], [on, {size: 3, color: DIVS[5], opacity: 0.6}, 'passes, ambient RNA flag']]
          .map(([idx, marker, what]) => ({type: 'scattergl', mode: 'markers', x: idx.map(i => M.x[i]), y: idx.map(i => M.y[i]), marker,
            customdata: idx.map(i => [O.clusters[M.cluster[i]], M.values[AMB][i]]),
            hovertemplate: `cluster %{customdata[0]}<br>ambient share %{customdata[1]:.2f}<br>${what}<extra></extra>`})),
          {xaxis: blank, yaxis: Object.assign({scaleanchor: 'x'}, blank), margin: {l: 4, r: 4, t: 10, b: 4}});
        return bullets('ol-map-note', [`The QC map (${L.map}). Purple: kept nuclei in a flagged QC cluster. Grey: all other singlets. Kept nuclei are a sample.`,
          'A flagged cluster that sits apart on the map is a group of its own. Flagged nuclei spread over the map sit near real cell types.']);
      }
      const kOf = key => O.rules.findIndex(x => x.key === key) + 1;
      const traces = ORDER.map(k => { const on = r === 'all' || k === kOf(r);
        return {type: 'scattergl', mode: 'markers', x: IDX[k].map(i => M.x[i]), y: IDX[k].map(i => M.y[i]),
          customdata: IDX[k].map(i => O.clusters[M.cluster[i]]),
          marker: on && k ? Object.assign(dotStyle(k), {opacity: 0.45}) : {size: 2.5, color: k && r === 'all' ? dotStyle(k).color : css('--line'), opacity: 0.25},
          hovertemplate: `cluster %{customdata}<br>${reasonLabel(k)}<extra></extra>`}; });
      if (r !== 'all') { const k = kOf(r); traces.push(traces.splice(ORDER.indexOf(k), 1)[0]); }
      draw('ol-map', traces, {xaxis: blank, yaxis: Object.assign({scaleanchor: 'x'}, blank), margin: {l: 4, r: 4, t: 10, b: 4}});
      bullets('ol-map-note', [`The QC map (${L.map}). One dot = one singlet: every removed nucleus and a sample of the kept ones.`,
        'Buttons: show all rules, or only the nuclei removed first by one rule (the rest in grey).' + (A ? ' "ambient RNA flag" shows the flagged passing nuclei.' : '')]);
    },
    table: () => {
      bullets('ol-table-note', ['One row per QC cluster, in cluster order. Sort by a column with its header; reset restores cluster order.',
        'Kept: nuclei that pass every rule. Kept (%): their share of the cluster\'s singlets.',
        'Median and limits per metric are for the cluster\'s singlets. Blank: no limit on that side.',
        '"removed: <rule>" counts each nucleus once, under the first rule it fails, so the counts add up to the removed total.',
        ...(A ? [`Ambient RNA flag: "flagged" if the median ambient share of the passing nuclei is above ${A.max_median}. Blank: not flagged.`] : [])]);
      table('ol-table', O.table.header, O.table.rows, 'cluster');
    },
  });

  // --- Damage panel --------------------------------------------------------------------------------------------------
  // Each panel gene's % of the nucleus's counts on the QC map (the Clusters tab's sample). Shown only: no rule reads it.
  // Colour limit per gene: dm.vmax (a rare gene keeps a visible scale); colour as on every QC scale, white at the median.
  const DM = D.damage;
  if (DM) {
    const GRID = '';
    const curGene = buttons('dm-gene', [[GRID, 'Grid'], ...DM.genes.map((g, j) => [String(j), g])], () => Report.redraw());
    // median 0 (a gene absent from most nuclei): the purple half only, so a nucleus without the gene is white
    const UPPER = DIVS.slice(3).map((c, i, all) => [i / (all.length - 1), c]);
    const XY = D.clusters.map, scale = j => { const hi = DM.vmax[j] ?? 1;
      return median(DM.values[j]) > 0 ? cscale(DM.values[j], 0, hi) : {colorscale: UPPER, lo: 0, hi}; };
    const hover = j => DM.values[j].map(v => `${DM.genes[j]} ${v}% of counts`);
    // the grid is one figure with a subplot per gene: one WebGL context (a browser keeps only a few)
    const COLS = Math.min(5, DM.genes.length), ROWS = Math.ceil(DM.genes.length / COLS);
    // the small maps draw DM.grid: a sample from every QC cluster (qc_page.damage_panel; many large WebGL plots are slow)
    const G = DM.grid || XY.x.map((_, i) => i), thinned = G.length < XY.x.length;
    const thin = v => thinned ? G.map(i => v[i]) : v;
    const gx = thin(XY.x), gy = thin(XY.y);
    function gridFigure() {
      const layout = {margin: {l: 4, r: 4, t: 20, b: 4}, annotations: []};
      const traces = DM.genes.map((g, j) => {
        const c = j % COLS, r = Math.floor(j / COLS), n = j ? j + 1 : '', s = scale(j);
        const x0 = c / COLS, x1 = (c + 1) / COLS - 0.045, y1 = 1 - r / ROWS - 0.06, y0 = 1 - (r + 1) / ROWS + 0.02;
        layout[`xaxis${n}`] = Object.assign({domain: [x0, x1]}, blank);
        layout[`yaxis${n}`] = Object.assign({domain: [y0, y1], scaleanchor: `x${n}`}, blank);
        layout[`coloraxis${n}`] = {colorscale: s.colorscale, cmin: s.lo, cmax: s.hi,
          colorbar: {thickness: 8, len: 0.55 / ROWS, x: x1 + 0.005, xanchor: 'left', y: (y0 + y1) / 2, outlinewidth: 0}};
        layout.annotations.push({text: esc(g), x: x0, y: y1 + 0.01, xref: 'paper', yref: 'paper', xanchor: 'left',
          yanchor: 'bottom', showarrow: false, font: {size: 12}});
        return {type: 'scattergl', mode: 'markers', x: gx, y: gy, xaxis: `x${n}`, yaxis: `y${n}`, text: thin(hover(j)),
          hoverinfo: 'text', marker: {size: 2.5, opacity: 0.5, color: thin(DM.values[j]), coloraxis: `coloraxis${n}`}};
      });
      draw('dm-grid', traces, layout);
    }
    // one gene: the species file's reason under the gene name
    const oneMap = j => { const s = scale(j);
      map('dm-map', XY, {color: DM.values[j], colorscale: s.colorscale, cmin: s.lo, cmax: s.hi, opacity: 0.5,
        colorbar: {thickness: 8, len: 0.5, title: {text: '%', side: 'top'}}}, hover(j),
        {title: {text: `<b>${esc(DM.genes[j])}</b><br><span style="font-size:12px;color:${css('--muted')}">${doiHtml(DM.reasons[j] || 'no reason given in the species file')}</span>`,
          font: {size: 14}, x: 0.02, y: 0.98, yanchor: 'top'}, margin: {l: 4, r: 4, t: 56, b: 4}}); };
    table('dm-table', ['function', 'genes', 'notes'], DM.groups.map(g => [g.function, g.genes.join(', '), g.notes.join('; ')]), 'species file order', undefined, [0, 2]);
    Report.onShow('damage', () => {
      const pick = curGene();
      bullets('dm-note', ['The damage panel: genes the species file lists as signs of damaged nuclei, debris or stress. The table groups them by function.',
        'The panel is only shown. No rule reads it, and it removes no nucleus.',
        'Use the buttons to show every gene as a small map (Grid), or one gene on a large map.',
        thinned ? `The small maps show ${n0(gx.length)} nuclei, sampled from every QC cluster (at least 20 each), so they draw fast. A large map shows the whole sample.` : null]);
      // one plot at a time: free the hidden one (a browser keeps only a few WebGL contexts)
      const [on, off] = pick === GRID ? ['dm-grid', 'dm-map'] : ['dm-map', 'dm-grid'];
      if ($(off).classList.contains('js-plotly-plot')) Plotly.purge($(off));
      $(off).hidden = true; $(on).hidden = false;
      if (pick === GRID) gridFigure(); else oneMap(+pick);
      bullets('dm-read', [`The QC map (${L.map}). One dot = one nucleus (a sample). Colour: the gene's share of the nucleus's counts (%).`,
        'Colour limit: the 99th percentile of each gene, or of the nuclei with the gene when most have none. Nuclei above it get the top colour.',
        'White = the median nucleus. Blue = below the median, purple = above.',
        'Most nuclei have none of some genes: their median is 0, so their scale runs from white (0) to purple, with no blue.']);
    });
  }

  // --- TopOMetry: shared tab (topometry_tab.js) -------------------------------------------------------------------
  TopoTab.init(D.topometry && Object.assign({diverging: true, cluster_label: 'QC cluster'}, D.topometry));

  // --- Clusters ------------------------------------------------------------------------------------------------------
  const K = D.clusters, clMaps = $('cl-maps');
  Object.keys(K.colour_by).forEach(() => { const d = document.createElement('div'); d.style.height = '360px'; clMaps.append(d); });
  subtabs('clusters', {
    maps: () => {
      Object.entries(K.colour_by).forEach(([name, c], i) => map(clMaps.children[i], K.map, catColour(c), catText(c),
        {title: {text: name, font: {size: 12}, x: 0.02}}));
      bullets('cl-map-note', [`The QC map (${L.map}), one map per colouring. One dot = one nucleus (a sample).`,
        `Every ${BATCH} should mix inside every cluster. A cluster of one ${BATCH} only is a batch effect, not a cell type.`,
        'The outlier plots per cluster are on the Outliers tab.']);
    },
    tree: () => {
      const TR = K.tree, R = K.resolutions, lab = r => r.replace(/^.*res/, 'res ');
      const bins = [[0.1, 0.25], [0.25, 0.5], [0.5, 0.75], [0.75, 1.01]];
      const traces = bins.map(([lo, hi], b) => { const x = [], y = [];
        TR.edges.filter(e => e[4] >= lo && e[4] < hi).forEach(([i, xa, xb]) => { x.push(xa, xb, null); y.push(-i, -i - 1, null); });
        return {type: 'scatter', mode: 'lines', x, y, hoverinfo: 'skip', line: {color: css('--muted'), width: 0.6 + 1.2 * b}, opacity: 0.25 + 0.2 * b}; });
      const N = TR.nodes, maxN = Math.max(...N.map(n => n[3]));
      traces.push({type: 'scatter', mode: 'markers+text', x: N.map(n => n[1]), y: N.map(n => -n[0]), text: N.map(n => n[2]),
        textfont: {size: 8, color: css('--text')}, textposition: 'middle center',
        customdata: N.map(n => [lab(R[n[0]]), n[2], n[3], n[4]]),
        marker: Object.assign({size: N.map(n => 8 + 26 * Math.sqrt(n[3] / maxN)), color: N.map(n => n[4])},
          (s => ({cmin: s.lo, cmax: s.hi, colorscale: s.colorscale}))(cscale(N.map(n => n[4]), 0, 1)), { line: {color: css('--muted'), width: 0.8}, colorbar: {title: 'stability', thickness: 8, len: 0.5}}),
        hovertemplate: '%{customdata[0]}, cluster %{customdata[1]}<br>%{customdata[2]:,} nuclei<br>stability %{customdata[3]:.2f}<extra></extra>'});
      const ci = R.indexOf(K.chosen);
      if (ci >= 0) traces.push({type: 'scatter', mode: 'markers', x: N.filter(n => n[0] === ci).map(n => n[1]), y: N.filter(n => n[0] === ci).map(n => -ci),
        marker: {size: N.filter(n => n[0] === ci).map(n => 12 + 26 * Math.sqrt(n[3] / maxN)), color: 'rgba(0,0,0,0)', line: {color: css('--accent'), width: 2.5}}, hoverinfo: 'skip'});
      draw('cl-tree', traces, {xaxis: Object.assign({range: [-0.03, 1.03]}, blank),
        yaxis: axis({tickvals: R.map((_, i) => -i), showline: false, ticks: '',
          ticktext: R.map((r, i) => i === ci ? `<b><span style="color:${css('--accent')}">${lab(r)} (used)</span></b>` : lab(r))}),
        shapes: ci >= 0 ? [{type: 'rect', xref: 'paper', yref: 'y', x0: 0, x1: 1, y0: -ci - 0.25, y1: -ci + 0.25,
          fillcolor: css('--accent-soft'), line: {width: 0}, layer: 'below'}] : [], margin: {l: 90, r: 10, t: 10, b: 10}});
      bullets('cl-tree-note', ['A clustree-style tree. One row = one resolution, low at the top. One circle = one cluster; size = nuclei.',
        `A line joins a cluster to one at the next resolution that takes at least ${100 * TR.min_prop}% of its nuclei from it. Thicker, darker lines: a larger share.`,
        'Circle colour: stability, the mean best Jaccard index with the clusters of the other resolutions. Dark = the cluster stays the same.',
        'Many lines into one circle mean it mixes nuclei from several parents. That split is less stable.',
        `Purple band and outlines: the resolution used for the QC clusters (${K.chosen ? K.chosen.replace(/^.*res/, 'res ') : ''}).`]);
    },
  });

  Report.start();
})().catch(Report.fail);

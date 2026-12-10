// The QC report (DRAFT). All numbers come from the JSON in #report-data (see gep_lib/qc.py).
// TODO before merging: layout(), axis(), draw(), bullets() and the simple table() duplicate report.js; move them to base.js.
(async () => {
  await Report.library('plotly-gz');
  const D = JSON.parse(await Report.unpack('report-data'));
  const $ = id => document.getElementById(id);
  const css = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  const CONFIG = {responsive: false, displaylogo: false, modeBarButtonsToRemove: ['select2d', 'lasso2d', 'autoScale2d'],
                  toImageButtonOptions: {format: 'svg'}};
  const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;');
  const bullets = (id, items) => { $(id).innerHTML = items.filter(Boolean).map(s => `<li>${esc(s)}</li>`).join(''); };
  const n0 = v => v === null || v === undefined ? '' : Number(v).toLocaleString('en-GB', {maximumFractionDigits: 0});
  const pct = (a, b) => b ? `${(100 * a / b).toFixed(1)}%` : '';
  const OUT = css('--accent');     // doublets: UCL purple

  function layout(extra) {
    return Object.assign({paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)',
      font: {color: css('--text'), size: 12, family: css('--font')}, margin: {l: 56, r: 10, t: 28, b: 44},
      showlegend: false, hoverlabel: {font: {size: 12, family: css('--font')}, bgcolor: css('--bg'), bordercolor: css('--line')}},
      extra);
  }
  const axis = extra => Object.assign({showgrid: false, zeroline: false, linecolor: css('--line'), linewidth: 1, ticks: 'outside',
    tickcolor: css('--line'), ticklen: 4, automargin: true}, extra);
  const draw = (el, traces, extra) => {
    el = typeof el === 'string' ? $(el) : el;
    Plotly.react(el, traces, layout(Object.assign({width: el.clientWidth, height: el.clientHeight}, extra)), CONFIG);
  };
  const blank = {visible: false};

  // a plain table with the shared tool row (downloads); rows already in their default order
  function table(id, head, rows, order, full) {
    const host = $(id), t = document.createElement('table');
    const tr = cells => { const r = document.createElement('tr');
      cells.forEach((c, j) => { const td = document.createElement(cells === head ? 'th' : 'td'); td.textContent = c;
        if (typeof rows[0]?.[j] === 'number') td.className = 'num'; r.append(td); }); return r; };
    const th = document.createElement('thead'); th.append(tr(head));
    const tb = document.createElement('tbody'); rows.forEach(r => tb.append(tr(r.map(v => typeof v !== 'number' ? v
      : Number.isInteger(v) || Math.abs(v) >= 100 ? n0(v) : v.toLocaleString('en-GB', {maximumFractionDigits: 2})))));
    t.append(th, tb); host.replaceChildren(t);
    Report.tableTools(host, {name: host.dataset.name, order, data: full || (() => [head, rows])});
  }
  const map = (el, xy, colour, text, extra) => draw(el, [{type: 'scattergl', mode: 'markers', x: xy.x, y: xy.y, text,
    hoverinfo: 'text', marker: Object.assign({size: 2.5, opacity: 0.35}, colour)}],
    Object.assign({xaxis: blank, yaxis: Object.assign({scaleanchor: 'x'}, blank), margin: {l: 4, r: 4, t: 28, b: 4}}, extra));
  const catColour = c => ({color: c.codes.map(k => k < 0 ? css('--line') : c.colours[k])});
  const catText = c => c.codes.map(k => c.categories[k] ?? 'missing');

  const ramp = () => [[0, css('--panel')], [1, css('--accent')]];
  // continuous colour: purple ramp, or (payload 'diverging') the UCL diverging scale centred on the median of the values
  const DIVS = ['#166073', '#24a0bf', '#acefff', '#f7f7f7', '#ddbdff', '#993bff', '#361a54'];
  const median = v => { const s2 = v.filter(x => x !== null && isFinite(x)).sort((x, y) => x - y); return s2[Math.floor((s2.length - 1) / 2)]; };
  const cscale = (vals, lo, hi, div) => { if (!div) return {colorscale: ramp(), lo, hi};
    return {colorscale: divAt((median(vals) - lo) / Math.max(hi - lo, 1e-9)), lo, hi}; };
  // diverging colours with white at position p (0-1): the blue half spread over [0, p], the purple half over [p, 1]
  const divAt = p => { p = Math.min(0.98, Math.max(0.02, p)); const h = (DIVS.length - 1) / 2;
    return DIVS.map((c, i) => [i <= h ? p * i / h : p + (1 - p) * (i - h) / h, c]); };
  const plateColour = (plates) => Object.fromEntries(plates.map((p, i) => [p, ['#4b2e83', '#0097a9', '#ea7600', '#8f993e', '#d50032', '#6c1f80'][i % 6]]));

  // sub-tabs (same as report.js; to move to base.js)
  function subtabs(tab, drawers) {
    const host = document.querySelector(`.subtabs[data-tab="${tab}"]`);
    let cur = host.querySelector('button').dataset.value;
    const show = () => {
      document.querySelectorAll(`.subpanel[data-tab="${tab}"]`).forEach(p => {
        const on = p.dataset.sub === cur;
        if (!on && !p.hidden) p.querySelectorAll('.js-plotly-plot').forEach(x => Plotly.purge(x));
        p.hidden = !on;
      });
      (drawers.common || (() => {}))(cur);
      (drawers[cur] || (() => {}))();
    };
    Report.segmented(host, v => { cur = v; show(); });
    Report.onShow(tab, show);
  }
  // a segmented control filled from [value, label] pairs
  function buttons(id, items, onChange) {
    const host = $(id);
    host.innerHTML = items.map(([v, l], i) => `<button type="button" data-value="${esc(v)}" aria-pressed="${i === 0}">${esc(l)}</button>`).join('');
    let cur = items.length ? items[0][0] : null;
    Report.segmented(host, v => { cur = v; onChange(v); });
    return () => cur;
  }

  // --- Steps -------------------------------------------------------------------------------------------------------
  let stepsBy = 'n';
  Report.segmented($('steps-by'), v => { stepsBy = v; Report.redraw(); });
  Object.keys(D.steps_all).filter(k => k !== 'all plates').forEach(p => $('steps-plate').add(new Option(p, p)));
  $('steps-plate').addEventListener('change', () => Report.redraw());
  const STEP_HEAD = ['step', 'what it does', 'settings', 'nuclei in', 'nuclei out', 'removed', 'reads kept', 'median genes', 'median transcripts'];
  Report.onShow('steps', () => {
    const scope = $('steps-plate').value || 'all plates', rows = D.steps_all[scope];
    const fr = rows.filter(r => !String(r[0]).endsWith('(label)'));        // label rows remove nothing: table only
    draw('steps-funnel', [{type: 'funnel', y: fr.map(r => r[0]), x: fr.map(r => stepsBy === 'n' ? r[4] : r[6]),
      texttemplate: '%{x:,} (%{percentInitial:.0%})', marker: {color: css('--accent')}, connector: {line: {color: css('--line')}},
      hovertemplate: `%{y}<br>%{x:,} ${stepsBy === 'n' ? 'nuclei' : 'reads'}<extra></extra>`}],
      {margin: {l: 130, r: 10, t: 30, b: 10}, yaxis: axis({}),
       title: {text: `${stepsBy === 'n' ? 'Nuclei' : 'Reads'} left after each step: ${scope}`, font: {size: 13}, x: 0.01}});
    bullets('steps-note', ['One row per step, in pipeline order. The outlier step has one row per rule, in rule order.',
      'Outlier rows: a nucleus counts under the first rule it fails, so each row starts from the nuclei left by the row above.',
      'Rows marked "(label)" add a label and remove no nucleus. They are in the table, not the plot.',
      'Use the buttons to count nuclei or reads. The plate list changes the plot and the table.',
      'Downloads hold every scope (all plates and each plate), with a scope column.', D.steps_caveat]);
    table('steps-table', STEP_HEAD, rows.map(r => r.map(v => v ?? '')), 'pipeline order',
      () => [['scope', ...STEP_HEAD], Object.entries(D.steps_all).flatMap(([k, rs]) => rs.map(r => [k, ...r.map(v => v ?? '')]))]);
  });

  // --- CellBender ---------------------------------------------------------------------------------------------------
  const B = D.cellbender, PC = plateColour(B.plates);
  const knees = $('cb-knees');
  B.plates.forEach(p => { const d = document.createElement('div'); d.style.height = '280px'; knees.append(d); });
  Report.onShow('cellbender', () => {
    bullets('cellbender-note', ['CellBender runs once per plate. It gives each barcode a cell probability and estimates the share of ambient RNA in each nucleus.',
      'The counts stay raw. The report uses the ambient estimate only (ambient flag, Outliers tab).',
      'A barcode with probability above 0.5 is kept as a nucleus.']);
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
    bullets('cb-knee-note', ['One plot per plate. Line: raw transcripts of every barcode, largest first (log scales).',
      'Red dots: CellBender\'s cell probability (right axis) for the barcodes it analysed. A sample of up to 6,000 per plate.',
      'Expected shape: probability near 1 on the plateau, then a sharp drop near the knee of the line.']);
    const F = B.called, parts = [['kept', css('--accent')], ['outliers', '#9a94a3'], ['doublets', '#c9c4cf'], ['minimal filter', css('--line')]];
    draw('cb-fate', parts.map(([k, colour]) => ({type: 'bar', orientation: 'h', name: k, y: F.plate, x: F[k],
      marker: {color: colour}, hovertemplate: `%{y}<br>${k}: %{x:,}<extra></extra>`})),
      {barmode: 'stack', annotations: F.plate.map((p, i) => ({x: F.called[i], y: p, xanchor: 'left', showarrow: false,
         text: ` ${pct(F.kept[i], F.called[i])} kept`, font: {size: 12, color: css('--text')}})), showlegend: true, legend: {orientation: 'h', y: 1.15}, xaxis: axis({title: 'nuclei called by CellBender'}),
       yaxis: axis({autorange: 'reversed'}), margin: {l: 40, r: 10, t: 40, b: 44}});
    bullets('cb-fate-note', ['One bar = the nuclei CellBender called on one plate.',
      'Purple: kept after all QC; the percentage kept is written after the bar. Greys: removed later, by the minimal filter, as doublets, or as outliers.']);
    draw('cb-curves', B.plates.flatMap(p => { const C = B.curves[p]; return C ? [
      {type: 'scatter', mode: 'lines', x: C.train_epoch, y: C.train_elbo, name: `${p} train`, line: {color: PC[p], width: 1.5}},
      {type: 'scatter', mode: 'markers', x: C.test_epoch, y: C.test_elbo, name: `${p} test`, marker: {color: PC[p], size: 5}}] : []; }),
      {showlegend: true, legend: {orientation: 'h', y: 1.18}, xaxis: axis({title: 'epoch'}), yaxis: axis({title: 'ELBO (higher = better fit)'}),
       margin: {l: 64, r: 10, t: 40, b: 44}});
    bullets('cb-curves-note', ['Training curves: line = training ELBO per epoch, dots = test ELBO.',
      'A curve that is flat at the end has converged. A test curve that falls while training rises means over-fitting.']);
    table('cb-metrics', B.metrics.header.map(h => h.replace(/_/g, ' ')), B.metrics.rows, 'plate');
    bullets('cb-metrics-note', ['CellBender\'s own summary, one row per plate. Found cells: barcodes above probability 0.5.',
      'Convergence indicator: CellBender\'s check of the last epochs. Lower is better; above about 1 can mean a run should be longer.',
      ...(B.metrics.header.some(h => h.startsWith('median ambient')) ? ['Median ambient share: the median share of a nucleus\'s raw transcripts that CellBender estimates to be ambient RNA. "Nuclei": after the minimal filter. "Kept": after all QC.'] : [])]);
  });

  // --- Doublets -----------------------------------------------------------------------------------------------------
  const DB = D.doublets, short = c => c ? c.replace(/_calls$/, '') : '';
  const plateCur = buttons('db-plate', Object.keys(DB.by_well).map(p => [p, p]), () => Report.redraw());
  const vennCur = buttons('db-venn-plate', [['', 'all plates'], ...Object.keys(DB.agree_plate || {}).map(p => [p, p])], () => Report.redraw());
  const dbMaps = $('db-maps');
  const FEAT = [['call', `Doublet calls: ${short(DB.well_caller)}`], ['gene_count', 'genes (log10)'], ['tscp_count', 'transcripts (log10)'], ['mread_count', 'reads (log10)']];
  FEAT.forEach(() => dbMaps.append(document.createElement('div')));
  const q99 = v => { const s2 = [...v].sort((x, y) => x - y); return s2[Math.floor(0.99 * (s2.length - 1))]; };
  Report.onShow('doublets', () => {
    const M = DB.map;
    FEAT.forEach(([k, title], i) => {
      if (!M || !M[k]) return;
      // doublet calls on the two sides of the diverging palette: singlets light heritage blue, doublets purple
      const colour = k === 'call' ? (D.diverging ? {color: M.call.map(c => c ? DIVS[5] : DIVS[2])} : {color: M.call.map(c => c ? OUT : css('--rule')), opacity: 0.7})
        : (s => ({color: M[k], colorscale: s.colorscale, cmin: s.lo, cmax: s.hi, colorbar: {thickness: 8, len: 0.7}}))(cscale(M[k], Math.min(...M[k]), q99(M[k]), D.diverging));
      map(dbMaps.children[i], M, colour, k === 'call' ? M.call.map(c => c ? 'doublet' : 'singlet') : M[k].map(v => `${title} ${v}`),
        {title: {text: title, font: {size: 12}, x: 0.02}});
    });
    bullets('db-map-note', [`One dot = one nucleus (a sample). First map: purple = called a doublet, ${D.diverging ? 'light blue' : 'grey'} = singlet. Other maps: genes, transcripts and reads per nucleus (log10).`,
      'Colour limit: the 99th percentile of each value. Nuclei above it get the top colour.',
      D.diverging ? 'Colour: centred on the median (white). Blue = below the median, purple = above.' : '',
      'Doublets often have more genes, transcripts and reads than their neighbours. A purple patch with high counts is a doublet cluster, not a cell type.']);
    // Venn of the two callers
    const A = vennCur() ? DB.agree_plate[vennCur()] : DB.agree;
    if (A) {
      const [a, b] = DB.callers.map(short);
      draw('db-venn', [{type: 'scatter', mode: 'markers', x: [0, 10], y: [0, 6.2], marker: {opacity: 0}, hoverinfo: 'skip'}],
        {xaxis: {visible: false, range: [0, 10], fixedrange: true}, yaxis: {visible: false, range: [0, 6.2], fixedrange: true, scaleanchor: 'x', constrain: 'domain'},
        shapes: [{type: 'circle', x0: 1.2, x1: 5.8, y0: 0.7, y1: 5.3, line: {color: D.diverging ? DIVS[5] : css('--accent'), width: 2}, fillcolor: D.diverging ? DIVS[5] : css('--accent'), opacity: 0.15},
                 {type: 'circle', x0: 4.2, x1: 8.8, y0: 0.7, y1: 5.3, line: {color: '#24a0bf', width: 2}, fillcolor: '#24a0bf', opacity: 0.15}],
        annotations: [[2.6, 3, n0(A.only_a)], [5, 3, n0(A.both)], [7.4, 3, n0(A.only_b)], [3.5, 5.7, a], [6.5, 5.7, b]]
          .map(([x, y, t]) => ({x, y, text: t, showarrow: false, font: {size: 14, color: css('--text')}})),
        margin: {l: 4, r: 4, t: 10, b: 4}});
      bullets('db-agree', [`Nuclei called doublets by ${a} only, by both, and by ${b} only (${vennCur() || 'all plates'}). Neither: ${n0(A.neither)}.`,
        `Jaccard index of the two doublet sets: ${(A.both / (A.both + A.only_a + A.only_b)).toFixed(2)}.`,
        `${short(DB.well_caller)} decides which nuclei are removed. ${DB.callers.length > 1 ? short(DB.callers[1]) : ''} is for comparison only.`]);
    }
    // wells as a plate grid
    const W = (DB.by_well[plateCur()] || []).filter(w => /^[A-Z]+\d+$/.test(w[0]));   // skip missing or odd labels
    const rows = [...new Set(W.map(w => w[0].match(/^[A-Z]+/)[0]))].sort();
    const cols = [...new Set(W.map(w => +w[0].match(/\d+$/)[0]))].sort((x, y) => x - y);
    const at = Object.fromEntries(W.map(w => [w[0], w]));
    const z = rows.map(r => cols.map(c => at[`${r}${c}`] ? at[`${r}${c}`][2] : null));
    const zf = z.flat().filter(v => v !== null), ws = cscale(zf, Math.min(...zf), Math.max(...zf), D.diverging);
    draw('db-wells', [{type: 'heatmap', x: cols.map(String), y: rows, z, colorscale: ws.colorscale, zmin: ws.lo, zmax: ws.hi, xgap: 2, ygap: 2,
      text: rows.map(r => cols.map(c => at[`${r}${c}`] ? `${at[`${r}${c}`][2].toFixed(0)}` : '')), texttemplate: '%{text}',
      customdata: rows.map(r => cols.map(c => at[`${r}${c}`] ? at[`${r}${c}`][1] : 0)),
      hovertemplate: 'well %{y}%{x}<br>%{z:.1f}% doublets of %{customdata:,} nuclei<extra></extra>', colorbar: {title: '%', thickness: 8}}],
      {xaxis: axis({side: 'top', type: 'category'}), yaxis: axis({autorange: 'reversed', type: 'category'}), margin: {l: 30, r: 10, t: 30, b: 10}});
    bullets('db-wells-note', ['The first-round plate of one plate: letters = rows, numbers = columns. Each box: % of its nuclei called doublets.',
      'Doublets form only inside a well, because each well holds one sample. Hover for the number of nuclei.']);
    table('db-table', ['plate', 'nuclei', ...DB.callers.map(c => `% doublets: ${short(c)}`)],
      DB.by_plate.map(p => [p.plate, p.n, ...DB.callers.map(c => p[c])]), 'plate');
  });

  // --- Outliers ------------------------------------------------------------------------------------------------------
  // Dots coloured by the first rule that removes the nucleus. Sub-tabs: limits per cluster, scatter, map, table.
  const O = D.outliers, P = O.points, T0 = O.totals, MED = O.medians;
  const RULE = {mread_count: ['reads', '#e2001a'], gene_count: ['genes', '#ea7600'], tscp_count: ['transcripts', '#8f993e'],
                pct_counts_mito: ['mito %', '#0097a9'], pct_rrna: ['rRNA %', '#9d5cb8']};
  const LOW = '#1f6fd1';
  const SYM = ['circle-open', 'square-open', 'diamond-open', 'triangle-up-open', 'x-thin-open', 'star-open'];
  const SYM_TEXT = ['○', '□', '◇', '△', '×', '☆'];
  const jitter = i => (((i * 2654435761) >>> 0) % 1000 / 1000 - 0.5) * 0.7;
  const ORDER = [0, ...O.rules.map((_, k) => O.rules.length - k)];         // kept at the bottom, first rule on top
  const byReason = k => P.reason.flatMap((r, i) => r === k ? [i] : []);
  const IDX = Object.fromEntries(ORDER.map(k => [k, byReason(k)]));
  const reasonLabel = k => k ? 'removed: ' + RULE[O.rules[k - 1]][0] : 'kept';
  const dotStyle = k => ({size: k ? 3.5 : 2.5, color: k ? RULE[O.rules[k - 1]][1] : css('--rule'), opacity: k ? 0.9 : 0.6});
  const curMetric = buttons('ol-metric', O.metrics.map(([m, l]) => [m, l]), () => Report.redraw());
  const A = O.ambient, AMB = A ? A.column : null, FLAG = A ? new Set(A.flagged) : new Set();
  const flagged = i => P.reason[i] === 0 && FLAG.has(O.clusters[P.cluster[i]]);
  const curMapRule = buttons('ol-map-rule', [['all', 'all rules'], ...O.rules.map(r => [r, RULE[r][0]]),
    ...(A ? [['ambient', 'ambient flag']] : [])], () => Report.redraw());
  const tickText = () => O.clusters.map(c => FLAG.has(c) ? `<b><span style="color:${DIVS[5]}">${c}</span></b>` : c);
  const SC = O.scatter_metrics.map(([m, l, log]) => [m, log ? `log1p ${l}` : l, log]);
  SC.forEach(([m, l]) => { $('ol-x').add(new Option(l, m)); $('ol-y').add(new Option(l, m)); });
  $('ol-x').value = 'mread_count'; $('ol-y').value = 'gene_count';
  O.clusters.forEach(c => $('ol-cluster').add(new Option(c, c)));
  ['ol-x', 'ol-y', 'ol-cluster'].forEach(id => $(id).addEventListener('change', () => Report.redraw()));
  const tv = (m, v) => SC.find(s => s[0] === m)[2] ? Math.log1p(v) : v;

  subtabs('outliers', {
    common: cur => {
      bullets('ol-note', [`Kept: ${n0(T0.kept)} of ${n0(T0.singlets)} singlets ${O.compare ? ` (${O.compare.label}: ${n0(O.compare.kept)})` : ''}. A singlet is removed if it fails any rule. See Methods for the rules.`,
        ...(A ? [A.flagged.length
          ? `Ambient flag: QC cluster ${A.flagged.map(c => `${c} (median ambient share ${A.medians[c].toFixed(2)})`).join(', ')}, ${n0(A.n)} kept nuclei. They are labelled, not removed.`
          : `Ambient flag: no QC cluster has a median ambient share above ${A.max_median}.`] : [])]);
      $('ol-legend').innerHTML = 'Removal step: ' + O.rules.map(r => `<span><i style="background:${RULE[r][1]}"></i>${esc(RULE[r][0])} (${n0(T0[r])})</span>`).join('') +
        `<span><i style="background:${css('--rule')}"></i>kept</span>`;
      $('ol-symkey').innerHTML = MED && cur === 'plots' ? 'Plate medians: ' +
        MED.groups.map((g, j) => `<span>${SYM_TEXT[j % 6]} ${esc(g)}</span>`).join('') : '';
    },
    plots: () => {
      const m = curMetric(), [, label, log] = O.metrics.find(x => x[0] === m);
      const traces = ORDER.map(k => ({type: 'scattergl', mode: 'markers', x: IDX[k].map(i => P.cluster[i] + jitter(i)),
        y: IDX[k].map(i => P[m][i]), customdata: IDX[k].map(i => O.clusters[P.cluster[i]]), marker: dotStyle(k),
        hovertemplate: `cluster %{customdata}<br>${label} %{y:,}<br>${reasonLabel(k)}<extra></extra>`}));
      if (MED) MED.groups.forEach((g, j) => traces.push({type: 'scattergl', mode: 'markers',
        x: O.clusters.map((_, i) => i + (j - (MED.groups.length - 1) / 2) * 0.16), y: MED.values[m].map(row => row[j]),
        customdata: O.clusters.map((c, i) => [c, MED.n[i][j]]), marker: {symbol: SYM[j % 6], size: 8, color: css('--text'), line: {width: 1.5}},
        hovertemplate: `cluster %{customdata[0]}<br>plate ${g}: median ${label} %{y:,}<br>%{customdata[1]:,} singlets<extra></extra>`}));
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
      draw('ol-plot', traces, {shapes, xaxis: axis({title: 'QC cluster', range: [-0.6, O.clusters.length - 0.4],
        tickvals: O.clusters.map((_, i) => i), ticktext: tickText()}), yaxis: axis({title: label, type: log ? 'log' : 'linear'}),
        margin: {l: 64, r: 10, t: 14, b: 44}});
      if (isAmb) return bullets('ol-read', ['One column = one QC cluster; dots spread at random inside it.',
        'Ambient share: the share of a nucleus\'s transcripts that CellBender estimates to be ambient RNA (0 = none, 1 = all).',
        `Thick line: the median of the cluster's kept nuclei. Dashed line: the flag limit, ${A.max_median}.`,
        'A cluster with its median above the limit is flagged: white line with a dark edge, and a purple cluster number. The flag is a label; it removes no nucleus.',
        'Open symbols: the median of each plate in the cluster, from all of its singlets: ' + (MED ? MED.groups.map((g, j) => `${SYM_TEXT[j % 6]} ${g}`).join(', ') : '') + '.',
        'The share also rises with age and differs between cell types, so the flag works per cluster, not per nucleus.']);
      bullets('ol-read', ['One column = one QC cluster; dots spread at random inside it. Choose the metric with the buttons.',
        `Dots: every removed nucleus and up to ${O.sample} kept nuclei per cluster. Colour: the first rule that removes the nucleus, in the legend order.`,
        'Lines: the cluster\'s limits. Dark line: upper limit. Blue line: lower limit.',
        'Open symbols: the median of each plate in the cluster, from all of its singlets: ' +
        (MED ? MED.groups.map((g, j) => `${SYM_TEXT[j % 6]} ${g}`).join(', ') : '') + '.']);
    },
    scatter: () => {
      const mx = $('ol-x').value, my = $('ol-y').value, cl = $('ol-cluster').value, ci = O.clusters.indexOf(cl);
      const lx = SC.find(s => s[0] === mx)[1], ly = SC.find(s => s[0] === my)[1];
      const traces = ORDER.map(k => { const idx = IDX[k].filter(i => ci < 0 || P.cluster[i] === ci);
        return {type: 'scattergl', mode: 'markers', x: idx.map(i => tv(mx, P[mx][i])), y: idx.map(i => tv(my, P[my][i])),
          customdata: idx.map(i => [O.clusters[P.cluster[i]], P[mx][i], P[my][i]]), marker: dotStyle(k),
          hovertemplate: `cluster %{customdata[0]}<br>${lx.replace('log1p ', '')} %{customdata[1]:,}<br>${ly.replace('log1p ', '')} %{customdata[2]:,}<br>${reasonLabel(k)}<extra></extra>`}; });
      const shapes = [];
      if (ci >= 0) [[mx, 'x'], [my, 'y']].forEach(([m, ax]) => (O.thresholds[m] ? O.thresholds[m][ci] : []).forEach((v, j) => {
        if (v === null) return; const t = tv(m, v);
        shapes.push(ax === 'x' ? {type: 'line', xref: 'x', yref: 'paper', x0: t, x1: t, y0: 0, y1: 1, line: {color: j ? css('--text') : LOW, width: 1.2, dash: 'dot'}}
                               : {type: 'line', xref: 'paper', yref: 'y', y0: t, y1: t, x0: 0, x1: 1, line: {color: j ? css('--text') : LOW, width: 1.2, dash: 'dot'}}); }));
      draw('ol-scatter', traces, {shapes, xaxis: axis({title: lx}), yaxis: axis({title: ly}), margin: {l: 64, r: 10, t: 16, b: 50}});
      bullets('ol-scatter-note', ['One dot = one singlet. Choose the two metrics and, if you want, one QC cluster.',
        'log1p = log(1 + value), the scale the reads and genes limits use. Hover shows the raw values.',
        'With one cluster chosen, dotted lines show its limits: dark = upper, blue = lower.']);
    },
    map: () => {
      const r = curMapRule(), M = P;
      if (!M.x.length) return;
      if (r === 'ambient') {
        const on = M.reason.flatMap((_, i) => flagged(i) ? [i] : []), off = M.reason.flatMap((_, i) => flagged(i) ? [] : [i]);
        draw('ol-map', [[off, {size: 2.5, color: css('--line'), opacity: 0.25}, 'not flagged'], [on, {size: 3, color: DIVS[5], opacity: 0.6}, 'kept, ambient flag']]
          .map(([idx, marker, what]) => ({type: 'scattergl', mode: 'markers', x: idx.map(i => M.x[i]), y: idx.map(i => M.y[i]), marker,
            customdata: idx.map(i => [O.clusters[M.cluster[i]], M[AMB][i]]),
            hovertemplate: `cluster %{customdata[0]}<br>ambient share %{customdata[1]:.2f}<br>${what}<extra></extra>`})),
          {xaxis: blank, yaxis: Object.assign({scaleanchor: 'x'}, blank), margin: {l: 4, r: 4, t: 10, b: 4}});
        return bullets('ol-map-note', ['The QC map (msTopoMAP). Purple: kept nuclei in a flagged QC cluster. Grey: all other singlets. Kept nuclei are a sample.',
          'A flagged cluster that sits apart on the map is a group of its own. Flagged nuclei spread over the map sit near real cell types.']);
      }
      const kOf = rr => O.rules.indexOf(rr) + 1;
      const traces = ORDER.map(k => { const on = r === 'all' || k === kOf(r);
        return {type: 'scattergl', mode: 'markers', x: IDX[k].map(i => M.x[i]), y: IDX[k].map(i => M.y[i]),
          customdata: IDX[k].map(i => O.clusters[M.cluster[i]]),
          marker: on && k ? Object.assign(dotStyle(k), {opacity: 0.45}) : {size: 2.5, color: k && r === 'all' ? dotStyle(k).color : css('--line'), opacity: 0.25},
          hovertemplate: `cluster %{customdata}<br>${reasonLabel(k)}<extra></extra>`}; });
      if (r !== 'all') { const k = kOf(r); traces.push(traces.splice(ORDER.indexOf(k), 1)[0]); }
      draw('ol-map', traces, {xaxis: blank, yaxis: Object.assign({scaleanchor: 'x'}, blank), margin: {l: 4, r: 4, t: 10, b: 4}});
      bullets('ol-map-note', ['The QC map (msTopoMAP). One dot = one singlet: every removed nucleus and a sample of the kept ones.',
        'Buttons: show all rules, or only the nuclei removed first by one rule (the rest in grey).' + (A ? ' "ambient flag" shows the flagged kept nuclei.' : '')]);
    },
    table: () => {
      bullets('ol-table-note', ['One row per QC cluster, in cluster order. Sort by a column with its header; reset restores cluster order.',
        'Median and limits per metric are for the cluster\'s singlets. Blank: no limit on that side.',
        '"removed: <rule>" counts each nucleus once, under the first rule it fails, so the counts add up to the removed total.',
        ...(A ? [`Ambient flag: "flagged" if the median ambient share of the kept nuclei is above ${A.max_median}. Blank: not flagged.`] : [])]);
      const name = m => RULE[m][0], head = ['cluster', 'singlets'];
      O.metrics.forEach(([m]) => { if (m === 'tscp_count' || m === AMB) return;
        head.push(`median ${name(m)}`, ...(['mread_count', 'gene_count'].includes(m) ? [`${name(m)} lower limit`] : []), `${name(m)} upper limit`); });
      head.push(...O.rules.map(r => `removed: ${name(r)}`), 'kept', ...(A ? ['median ambient share (kept)', 'ambient flag'] : []));
      table('ol-table', head, O.table, 'cluster');
    },
  });

  // --- TopOMetry: shared tab (topometry_tab.js) -------------------------------------------------------------------
  TopoTab.init(D.topometry && Object.assign({diverging: D.diverging, cluster_label: 'QC cluster'}, D.topometry));

  // --- Clusters ------------------------------------------------------------------------------------------------------
  const K = D.clusters, clMaps = $('cl-maps');
  Object.keys(K.colour_by).forEach(() => { const d = document.createElement('div'); d.style.height = '360px'; clMaps.append(d); });
  subtabs('clusters', {
    maps: () => {
      Object.entries(K.colour_by).forEach(([name, c], i) => map(clMaps.children[i], K.map, catColour(c), catText(c),
        {title: {text: name, font: {size: 12}, x: 0.02}}));
      bullets('cl-map-note', ['The QC map (msTopoMAP), one map per colouring. One dot = one nucleus (a sample).',
        'Plate and sublibrary should mix inside every cluster. A cluster of one plate or sublibrary is a batch effect, not a cell type.',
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
          (s => ({cmin: s.lo, cmax: s.hi, colorscale: s.colorscale}))(cscale(N.map(n => n[4]), 0, 1, D.diverging)), { line: {color: css('--muted'), width: 0.8}, colorbar: {title: 'stability', thickness: 8, len: 0.5}}),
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

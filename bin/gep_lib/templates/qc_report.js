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
  const OUT = '#e2001a';     // flagged / removed (draft colour; to match the outlier plots)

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
  function table(id, head, rows, order) {
    const host = $(id), t = document.createElement('table');
    const tr = cells => { const r = document.createElement('tr');
      cells.forEach((c, j) => { const td = document.createElement(cells === head ? 'th' : 'td'); td.textContent = c;
        if (typeof rows[0]?.[j] === 'number') td.className = 'num'; r.append(td); }); return r; };
    const th = document.createElement('thead'); th.append(tr(head));
    const tb = document.createElement('tbody'); rows.forEach(r => tb.append(tr(r.map(v => typeof v !== 'number' ? v
      : Number.isInteger(v) || Math.abs(v) >= 100 ? n0(v) : v.toLocaleString('en-GB', {maximumFractionDigits: 2})))));
    t.append(th, tb); host.replaceChildren(t);
    Report.tableTools(host, {name: host.dataset.name, order, data: () => [head, rows]});
  }
  const map = (el, xy, colour, text, extra) => draw(el, [{type: 'scattergl', mode: 'markers', x: xy.x, y: xy.y, text,
    hoverinfo: 'text', marker: Object.assign({size: 2.5, opacity: 0.8}, colour)}],
    Object.assign({xaxis: blank, yaxis: Object.assign({scaleanchor: 'x'}, blank), margin: {l: 4, r: 4, t: 28, b: 4}}, extra));
  const catColour = c => ({color: c.codes.map(k => k < 0 ? css('--line') : c.colours[k])});
  const catText = c => c.codes.map(k => c.categories[k] ?? 'missing');

  // --- Steps -------------------------------------------------------------------------------------------------------
  Report.onShow('steps', () => {
    const S = D.steps;
    draw('steps-funnel', [{type: 'funnel', y: S.map(s => s.step), x: S.map(s => s.n_out), texttemplate: '%{x:,} (%{percentInitial:.0%})',
      marker: {color: css('--accent')}, connector: {line: {color: css('--line')}},
      hovertemplate: '%{y}<br>%{x:,} nuclei<extra></extra>'}], {margin: {l: 140, r: 10, t: 10, b: 10}, yaxis: axis({})});
    bullets('steps-note', ['One row per step, in pipeline order. The bar shows the nuclei left after the step.',
      'The table gives what each step does, its settings, nuclei in and out, and the reads left.',
      D.steps_caveat]);
    table('steps-table', ['step', 'what it does', 'settings', 'nuclei in', 'nuclei out', 'removed', 'reads kept', 'median genes'],
      S.map(s => [s.step, s.what, s.settings, s.n_in ?? '', s.n_out, s.n_in ? s.n_in - s.n_out : '', s.reads, s.median_genes]),
      'pipeline order');
  });

  // --- CellBender ---------------------------------------------------------------------------------------------------
  Report.onShow('cellbender', () => {
    const B = D.cellbender;
    if (!B) { bullets('cellbender-note', ['No CellBender values in this run.']); return; }
    draw('cb-prob', B.by_plate.map((p, i) => ({type: 'bar', name: p.plate, x: B.edges.slice(0, -1), y: p.counts,
      marker: {color: B.colours[i]}, hovertemplate: `${p.plate}<br>probability %{x}<br>%{y:,} nuclei<extra></extra>`})),
      {barmode: 'stack', bargap: 0, showlegend: true, legend: {orientation: 'h', y: 1.12},
       xaxis: axis({title: 'CellBender cell probability'}), yaxis: axis({title: 'nuclei (log scale)', type: 'log'})});
    draw('cb-plate', [{type: 'bar', x: B.by_plate.map(p => p.plate), y: B.by_plate.map(p => p.n), marker: {color: B.colours},
      hovertemplate: '%{x}<br>%{y:,} nuclei called<extra></extra>'}], {xaxis: axis({}), yaxis: axis({title: 'nuclei called'})});
    bullets('cellbender-note', B.notes);
  });

  // --- Doublets -----------------------------------------------------------------------------------------------------
  const DB = D.doublets;
  const plateSel = $('db-plate');
  Object.keys(DB.by_well).forEach(p => plateSel.add(new Option(p, p)));
  plateSel.addEventListener('change', () => Report.redraw());
  Report.onShow('doublets', () => {
    if (DB.map) {
      map('db-map', DB.map, {color: DB.map.call.map(c => c ? OUT : css('--rule'))}, DB.map.call.map(c => c ? 'doublet' : 'singlet'),
        {title: {text: `Doublet calls: ${DB.well_caller.replace(/_calls$/, '')}`, font: {size: 13}, x: 0.02}});
      bullets('db-map-note', ['One dot = one nucleus (a sample of the nuclei). Red: called a doublet.',
        'Look for red patches: a region made mostly of doublets is a doublet cluster, not a cell type.']);
    }
    const W = DB.by_well[plateSel.value] || [];
    draw('db-wells', [{type: 'bar', x: W.map(w => w[0]), y: W.map(w => w[2]), customdata: W.map(w => w[1]),
      marker: {color: css('--accent')}, hovertemplate: 'well %{x}<br>%{y:.1f}% doublets of %{customdata:,} nuclei<extra></extra>'}],
      {xaxis: axis({title: 'first-round well (largest first)', tickfont: {size: 9}}), yaxis: axis({title: '% called doublets'})});
    bullets('db-wells-note', ['One bar = one first-round well. Doublets form only inside a well, because each well holds one sample.',
      'Wells are ordered by size. Larger wells are expected to hold more doublets.']);
    const head = ['plate', 'nuclei', ...DB.callers.map(c => `% doublets: ${c.replace(/_calls$/, '')}`)];
    table('db-table', head, DB.by_plate.map(p => [p.plate, p.n, ...DB.callers.map(c => p[c])]), 'plate');
    const A = DB.agree, short = c => c.replace(/_calls$/, '');
    bullets('db-agree', A ? [`Both callers: ${n0(A.both)} nuclei. Only ${short(A.a)}: ${n0(A.only_a)}. Only ${short(A.b)}: ${n0(A.only_b)}.`,
      `Jaccard index of the two doublet sets: ${(A.both / (A.both + A.only_a + A.only_b)).toFixed(2)}.`,
      `${short(DB.well_caller)} decides which nuclei the outlier step removes. The other caller is shown for comparison only.`] : ['One doublet caller in this run.']);
  });

  // --- Outliers ------------------------------------------------------------------------------------------------------
  // One strip plot per metric: dots coloured by the first rule that removes the nucleus, limits as lines, plate medians
  // as open symbols. The panel flows with the page (class "page"), so the plots are stacked at full width.
  const O = D.outliers;
  const RULE = {mread_count: ['reads', '#e2001a'], gene_count: ['genes', '#ea7600'], tscp_count: ['UMIs', '#8f993e'],
                pct_counts_mito: ['mito %', '#0097a9'], pct_rrna: ['rRNA %', '#9d5cb8']};
  const LOW = '#1f6fd1';                                  // lower limits
  const SYM = ['circle-open', 'square-open', 'diamond-open', 'triangle-up-open', 'x-thin-open', 'star-open'];
  const SYM_TEXT = ['○', '□', '◇', '△', '×', '☆'];
  const jitter = i => (((i * 2654435761) >>> 0) % 1000 / 1000 - 0.5) * 0.7;
  const plots = $('ol-plots');
  O.metrics.forEach(([m]) => { const d = document.createElement('div'); d.id = `ol-${m}`; d.style.height = '300px'; plots.append(d); });
  Report.onShow('outliers', () => {
    const P = O.points, T = O.totals, M = O.medians;
    bullets('ol-note', [`A singlet is removed if it fails any rule (limits per QC cluster). Kept: ${n0(T.kept)} of ` +
      `${n0(T.singlets)} singlets. The paper run kept ${n0(O.paper_kept)}.`, ...O.rule_rows]);
    bullets('ol-read', ['One plot per metric. One dot = one singlet. The x position is its QC cluster, spread at random ' +
      'inside the column.', `The plots show every removed nucleus and up to ${O.sample} kept nuclei per cluster.`,
      'Dot colour: the first rule that removes the nucleus, in the legend order. Grey: kept.',
      'Lines: the cluster\'s limits. Dark line: upper limit. Blue line: lower limit.',
      'Open symbols: the median of each plate in the cluster, from all of its singlets.']);
    $('ol-legend').innerHTML = O.rules.map(r => `<span><i style="background:${RULE[r][1]}"></i>${esc(RULE[r][0])} ` +
      `(${n0(T[r])})</span>`).join('') + `<span><i style="background:${css('--rule')}"></i>kept</span>` +
      (M ? ' · plate median: ' + M.groups.map((g, j) => `<span><b>${SYM_TEXT[j % 6]}</b>${esc(g)}</span>`).join('') : '');
    const reasonOf = k => k ? O.rules[k - 1] : null;
    const ticks = {tickvals: O.clusters.map((_, i) => i), ticktext: O.clusters};
    O.metrics.forEach(([m, label, log]) => {
      // kept first (bottom), then removed with the first rule on top
      const order = [0, ...O.rules.map((_, k) => O.rules.length - k)];
      const traces = order.map(k => {
        const idx = P.reason.flatMap((r, i) => r === k ? [i] : []);
        const r = reasonOf(k);
        return {type: 'scattergl', mode: 'markers', x: idx.map(i => P.cluster[i] + jitter(i)), y: idx.map(i => P[m][i]),
          customdata: idx.map(i => O.clusters[P.cluster[i]]),
          marker: {size: k ? 3.5 : 2.5, color: k ? RULE[r][1] : css('--rule'), opacity: k ? 0.9 : 0.6},
          hovertemplate: `cluster %{customdata}<br>${label} %{y:,}<br>${k ? 'removed: ' + RULE[r][0] : 'kept'}<extra></extra>`};
      });
      if (M) M.groups.forEach((g, j) => traces.push({type: 'scatter', mode: 'markers',
        x: O.clusters.map((_, i) => i + (j - (M.groups.length - 1) / 2) * 0.16), y: M.values[m].map(row => row[j]),
        customdata: O.clusters.map((c, i) => [c, M.n[i][j]]),
        marker: {symbol: SYM[j % 6], size: 8, color: css('--text'), line: {width: 1.5}},
        hovertemplate: `cluster %{customdata[0]}<br>plate ${g}: median ${label} %{y:,}<br>%{customdata[1]:,} singlets<extra></extra>`}));
      const shapes = [];
      O.thresholds[m].forEach(([lo, hi], i) => [[lo, LOW], [hi, css('--text')]].forEach(([v, colour]) => {
        if (v !== null && (!log || v > 0)) shapes.push({type: 'line', xref: 'x', yref: 'y', x0: i - 0.45, x1: i + 0.45,
          y0: v, y1: v, line: {color: colour, width: 1.5}}); }));
      draw(`ol-${m}`, traces, {shapes, title: {text: label, font: {size: 13}, x: 0.01},
        xaxis: axis(Object.assign({title: 'QC cluster', range: [-0.6, O.clusters.length - 0.4]}, ticks)),
        yaxis: axis({title: label, type: log ? 'log' : 'linear'}), margin: {l: 64, r: 10, t: 30, b: 44}});
    });
    bullets('ol-table-note', ['One row per QC cluster, in cluster order. Sort by a column with its header; reset restores cluster order.',
      'Median and limits per metric are for the cluster\'s singlets. Blank: no limit on that side.',
      '"removed: <rule>" counts each nucleus once, under the first rule it fails, so the counts add up to the removed total.']);
    const name = m => RULE[m][0];
    const head = ['cluster', 'singlets'];
    O.metrics.forEach(([m]) => { if (m === 'tscp_count') return;
      head.push(`median ${name(m)}`, ...(['mread_count', 'gene_count'].includes(m) ? [`${name(m)} lower limit`] : []),
        `${name(m)} upper limit`); });
    head.push(...O.rules.map(r => `removed: ${name(r)}`), 'kept');
    table('ol-table', head, O.table, 'cluster');
  });

  // --- TopOMetry -----------------------------------------------------------------------------------------------------
  const T = D.topometry;
  Report.onShow('topometry', () => {
    const E = T.evaluation, ix = name => E.header.indexOf(name);
    const reps = E.rows.map(r => r[ix('representation')]);
    draw('tp-eval', ['PF1', 'PJS', 'SP'].filter(s => ix(s) >= 0).map((s, j) => ({type: 'bar', orientation: 'h', name: s,
      y: reps, x: E.rows.map(r => r[ix(s)]), marker: {color: [css('--accent'), css('--muted'), css('--rule')][j]},
      hovertemplate: `%{y}<br>${s} %{x:.3f}<extra></extra>`})),
      {barmode: 'group', showlegend: true, legend: {orientation: 'h', y: 1.12}, yaxis: axis({autorange: 'reversed'}),
       xaxis: axis({title: 'score (higher = geometry kept better)'}), margin: {l: 150, r: 10, t: 30, b: 44}});
    bullets('tp-eval-note', ['One group of bars = one representation, best first by PF1.',
      'PF1, PJS and SP score how well the representation keeps the neighbourhoods of the full data. Higher is better.',
      `Basis used: ${T.basis}; map used: ${T.projection}.`]);
    if (T.local_id) {
      const L = T.local_id;
      draw('tp-id', [{type: 'bar', x: L.edges.slice(0, -1), y: L.counts, marker: {color: css('--accent')},
        hovertemplate: 'local dimension %{x}<br>%{y:,} nuclei<extra></extra>'}],
        {bargap: 0, xaxis: axis({title: 'local intrinsic dimension (per nucleus)'}), yaxis: axis({title: 'nuclei'})});
      bullets('tp-id-note', [`Median local dimension: ${L.median}. Axis cut at the 99th percentile (${L.p99}).`, `Global estimates: ${Object.entries(T.global_id).map(([k, v]) => `${k} ${v}`).join(', ')}.`,
        'TopOMetry uses the dimension to decide how many components the basis keeps.']);
    }
    const host = $('tp-maps');
    if (!host.childElementCount) T.maps.forEach(() => { const d = document.createElement('div'); d.style.height = '280px'; host.append(d); });
    T.maps.forEach((mp, i) => map(host.children[i], mp, catColour(T.colour), catText(T.colour),
      {title: {text: `${mp.name} · eccentricity ${T.eccentricity[mp.name]}`, font: {size: 12}, x: 0.02}}));
    bullets('tp-maps-note', ['One map per 2-D embedding, coloured by QC cluster. The same sample of nuclei in every map.',
      'Eccentricity: how stretched the whole map is (0 = round, near 1 = a long thin cloud). Very stretched maps squeeze clusters together.']);
  });

  // --- Clusters ------------------------------------------------------------------------------------------------------
  const K = D.clusters, colourSel = $('cl-colour'), viewSel = $('cl-view');
  Object.keys(K.colour_by).forEach(c => colourSel.add(new Option(c, c)));
  [colourSel, viewSel].forEach(s => s.addEventListener('change', () => Report.redraw()));
  Report.onShow('clusters', () => {
    const c = K.colour_by[colourSel.value];
    map('cl-map', K.map, catColour(c), catText(c));
    bullets('cl-map-note', [`One dot = one nucleus (a sample). Colour: ${colourSel.value}.`,
      'Plate and sublibrary should mix inside every cluster. A cluster of one plate or sublibrary is a batch effect, not a cell type.']);
    const R = K.resolutions, v = viewSel.value;
    if (v === 'sankey') {
      const offs = R.map((r, i) => R.slice(0, i).reduce((s, q) => s + K.categories[q].length, 0));
      const total = K.sizes[R[0]].reduce((a, b) => a + b, 0);
      const labels = R.flatMap(r => K.categories[r].map((c2, j) => K.sizes[r][j] >= 0.02 * total ? c2 : ''));
      const full = R.flatMap(r => K.categories[r].map((c2, j) => `${r.replace(/^.*res/, 'resolution ')}, cluster ${c2}: ${K.sizes[r][j].toLocaleString('en-GB')} nuclei`));
      const src = [], tgt = [], val = [];
      K.flows.forEach((F, i) => F.forEach(([a, b, n]) => { src.push(offs[i] + a); tgt.push(offs[i + 1] + b); val.push(n); }));
      draw('cl-across', [{type: 'sankey', arrangement: 'snap', node: {label: labels, customdata: full, hovertemplate: '%{customdata}<extra></extra>', pad: 4, thickness: 10,
        color: css('--accent'), line: {width: 0}}, link: {source: src, target: tgt, value: val, color: 'rgba(120,110,140,0.25)'}}],
        {margin: {l: 6, r: 6, t: 28, b: 10}, annotations: R.map((r, i) => ({text: r.replace(/^.*res/, 'res '), showarrow: false,
          xref: 'paper', yref: 'paper', x: i / (R.length - 1), y: 1.06, xanchor: i ? (i === R.length - 1 ? 'right' : 'center') : 'left', font: {size: 12}}))});
      bullets('cl-across-note', ['Columns = resolutions, low to high. A band = the nuclei that move from one cluster to the next. Labels: clusters with 2% or more of the nuclei.',
        'A cluster that stays one band across resolutions is stable. Many thin bands mean the split moves around.']);
    } else if (v === 'jaccard') {
      const rows = R.slice(0, -1).flatMap((r, i) => K.categories[r].map((c2, j) => ({r: R[i + 1], label: `${r.replace(/^.*res/, 'res ')} · ${c2}`, v: K.best[i][j]})));
      draw('cl-across', [{type: 'heatmap', z: R.slice(0, -1).map((r, i) => K.best[i].concat(Array(Math.max(...K.best.map(b => b.length)) - K.best[i].length).fill(null))),
        y: R.slice(0, -1).map(r => r.replace(/^.*res/, 'res ')), colorscale: [[0, css('--panel')], [1, css('--accent')]], zmin: 0, zmax: 1,
        hovertemplate: '%{y}, cluster %{x}<br>best Jaccard with the next resolution %{z:.2f}<extra></extra>', colorbar: {title: 'Jaccard', thickness: 10}}],
        {xaxis: axis({title: 'cluster (at that resolution)'}), yaxis: axis({autorange: 'reversed'})});
      bullets('cl-across-note', ['One row = one resolution; one cell = one of its clusters.',
        'Colour = the best Jaccard index between the cluster and any cluster at the next resolution. 1: it carries over unchanged. Low: it splits or mixes.',
        `${rows.filter(x => x.v >= 0.75).length} of ${rows.length} clusters carry over with Jaccard ≥ 0.75.`]);
    } else {
      draw('cl-across', [], {xaxis: blank, yaxis: blank, annotations: [{text: 'Count-split checks: not run on the QC clusters in this draft.',
        showarrow: false, xref: 'paper', yref: 'paper', x: 0.5, y: 0.5, font: {color: css('--muted')}}]});
      bullets('cl-across-note', ['The cluster checks (seeds + count split + edgeR) run in the clusters stage of v2.',
        'They test whether neighbouring clusters differ on held-out counts. The cNMF report shows them for the mature clusters.']);
    }
  });

  Report.start();
})().catch(Report.fail);

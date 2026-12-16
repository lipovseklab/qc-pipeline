// The tabs of the programmes report and of the clusters report (no D.all: no programme tabs).
// All numbers come from the JSON in #report-data (reports/programmes_page.py, reports/clusters_page.py).
(async () => {
  await Report.library('plotly-gz');
  const D = JSON.parse(await Report.unpack('report-data'));
  const C = D.cells, CC = D.cluster_checks, P = D.programmes;
  const {$, css, esc, bullets, divAt} = Report.ui;
  const ramp = kind => D.ramps[Report.theme()][kind].map((c, i, all) => [i / (all.length - 1), c]);
  const fmt = v => v === null || v === undefined ? 'missing' : Number(v).toPrecision(3);
  const fmtp = v => v === null || v === undefined ? '' : (v < 1e-3 ? Number(v).toExponential(1) : Number(v).toPrecision(2));
  const rawOf = Object.fromEntries(Object.entries(D.cluster_clean || {}).map(([raw, c]) => [c, raw]));   // cleaned -> raw
  const name = c => (D.cluster_names && (D.cluster_names[c] ?? D.cluster_names[rawOf[c]])) || c;
  const clean = c => (D.cluster_clean && D.cluster_clean[c]) ?? c;
  // empty a table host and drop its tool row (whose downloads would still hold the old rows)
  const clearTable = host => { const bar = host.previousElementSibling;
    if (bar && bar.classList.contains('table-tools')) bar.remove(); host.replaceChildren(); };
  const fileName = s => String(s).replace(/[^A-Za-z0-9._-]+/g, '_').replace(/^_+|_+$/g, '');

  // this report: slightly smaller margins; legend entries do not hide traces on click
  const axis = Report.ui.axis;
  const draw = (id, traces, extra) => Report.ui.draw(id, traces, Object.assign({margin: {l: 50, r: 10, t: 28, b: 40}}, extra),
    page => Object.assign(page, {legend: Object.assign({itemclick: false, itemdoubleclick: false}, page.legend)}));
  const empty = (id, text) => draw(id, [], {annotations: [{text, showarrow: false, xref: 'paper', yref: 'paper', x: 0.5, y: 0.5,
    font: {color: css('--muted')}}], xaxis: {visible: false}, yaxis: {visible: false}});

  // --- sortable tables -------------------------------------------------------------------------------------------
  // columns: [{label, type: 'num' | 'text' | 'gene', fmt, cls(row) -> class}]; rows: arrays in column order
  function table(host, columns, rows, opts = {}) {
    host = typeof host === 'string' ? $(host) : host;
    let sortCol = opts.sort === undefined ? null : opts.sort, desc = opts.desc !== false, shown = [];
    const start = [sortCol, desc];
    const t = document.createElement('table');
    const head = t.createTHead().insertRow();
    const body = t.createTBody();
    columns.forEach((c, j) => {
      const th = document.createElement('th');
      th.textContent = c.label;
      th.className = 'sortable';
      if (c.title) th.title = c.title;
      th.addEventListener('click', () => { if (sortCol === j) desc = !desc; else { sortCol = j; desc = c.type === 'num'; } fill(); });
      head.append(th);
    });
    function key(v) { return v === null || v === undefined ? -Infinity : v; }
    function fill() {
      [...head.children].forEach((th, j) => th.className = 'sortable' + (j === sortCol ? (desc ? ' sorted-desc' : ' sorted-asc') : ''));
      const order = rows.map((r, i) => i);
      if (sortCol !== null) {
        const c = columns[sortCol];
        order.sort((a, b) => {
          const x = rows[a][sortCol], y = rows[b][sortCol];
          const s = c.type === 'num' ? key(x) - key(y) : String(x).localeCompare(String(y), undefined, {numeric: true});
          return desc ? -s : s;
        });
      }
      shown = order;
      body.replaceChildren();
      order.forEach(i => {
        const tr = body.insertRow();
        const row = rows[i];
        if (opts.onClick) { tr.className = 'clickable'; tr.addEventListener('click', () => opts.onClick(row, i, tr)); }
        if (opts.selected && opts.selected(row)) tr.classList.add('selected');
        columns.forEach((c, j) => {
          const td = tr.insertCell();
          const v = row[j];
          td.textContent = c.fmt ? c.fmt(v) : (v === null || v === undefined ? '' : v);
          if (c.clip) { td.title = c.clip === true ? td.textContent : c.clip(v, row); }
          td.className = (c.type === 'num' ? 'num' : c.type === 'gene' ? 'gene' : '') + (c.clip ? ' clip' : '') + (c.cls ? ' ' + (c.cls(v, row) || '') : '');
        });
      });
    }
    fill();
    host.replaceChildren(t);
    const c0 = start[0] === null ? null : columns[start[0]];
    const orderText = opts.order || (c0 === null ? 'as listed' : `${c0.label}, ` + (c0.type === 'num'
      ? (start[1] ? 'highest first' : 'lowest first') : (start[1] ? 'Z to A' : 'A to Z')));
    const plain = v => v === null || v === undefined || v === -Infinity || v === Infinity ? '' : v;
    Report.tableTools(host, {name: fileName(opts.name || host.id || 'table'), order: orderText,
      reset: () => { [sortCol, desc] = start; fill(); },
      data: () => [columns.map(c => c.label), shown.map(i => rows[i].map(plain))]});
    return {refresh: fill};
  }

  // --- maps ------------------------------------------------------------------------------------------------------
  // every cell's hover lists the projection columns (e.g. age, cluster, cell type); the plotted column is added last
  const valueText = (col, i) => {
    const c = C.columns[col];
    if (!c) return '';
    if (c.type === 'num') return fmt(c.values[i]);
    return c.codes[i] < 0 ? 'missing' : c.categories[c.codes[i]];
  };
  const base = C.x.map((_, i) => D.projection_columns.map(col => `${esc(col)}: ${esc(valueText(col, i))}`).join('<br>'));
  const withValue = (i, label, value) => D.projection_columns.includes(label) ? base[i] : `${base[i]}<br><b>${esc(label)}: ${esc(value)}</b>`;
  const drawOrder = {explore: 'value', gep: 'value'};

  function embeddingAxes() {
    const blank = {showgrid: false, zeroline: false, showticklabels: false, ticks: '', showline: false};
    return {xaxis: Object.assign({title: {text: `${C.axis} 1`, font: {size: 10, color: css('--muted')}}}, blank),
            yaxis: Object.assign({title: {text: `${C.axis} 2`, font: {size: 10, color: css('--muted')}}, scaleanchor: 'x'}, blank)};
  }
  const pointSize = el => Math.max(2, Math.min(6, Math.sqrt(el.clientWidth * el.clientHeight / C.x.length) * 0.9));

  // continuous values: 'value' order draws low first (high values on top), 'random' keeps the (random) cell order.
  // `limit` ends the colour scale (genes: reports.summaries.colour_limit over every cell); higher values get the top colour.
  function numericTrace(x, y, values, el, label, limit, order = 'value', hover) {
    let idx = values.map((v, i) => i).filter(i => values[i] !== null && x[i] !== null && y[i] !== null);
    const sorted = [...idx].sort((a, b) => values[a] - values[b]);
    if (order === 'value') idx = sorted;
    const highest = (sorted.length && values[sorted[sorted.length - 1]]) || 1;
    const top = limit === undefined || limit === null ? highest : limit;
    const bar = {thickness: 8, len: 0.6, outlinewidth: 0, tickfont: {size: 10}};
    if (top < highest) Object.assign(bar, {tickvals: [0, top], ticktext: ['0', `≥${fmt(top)}`]});
    return [missingTrace(x, y, values, el), {type: 'scattergl', mode: 'markers', x: idx.map(i => x[i]), y: idx.map(i => y[i]),
      text: idx.map(i => hover ? hover(i) : withValue(i, label, fmt(values[i]))), hoverinfo: 'text',
      marker: {size: pointSize(el), color: idx.map(i => values[i]), colorscale: ramp('embedding'),
               cmin: sorted.length ? Math.min(0, values[sorted[0]]) : 0, cmax: top, colorbar: bar}}];
  }
  function missingTrace(x, y, values, el, size) {
    const gone = values.map((v, i) => i).filter(i => values[i] === null);
    return {type: 'scattergl', mode: 'markers', x: gone.map(i => x[i]), y: gone.map(i => y[i]), text: gone.map(i => base[i]),
            hoverinfo: 'text', marker: {size: size || pointSize(el), color: D.missing[Report.theme()]}};
  }
  // categories: one trace in the (random) cell order, so no category hides another; the legend uses empty traces
  function categoryTraces(x, y, column, el, label, hover) {
    const colour = column.codes.map(c => c < 0 ? D.missing[Report.theme()] : column.colours[c]);
    const text = column.codes.map((c, i) => hover ? hover(i) : withValue(i, label, c < 0 ? 'missing' : column.categories[c]));
    const cells = {type: 'scattergl', mode: 'markers', x, y, text, hoverinfo: 'text', showlegend: false,
                   marker: {size: pointSize(el), color: colour}};
    return [cells, ...column.categories.map((cat, i) => ({type: 'scatter', mode: 'markers', x: [null], y: [null],
      name: cat, marker: {color: column.colours[i], size: 8}, hoverinfo: 'skip'}))];
  }
  function map(el, col, title, legend, order = 'value') {
    const column = C.columns[col];
    const t = {text: title, font: {size: 13}, x: 0.01, xanchor: 'left'};
    if (column.type === 'num') {
      draw(el, numericTrace(C.x, C.y, column.values, el, col, null, order), Object.assign({title: t}, embeddingAxes()));
    } else {
      draw(el, categoryTraces(C.x, C.y, column, el, col), Object.assign({title: t,
        showlegend: legend && column.categories.length <= 60,
        legend: {orientation: 'h', y: -0.06, font: {size: 10.5}, itemsizing: 'constant'}}, embeddingAxes()));
    }
  }
  document.querySelectorAll('.order-toggle').forEach(host => Report.segmented(host, v => {
    drawOrder[host.dataset.scope] = v;
    if (host.dataset.scope === 'explore') drawExplore(); else if (typeof drawGep === 'function') drawGep();
  }));

  // --- sub-tabs --------------------------------------------------------------------------------------------------
  const sub = {};
  const subtabs = (tab, drawers) => Report.ui.subtabs(tab, drawers, sub);

  // --- Projection ------------------------------------------------------------------------------------------------
  Report.onShow('projection', () => {
    const host = $('projection-maps');
    if (!host.children.length) D.projection_columns.forEach(() => {
      const el = document.createElement('div'); el.className = 'plot card-plot'; host.append(el);
    });
    D.projection_columns.forEach((col, i) => map(host.children[i], col, col, true));
  });

  // --- Explore obs -----------------------------------------------------------------------------------------------
  const options = Object.entries(C.columns).map(([n, c]) => ({value: n, label: n, group: c.group}));
  const numeric = options.filter(o => C.columns[o.value].type === 'num');
  const explore = {view: 'embedding', colour: D.cluster_column in C.columns ? D.cluster_column : options[0].value,
                   x: numeric[0] && numeric[0].value, y: numeric[1] ? numeric[1].value : numeric[0] && numeric[0].value};
  function drawExplore() {
    const el = $('explore-plot');
    $('explore-note').textContent = D.subsampled ? `${C.x.length.toLocaleString()} cells shown (subsample)` :
      `${C.x.length.toLocaleString()} cells`;
    document.querySelectorAll('.scatter-only').forEach(e => { e.hidden = explore.view !== 'scatter'; });
    if (explore.view === 'embedding') { map(el, explore.colour, explore.colour, true, drawOrder.explore); return; }
    if (!explore.x) return;
    const x = C.columns[explore.x].values, y = C.columns[explore.y].values, column = C.columns[explore.colour];
    const extra = i => [explore.x, explore.y, explore.colour].filter((c, k, all) => all.indexOf(c) === k && !D.projection_columns.includes(c))
      .map(c => `<b>${esc(c)}: ${esc(valueText(c, i))}</b>`).join('<br>');
    const hover = i => `${base[i]}<br>${extra(i)}`;
    let traces;
    if (column.type === 'num') {
      traces = numericTrace(x, y, column.values, el, explore.colour, null, drawOrder.explore, hover);
      traces.forEach(t => { t.marker.size = 4; });
    } else {
      traces = categoryTraces(x, y, column, el, explore.colour, hover);
      traces[0].marker.size = 4;
    }
    draw(el, traces, {showlegend: column.type === 'cat' && column.categories.length <= 60,
      xaxis: axis({title: {text: explore.x}}), yaxis: axis({title: {text: explore.y}})});
  }
  Report.picker($('pick-colour'), options, explore.colour, v => { explore.colour = v; drawExplore(); });
  Report.picker($('pick-x'), numeric, explore.x, v => { explore.x = v; drawExplore(); });
  Report.picker($('pick-y'), numeric, explore.y, v => { explore.y = v; drawExplore(); });
  Report.segmented($('explore-view'), v => { explore.view = v; drawExplore(); });
  Report.onShow('explore', drawExplore);

  // --- dot plots (edgeR log CPM, % detected) ---------------------------------------------------------------------
  // rows: clusters; cols: [{gene, block}]; colour: log CPM scaled to the gene's range over the rows shown
  function dotPlot(el, rows, cols, opts = {}) {
    const dot = CC.dot;
    const gi = dot ? Object.fromEntries(dot.genes.map((g, i) => [g, i])) : {};
    cols = cols.filter(c => c.gene in gi);
    if (!dot || !cols.length) { empty(el, 'no genes'); return; }
    const xs = [];
    let off = 0;
    cols.forEach((c, j) => { if (j && c.block !== cols[j - 1].block) off += 0.8; xs.push(j + off); });
    const width = Math.max(el.parentElement.clientWidth - 30, (xs[xs.length - 1] + 1) * 15 + 200);
    el.style.width = `${width}px`;
    el.style.height = `${rows.length * 24 + (opts.top || 40) + 110}px`;
    const x = [], y = [], size = [], colour = [], text = [];
    cols.forEach((c, j) => {
      const vals = rows.map(r => dot.logcpm[r][gi[c.gene]]).filter(v => v !== null);
      const lo = Math.min(...vals), hi = Math.max(...vals);
      rows.forEach((r, i) => {
        const v = dot.logcpm[r][gi[c.gene]], p = dot.pct[r][gi[c.gene]];
        x.push(xs[j]); y.push(i); size.push(p || 0); colour.push(v === null || hi === lo ? 0 : (v - lo) / (hi - lo));
        text.push(`${esc(c.gene)} · ${esc(name(r))}<br>log CPM ${fmt(v)}<br>${fmt(p)}% of cells detect it`);
      });
    });
    const biggest = Math.min(15, (width - 200) / (xs[xs.length - 1] + 1) * 1.05);
    const annotations = [];
    if (opts.blockLabels) {
      let start = 0;
      cols.forEach((c, j) => {
        if (j === cols.length - 1 || cols[j + 1].block !== c.block) {
          annotations.push({x: (xs[start] + xs[j]) / 2, y: 1, yref: 'paper', yanchor: 'bottom', text: opts.blockLabels(c.block),
            showarrow: false, font: {size: 11, color: css('--muted')}});
          start = j + 1;
        }
      });
    }
    draw(el, [{type: 'scatter', mode: 'markers', x, y, text, hoverinfo: 'text', showlegend: false, marker: {size, sizemode: 'area',
      sizeref: 2 * 100 / (biggest * biggest), sizemin: 0, opacity: 1, color: colour, cmin: 0, cmax: 1,
      colorscale: ramp('embedding'), line: {width: 0}, colorbar: {thickness: 8, lenmode: 'pixels', len: 90, y: 1, yanchor: 'top', outlinewidth: 0, x: 1.02,
      title: {text: 'log CPM<br>(gene range)', font: {size: 10}}, tickvals: [0, 1], ticktext: ['low', 'high']}}},
      ...[25, 50, 100].map(p => ({type: 'scatter', mode: 'markers', x: [null], y: [null], name: `${p}%`, hoverinfo: 'skip',
        marker: {size: biggest * Math.sqrt(p / 100), color: css('--muted')}}))],
      {showlegend: true, legend: {x: 1.1, y: 1, yanchor: 'top', itemsizing: 'trace', title: {text: '% detected', font: {size: 10}}},
       margin: {l: 10, r: 200, t: opts.top || 10, b: 90}, annotations,
       xaxis: axis({tickvals: xs, ticktext: cols.map(c => esc(c.gene)), tickangle: -90, tickfont: {size: 11.5}, ticks: '',
         showline: false, range: [-0.8, xs[xs.length - 1] + 0.8]}),
       yaxis: axis({autorange: 'reversed', tickvals: rows.map((r, i) => i), ticktext: rows.map(r => esc(name(r))), ticks: '',
         showline: false})});
  }

  // --- Clusters --------------------------------------------------------------------------------------------------
  const dge = {cluster: null, contrast: 'all'};
  function drawFinal() {
    if (!CC) return;
    if (CC.ari) {
      const A0 = CC.ari, med = CC.meta && CC.meta['medoid split'];
      const means = A0.z.map((r, i) => { const v = r.filter((x, j) => j !== i && x !== null); return v.length ? v.reduce((a, b) => a + b, 0) / v.length : null; });
      const A = {splits: A0.splits, z: A0.z.map((r, i) => r.map((v, j) => i === j ? means[i] : v))};
      const lab = A.splits.map(s => String(s) === String(med) ? `<b>${s}</b>` : s);
      const vals = A.z.flat().filter(v => v !== null);
      const shapes = med === undefined ? [] : [A.splits.indexOf(String(med))].filter(k => k >= 0).flatMap(k => [
        {type: 'rect', x0: -0.5, x1: A.splits.length - 0.5, y0: k - 0.5, y1: k + 0.5, line: {color: css('--accent'), width: 1.5}},
        {type: 'rect', y0: -0.5, y1: A.splits.length - 0.5, x0: k - 0.5, x1: k + 0.5, line: {color: css('--accent'), width: 1.5}}]);
      draw('ari-plot', [{type: 'heatmap', z: A.z, x: A.splits.map((s, i) => i), y: A.splits.map((s, i) => i), colorscale: ramp('heatmap'),
        zmin: Math.min(...vals), zmax: Math.max(...vals), hoverongaps: false, xgap: 1, ygap: 1,
        text: A.z.map((r, i) => r.map((v, j) => i === j ? `split ${A.splits[i]}: mean ARI with the other splits ${fmt(v)}`
          : `splits ${A.splits[i]} and ${A.splits[j]}<br>ARI ${fmt(v)}`)), hoverinfo: 'text',
        colorbar: {thickness: 8, len: 0.6, outlinewidth: 0, title: {text: 'ARI', font: {size: 10}}}}],
        {shapes, margin: {l: 50, r: 10, t: 10, b: 50},
         xaxis: axis({tickvals: A.splits.map((s, i) => i), ticktext: lab, title: {text: 'split'}, ticks: '', showline: false}),
         yaxis: axis({tickvals: A.splits.map((s, i) => i), ticktext: lab, title: {text: 'split'}, autorange: 'reversed', ticks: '',
           showline: false, scaleanchor: 'x'}),
         annotations: A.z.flatMap((r, i) => r.map((v, j) => v === null ? null : {x: j, y: i, text: i === j ? `<b>${v.toFixed(2)}</b>` : v.toFixed(2), showarrow: false,
           font: {size: 9, color: v > (Math.min(...vals) + Math.max(...vals)) / 2 ? '#fff' : css('--text')}})).filter(Boolean)});
    }
    if (D.cluster_column in C.columns) map($('clusters-map'), D.cluster_column, '', true);
  }
  function drawProcess() {
    if (!CC) return;
    if (CC.resolutions && $('resolution-table')) {
      const start = CC.meta['start resolution'];
      // the columns come with the payload (reports/clusters_tables.py RESOLUTION_COLUMNS)
      table('resolution-table', [{label: 'resolution', type: 'num', cls: v => v === start ? 'strong' : ''},
        ...CC.resolution_columns.map(c => ({label: c.label, type: 'num', ...(c.title ? {title: c.title} : {})}))],
        CC.resolutions, {sort: 0, desc: false, name: 'start_resolution'});
    }
    if (CC.lineage && $('lineage-table')) {
      const rule = v => v === 'kept' ? 'kept' : v.replace('merged into ', '→ ');
      const rows = CC.lineage.map(([s, n, mid, found, jac, kept, fin]) => [`${s} → ${mid} → ${fin}`, Number(s), n,
        mid === s ? 'kept' : `→ ${mid}`, found, jac, rule(kept), Number(fin), name(fin)]);
      table('lineage-table', [{label: 'path', type: 'text'}, {label: 'starting cluster', type: 'num'}, {label: 'nuclei', type: 'num'},
        {label: 'merge rule', type: 'text', cls: v => v === 'kept' ? 'weak' : 'strong'},
        {label: `found in (of ${CC.meta.splits || '?'} splits)`, type: 'num', title: 'of the cluster after the merge rule'},
        {label: 'median best Jaccard', type: 'num', fmt: v => v === null ? '' : v.toFixed(2), title: 'of the cluster after the merge rule'},
        {label: 'cluster selection', type: 'text', cls: v => v === 'kept' ? 'weak' : 'strong'}, {label: 'final cluster', type: 'num'},
        {label: 'final cluster name', type: 'text'}], rows, {sort: 7, desc: false, name: 'split_process'});
    }
  }
  // nucleus-level tests take an equal share of each other cluster's nuclei; with replicates the contrast is the mean of the clusters
  const restLabel = CC && CC.meta.test === CC.labels.nucleus ? `the other clusters' nuclei (above ${CC.meta['max nuclei']}, an equal share of each)` : 'the mean of the rest';
  function pairIndex(a, b) {   // null when the pair was not tested
    const i = CC.de.pairs.findIndex(p => (p[0] === a && p[1] === b) || (p[0] === b && p[1] === a));
    return i < 0 ? null : i;
  }
  const testNote = test => CC && ({[CC.labels.paired]: `${test} (${CC.meta.replicate || 'replicate'} in the model)`,
    [CC.labels.across]: `${test}: fewer than ${CC.meta['min replicates']} shared; a difference can be a replicate difference`,
    [CC.labels.nucleus]: `${test}: one sample = one nucleus (no replicate column)`})[test] || test;
  function drawDot() {
    if (!CC || !CC.de) return;
    // unique markers: every cluster, its first unique genes
    const ucols = CC.clusters.flatMap(k => (CC.unique[k] || []).map(g => ({gene: g, block: k})));
    dotPlot($('unique-dot'), CC.clusters, ucols, {});
  }
  function drawContrasts() {
    if (!CC || !CC.de) return;
    const c = dge.cluster;
    const near = CC.closest[c] || [];
    // closest clusters
    $('near-title').textContent = `Closest clusters to ${name(c)}`;
    const ncols = near.flatMap(([o]) => {
      const [up, down] = CC.near_genes[`${c}|${o}`] || [[], []];
      return [...up.map(g => ({gene: g, block: `${o}|up`})), ...down.map(g => ({gene: g, block: `${o}|down`}))];
    });
    dotPlot($('near-dot'), [c, ...near.map(n => n[0])], ncols, {top: 34, blockLabels: b => {
      const [o, side] = b.split('|');
      return `vs ${o}: ${side === 'up' ? 'higher' : 'lower'} in ${c}`;
    }});
    const geneCols = [{label: 'contrast', type: 'text'}, {label: 'gene', type: 'gene'},
      {label: 'log₂FC', type: 'num', fmt: v => fmt(v)}, {label: 'log CPM', type: 'num', fmt: v => fmt(v)},
      {label: 'FDR', type: 'num', fmt: fmtp}];
    const goCols = [{label: 'contrast', type: 'text'}, {label: 'GO set', type: 'text'}, {label: 'genes', type: 'num'},
      {label: 'direction', type: 'text'}, {label: 'FDR', type: 'num', fmt: fmtp}];
    const side = (dir, up) => up === (dir === 'Up') ? `higher in ${c}` : `lower in ${c}`;
    if (dge.contrast === 'rest') {          // this cluster against the rest (mean of the clusters, or an equal share of nuclei from each)
      const rows = (CC.de.rest || []).filter(r => r[0] === c).map(([, gi, lfc, lcpm, fdr]) => [`${c} vs rest`, CC.de.genes[gi], lfc, lcpm, fdr]);
      $('de-title').textContent = `Genes: ${c} against ${restLabel.replace('the rest', 'the other clusters')}`;
      bullets('de-note', [`${((CC.de.rest_total || {})[c] || 0).toLocaleString()} genes beyond ${CC.fold}-fold (glmTreat, FDR < ${CC.fdr}).`,
        `The table lists the ${rows.length.toLocaleString()} strongest: up to ${CC.limits.de} per direction.`, `log₂FC above 0: higher in ${c}.`]);
      table('de-table', geneCols, rows, {sort: 2, name: `genes_${c}_rest`});
      if (CC.camera_rest) {
        const crow = CC.camera_rest.filter(r => r[0] === c).map(([, set, n, dir, fdr]) => [`${c} vs rest`, set, n, side(dir, true), fdr]);
        bullets('camera-note', [`${crow.length.toLocaleString()} GO sets at FDR < ${CC.fdr}.`, `Up to ${CC.limits.camera} per direction.`]);
        table('camera-table', goCols, crow, {sort: 4, desc: false, name: `go_${c}_rest`});
      }
      return;
    }
    // gene table: this cluster against one or all others, log FC oriented as this cluster vs the other
    const wanted = dge.contrast === 'all' ? null : pairIndex(c, dge.contrast);
    if (dge.contrast !== 'all' && wanted === null) { dge.contrast = 'all'; }
    const rows = [];
    CC.de.rows.forEach(([pi, gi, lfc, lcpm, fdr]) => {
      const [a, b] = CC.de.pairs[pi];
      if (a !== c && b !== c) return;
      if (wanted !== null && pi !== wanted) return;
      const o = a === c ? b : a, s = a === c ? 1 : -1;
      rows.push([`${c} vs ${o}`, CC.de.genes[gi], lfc === null ? null : s * lfc, lcpm, fdr]);
    });
    const pairs = CC.de.pairs.filter(p => (p[0] === c || p[1] === c) && (wanted === null || CC.de.pairs.indexOf(p) === wanted));
    const tot = pairs.reduce((s, p) => s + p[2], 0);
    const tests = [...new Set(pairs.map(p => p[4]))];
    // the clusters this one shares no replicate with: not tested (named under 'every other cluster' only)
    const untested = dge.contrast === 'all' ? (CC.not_tested || {})[c] || [] : [];
    $('de-title').textContent = dge.contrast === 'all' ? `Genes: ${c} against every other cluster` : `Genes: ${c} vs ${dge.contrast}`;
    bullets('de-note', [`${tot.toLocaleString()} gene × contrast results beyond ${CC.fold}-fold (glmTreat, FDR < ${CC.fdr}).`,
      `The table lists the ${rows.length.toLocaleString()} strongest: up to ${CC.limits.de} per direction and contrast.`,
      `log₂FC above 0: higher in ${c}.`, ...tests.map(t => `Test: ${testNote(t)}.`),
      ...(untested.length ? [`Not tested against ${untested.map(name).join(', ')}: ${CC.labels.none}. The clusters have no ${CC.meta.replicate || 'replicate'} in common, so a difference could only be estimated through other clusters.`] : [])]);
    table('de-table', geneCols, rows, {sort: 2, name: `genes_${c}_${dge.contrast}`});
    if (CC.camera) {
      const crow = CC.camera.filter(r => { const [a, b] = CC.de.pairs[r[0]]; return (a === c || b === c) && (wanted === null || r[0] === wanted); })
        .map(([pi, set, n, dir, fdr]) => {
          const [a, b] = CC.de.pairs[pi]; const o = a === c ? b : a;
          return [`${c} vs ${o}`, set, n, side(dir, a === c), fdr];
        });
      bullets('camera-note', [`${crow.length.toLocaleString()} GO sets at FDR < ${CC.fdr}.`, `Up to ${CC.limits.camera} per direction and contrast.`]);
      table('camera-table', goCols, crow, {sort: 4, desc: false, name: `go_${c}_${dge.contrast}`});
    }
  }
  if (CC && CC.de) {
    dge.cluster = CC.clusters[0];
    const contrastPicker = () => Report.picker($('pick-dge-contrast'), [{value: 'all', label: 'every other cluster'},
      ...(CC.de.rest ? [{value: 'rest', label: restLabel}] : []),
      ...CC.clusters.filter(o => o !== dge.cluster && pairIndex(dge.cluster, o) !== null).map(o => {
        const p = CC.de.pairs[pairIndex(dge.cluster, o)];
        const flag = p[4] === CC.labels.across ? `, ${CC.labels.across}` : '';
        return {value: o, label: `vs ${name(o)} (${p[2].toLocaleString()} genes${flag})`, n: p[2]};
      }).sort((a, b) => a.n - b.n)], 'all', v => { dge.contrast = v; drawContrasts(); });
    Report.picker($('pick-dge-cluster'), CC.clusters.map(k => ({value: k, label: name(k)})), dge.cluster,
      v => { dge.cluster = v; dge.contrast = 'all'; contrastPicker(); drawContrasts(); });
    contrastPicker();
    $('clusters-note').textContent = `${CC.clusters.length} clusters (${D.cluster_column}).`;
  }
  subtabs('clusters', {splits: drawFinal, process: drawProcess, dot: drawDot, contrasts: drawContrasts});

  document.querySelectorAll('.overview-table').forEach(host => {
    const src = host.querySelector('table');
    const head = [...src.querySelectorAll('thead th')].map(th => th.textContent);
    const body = [...src.querySelectorAll('tbody tr')].map(tr => [...tr.children].map(td => td.textContent));
    // numeric only when every cell is a plain number as written (no leading zeros, no exponents): labels stay text
    const plainNum = v => /^-?(0|[1-9]\d*)(\.\d+)?$/.test(v) && String(Number(v)) === v;   // '1.0' stays text
    const isNum = head.map((h, j) => body.every(r => r[j] === '' || plainNum(r[j])));
    table(host, head.map((h, j) => ({label: h, type: isNum[j] ? 'num' : 'text'})),
      body.map(r => r.map((v, j) => isNum[j] && v !== '' ? Number(v) : v)), {name: host.dataset.name});
  });

  TopoTab.init(D.topometry);     // shared tab (topometry_tab.js); no-op without TopOMetry scores

  if (!D.all) { Report.start(); return; }     // the clusters report: no programme tabs

  // --- Programmes: shared GEP choice -----------------------------------------------------------------------------
  let gep = D.all[0];
  const gepPicker = Report.picker($('pick-gep'), D.all.map(g => ({value: g, label: `GEP ${g}`})), gep, v => { setGep(v); });
  function setGep(g) { gep = g; gepPicker.set(g); (progDrawers[sub.programmes] || (() => {}))(); }
  const row = g => (P && P.rows[g]) || {};
  const gepCol = g => `${D.gep_prefix || 'GEP'}_${g}`;        // the obs column of a GEP's usage (scope-aware)
  const ORDER = D.order || '';                                  // the order column (e.g. age); '' = none
  const usingNames = g => (row(g).using || []).map(name).join('; ');

  // overview table + knee plot
  let summaryTable = null;
  function drawSummary() {
    if (!summaryTable) {
      const cols = [{label: 'GEP', type: 'num'}], get = [g => Number(g)];
      const anyRel = D.all.some(g => row(g).reliability);
      if (anyRel) {
        const keys = Object.keys(row(D.all.find(g => row(g).reliability)).reliability);
        keys.forEach(k => { cols.push({label: k, type: 'num', fmt: v => v === null ? '' : v.toFixed(2),
          cls: v => v !== null && v < (k === 'reproducibility' ? 0.5 : 0.7) ? 'weak' : ''}); get.push(g => (row(g).reliability || {})[k] ?? null); });
      }
      if (D.all.some(g => row(g).eta2 !== undefined)) { cols.push({label: 'η²', type: 'num', fmt: v => v === null ? '' : v.toFixed(2)}); get.push(g => row(g).eta2 ?? null); }
      cols.push({label: 'active', type: 'num'}, {label: 'active clusters', type: 'text', clip: (v, r) => usingNames(r[0])});
      get.push(g => (row(g).using || []).length, g => (row(g).using || []).join(', '));
      cols.push({label: 'marker genes', type: 'num', title: 'pass the across-cluster rule'}); get.push(g => row(g).markers ?? null);
      if (D.all.some(g => row(g).programme !== undefined)) {
        cols.push({label: 'programme genes', type: 'num', title: `number of genes with within-cluster ρ > ${P.cut}`}, {label: 'genes against', type: 'num', title: `number of genes with within-cluster ρ < −${P.cut}`});
        get.push(g => row(g).programme ?? null, g => row(g).against ?? null);
      }
      cols.push({label: 'top GO, within cluster', type: 'text', clip: true}, {label: 'top GO, by score', type: 'text', clip: true});
      get.push(g => (row(g).top_within || []).join('; '), g => (row(g).top_score || []).join('; '));
      const rows = D.all.map(g => get.map(f => f(g)));
      summaryTable = table('summary-table', cols, rows, {sort: 0, desc: false, onClick: r => setGep(r[0]),
        selected: r => r[0] === gep, name: 'geps'});
    } else summaryTable.refresh();
  }

  // every GEP's curve, small multiples; click a panel to select its GEP
  function drawKneeGrid() {
    const el = $('knee-grid');
    if (!P) return;
    const geps = D.all.filter(g => P.curves[g]);
    const ncol = Math.max(4, Math.floor(el.clientWidth / 125)), nrow = Math.ceil(geps.length / ncol);
    const ph = 62, gh = 24;
    el.style.height = `${nrow * (ph + gh) + 20}px`;
    const traces = [], lay = {annotations: [], margin: {l: 10, r: 10, t: 20, b: 10}};
    const H = nrow * (ph + gh);
    geps.forEach((g, k) => {
      const K = P.curves[g], used = new Set(K.using), r = Math.floor(k / ncol), c = k % ncol;
      const ax = k ? k + 1 : '';
      const x0 = c / ncol + 0.012, x1 = (c + 1) / ncol - 0.012;
      const y1 = 1 - (r * (ph + gh) + gh) / H, y0 = y1 - ph / H;
      lay[`xaxis${ax}`] = {domain: [x0, x1], anchor: `y${ax}`, visible: false, range: [-0.8, K.clusters.length - 0.2]};
      lay[`yaxis${ax}`] = {domain: [y0, y1], anchor: `x${ax}`, visible: false, rangemode: 'tozero'};
      const xs = K.clusters.map((_, i) => i);
      traces.push({type: 'scatter', mode: 'lines', x: xs, y: K.means, xaxis: `x${ax}`, yaxis: `y${ax}`, hoverinfo: 'skip',
        line: {color: css('--line'), width: 1}, customdata: xs.map(() => g)});
      traces.push({type: 'scatter', mode: 'markers', x: xs, y: K.means, xaxis: `x${ax}`, yaxis: `y${ax}`, customdata: xs.map(() => g),
        text: K.clusters.map((cl, i) => `GEP ${g} (active in: ${K.using.join(', ')})<br>${esc(name(cl))}<br>mean usage ${fmt(K.means[i])}`), hoverinfo: 'text',
        marker: {size: 5, color: K.clusters.map(cl => used.has(cl) ? css('--accent') : D.missing[Report.theme()])}});
      lay.annotations.push({xref: 'paper', yref: 'paper', x: x0, y: y1, xanchor: 'left', yanchor: 'bottom', showarrow: false,
        text: `<b>GEP ${g}</b> · ${K.using.length} active`, font: {size: 10.5, color: g === gep ? css('--accent') : css('--text')}});
    });
    draw(el, traces, lay);
    el.removeAllListeners && el.removeAllListeners('plotly_click');
    el.on('plotly_click', e => { const g = e.points[0] && e.points[0].customdata; if (g) setGep(g); });
  }

  // GEP explorer
  const chips = $('gep-chips');
  D.all.forEach(g => {
    const b = document.createElement('button');
    b.type = 'button';
    b.textContent = g;
    b.setAttribute('aria-label', `GEP ${g}`);
    if (D.geps[g].fallback) { b.className = 'unused'; b.title = 'no gene passes the across-cluster rule'; }
    b.addEventListener('click', () => setGep(g));
    chips.append(b);
  });
  let database = D.databases.length ? D.databases[0][0] : null, enrichView = 'heatmap';
  // the GEPs anti-correlated with GEP g inside its active clusters (Spearman ρ of usage < −anti_rho), for the explorer
  function antiNote(g, using) {
    if (!P || !P.anti) return null;
    const tested = using.filter(c => P.anti[clean(c)]);                     // no entry: too few nuclei or varying GEPs
    if (!tested.length) return using.length ? `Anti-correlation inside its active clusters: not tested (too few nuclei, or fewer than 2 GEPs that vary).` : null;
    const hits = tested.flatMap(c => ((P.anti[clean(c)][g]) || []).map(([h, rho]) => [h, rho, c])).sort((x, y) => x[1] - y[1]);
    const untested = using.length - tested.length ? ` ${using.length - tested.length} active cluster(s) not tested.` : '';
    if (!hits.length) return `No GEP is anti-correlated with GEP ${g} inside its tested active clusters (Spearman ρ of usage < −${P.anti_rho}).${untested}`;
    const shown = hits.slice(0, 6).map(([h, rho, c]) => `GEP ${h} in ${name(c)} (ρ ${fmt(rho)})`).join(', ');
    return `Anti-correlated inside its active clusters (Spearman ρ of usage < −${P.anti_rho}): ${shown}${hits.length > 6 ? `, and ${hits.length - 6} more` : ''}. Compare them in Within a cluster.${untested}`;
  }
  function drawGep() {
    const info = D.geps[gep], r = row(gep), R = D.rule;
    [...chips.children].forEach(b => b.setAttribute('aria-pressed', String(Number(b.textContent) === gep)));
    const rel = r.reliability ? Object.entries(r.reliability).map(([k, v]) => `${k} ${v === null ? '–' : v.toFixed(2)}`).join(', ') : null;
    bullets('gep-note', [`GEP ${gep}. Mean usage ${fmt(info.mean)}.` + (r.eta2 !== undefined ? ` η² ${fmt(r.eta2)}.` : '') + (rel ? ` Reliability: ${rel}.` : ''),
      `Used by ${(r.using || []).length} cluster(s): ${usingNames(gep) || 'none'}.`, antiNote(gep, r.using || [])]);
    map($('gep-map'), gepCol(gep), `GEP ${gep} usage`, false, drawOrder.gep);
    // the explorer maps: usage, then the programme genes, then the marker genes (reports/programmes_page.py _geps)
    [0, 1, 2, 3, 4].forEach(i => {
      const el = $(`gep-gene-${i}`);
      const [gene, kind, detected] = info.panel[i] || [];
      const values = gene && C.expression[gene];
      if (!values) { Plotly.purge(el); el.textContent = ''; return; }
      draw(el, numericTrace(C.x, C.y, values, el, gene, C.limits[gene], drawOrder.gep), Object.assign({title: {text: `${esc(gene)} · ${kind} gene` +
        (detected === null || detected === undefined ? '' : ` · detected in ${detected}%`), font: {size: 13}, x: 0.01, xanchor: 'left'}}, embeddingAxes()));
    });
    // programme genes (within the active clusters)
    const W = P && P.genes[gep];
    if (W && W.rows.length) {
      const cut = P.cut;
      bullets('within-note', [`The top ${R.genes} genes by score. ρ: Spearman correlation of expression and usage across the nuclei of each active cluster.`,
        `Bold: |ρ| above ${cut}. Above ${cut}: programme gene. Below −${cut}: against the programme.`,
        `This GEP: ${r.programme ?? 0} programme genes, ${r.against ?? 0} against.`]);
      const cls = v => v === null ? '' : Math.abs(v) > cut ? 'strong' : 'weak';
      const rows = W.rows.map(([g, rk, ...rho]) => [g, rk, Math.max(...rho.map(v => v === null ? -Infinity : v)), ...rho]);
      table('within-table', [{label: 'gene', type: 'gene'}, {label: 'score rank', type: 'num'},
        {label: 'highest ρ', type: 'num', fmt: v => v === -Infinity ? '' : fmt(v), cls},
        ...W.clusters.map(c => ({label: `ρ in ${c}`, type: 'num', fmt: v => v === null ? '' : fmt(v), cls, title: name(c)}))], rows, {sort: 2, name: `programme_genes_GEP${gep}`});
    } else {
      bullets('within-note', ['No correlations inside clusters for this GEP: none were given, or no cluster uses it.']);
      clearTable($('within-table'));
    }
    // genes by score (across clusters)
    bullets('score-note', info.fallback ? [`No gene passes the rule across clusters (R² > ${R.r2}, ρ > ${R.rho}).`, 'The table shows the top genes by score.']
      : [`${info.kept} of the top ${R.genes} genes by score follow usage across ${ORDER ? `cluster × ${ORDER}` : 'cluster'} groups (R² > ${R.r2}, ρ > ${R.rho}).`,
         'These are marker genes of the nuclei that use the GEP.']);
    table('score-table', [{label: 'rank', type: 'num'}, {label: 'gene', type: 'gene'}, {label: 'score', type: 'num', fmt},
      {label: 'R²', type: 'num', fmt}, {label: 'ρ', type: 'num', fmt}, {label: '% detected', type: 'num'}],
      info.genes.map(g => [g[1], g[0], g[2], g[3], g[4], g[5]]), {sort: 0, desc: false, name: `score_genes_GEP${gep}`});
    drawEnrichment();
  }
  function drawEnrichment() {
    const T = P && P.terms[gep] && P.terms[gep][database];
    const heat = $('enrich-heatmap'), tab = $('enrich-table');
    heat.hidden = enrichView !== 'heatmap'; tab.hidden = enrichView !== 'table';
    const tools = tab.previousElementSibling;
    if (tools && tools.classList.contains('table-tools')) tools.hidden = tab.hidden;
    if (!T) { bullets('enrich-note', ['No enrichment results.']); Plotly.purge(heat); clearTable(tab); return; }
    const sources = [['by gene score', T.score || []], ...Object.entries(T.within || {}).map(([c, rows]) => [`within ${name(c)}`, rows])];
    bullets('enrich-note', [`Method: ULM. Adjusted p < ${D.rule.pval}.`,
      'By gene score: tested on the cNMF gene scores. It shows what sets the using nuclei apart.',
      'Within: tested on the ρ inside a cluster of every detected gene. It shows what changes with usage inside the cluster.',
      enrichView === 'heatmap' && 'Rows: the 12 strongest sets of each column. Colour: the score, scaled to the strongest set of the column. Blank: not significant, or not kept in this file.']);
    if (enrichView === 'table') {
      Plotly.purge(heat);
      table(tab, [{label: 'source', type: 'text'}, {label: 'gene set', type: 'text'}, {label: 'score', type: 'num', fmt},
        {label: 'adjusted p', type: 'num', fmt: fmtp}], sources.flatMap(([s, rows]) => rows.map(x => [s, x[0], x[1], x[2]])), {sort: 2, name: `enrichment_GEP${gep}_${database}`});
      return;
    }
    const sets = [...new Set(sources.flatMap(([, rows]) => [...rows].sort((a, b) => Math.abs(b[1]) - Math.abs(a[1])).slice(0, 12).map(x => x[0])))];
    if (!sets.length) { empty(heat, 'no significant gene sets'); return; }
    const look = sources.map(([, rows]) => Object.fromEntries(rows.map(x => [x[0], x])));
    const maxes = sources.map(([, rows]) => Math.max(1e-9, ...rows.map(x => Math.abs(x[1]))));
    const z = sets.map(s => look.map((l, j) => l[s] ? l[s][1] / maxes[j] : null));
    const text = sets.map(s => look.map((l, j) => `${esc(s)}<br>${sources[j][0]}<br>` +
      (l[s] ? `score ${fmt(l[s][1])}, adjusted p ${fmtp(l[s][2])}` : 'not significant')));
    heat.style.height = `${sets.length * 20 + 150}px`;
    heat.style.width = `${Math.min(heat.parentElement.clientWidth - 30, 420 + sources.length * 170)}px`;
    const neg = Report.theme() === 'dark' ? '#5aa5a0' : '#2f7d78';
    draw(heat, [{type: 'heatmap', z, x: sources.map(s => s[0]), y: sets.map(s => s.length > 70 ? s.slice(0, 68) + '…' : s),
      text, hoverinfo: 'text', hoverongaps: false, zmin: -1, zmax: 1, xgap: 2, ygap: 1,
      colorscale: [[0, neg], [0.5, css('--bg')], [1, css('--accent')]],
      colorbar: {thickness: 8, len: 0.5, outlinewidth: 0, tickvals: [-1, 0, 1], ticktext: ['lower', '0', 'higher'], title: {text: 'scaled<br>score', font: {size: 10}}}}],
      {margin: {l: 10, r: 10, t: 10, b: 80}, xaxis: axis({side: 'bottom', tickangle: -20, ticks: '', showline: false}),
       yaxis: axis({autorange: 'reversed', ticks: '', showline: false, tickfont: {size: 10.5}})});
  }
  Report.segmented($('enrich-db'), v => { database = v; drawEnrichment(); });
  Report.segmented($('enrich-view'), v => { enrichView = v; drawEnrichment(); });

  // usage by cluster x age: one row per cluster (every cluster; grey: clusters that do not use the GEP), one panel per
  // age (one panel without an order column), usage along x. Decile boxes (boxen) from every nucleus, a marker per
  // replicate. The page scrolls; the plot is as tall as its rows.
  // vertical boxen, as seaborn.boxenplot: one band between each pair of neighbouring deciles (10-20, ..., 80-90); bands
  // nearer the median are wider and darker. Width is proportional to the share of nuclei outside the band's box (40-60:
  // 40% each side, 30-70: 30%, 20-80: 20%, 10-90: 10%), as seaborn's 'exponential' widths are for letter values; colour
  // strength follows seaborn's 2^((exponent + 2) / 3). items: {x, half (half-width of the central bands), d (deciles,
  // n), colour, strong, hover, reps ([[name, mean, n]])}
  // At least 8 category widths on the x axis, so a few categories keep narrow boxes.
  function boxen(el, items, ticks, top, title, height) {
    const rgb = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
    const [br, bg, bb] = rgb(css('--bg'));
    const mixer = hex => { const [ar, ag, ab] = rgb(hex);
      return t => `rgb(${[ar * t + br * (1 - t), ag * t + bg * (1 - t), ab * t + bb * (1 - t)].map(Math.round).join(',')})`; };
    const band = (lv, half) => ({w: half * (lv + 1) / 4, a: Math.pow(2, (lv - 3) / 3)});      // lv 3 = central
    const bands = [[0, 1, 0], [1, 2, 1], [2, 3, 2], [3, 4, 3], [4, 5, 3], [5, 6, 2], [6, 7, 1], [7, 8, 0]];
    const shapes = [], traces = [], reps = {x: [], y: [], text: [], colour: []};
    items.forEach(it => {
      const mix = mixer(it.colour), d = it.d;
      bands.forEach(([lo, hi, lv]) => { const b = band(lv, it.half); shapes.push({type: 'rect', xref: 'x', yref: 'y',
        x0: it.x - b.w, x1: it.x + b.w, y0: d[lo], y1: d[hi], fillcolor: mix(b.a), line: {width: 0}, layer: 'below'}); });
      shapes.push({type: 'line', xref: 'x', yref: 'y', x0: it.x - it.half, x1: it.x + it.half, y0: d[4], y1: d[4],
        line: {color: it.strong ? css('--text') : css('--muted'), width: 1.2}});
      traces.push({type: 'scatter', mode: 'markers', x: [it.x], y: [d[4]], marker: {size: 14, opacity: 0}, hoverinfo: 'text', text: [it.hover]});
      (it.reps || []).forEach(r => { reps.x.push(it.x); reps.y.push(r[1]); reps.colour.push(it.strong ? css('--text') : css('--muted'));
        reps.text.push(`${esc(r[0])}: mean ${fmt(r[1])} (${r[2]} nuclei)`); });
    });
    if (reps.x.length) traces.push({type: 'scatter', mode: 'markers', x: reps.x, y: reps.y, text: reps.text, hoverinfo: 'text',
      marker: {size: 6, color: reps.colour, symbol: 'diamond', line: {color: css('--bg'), width: 0.8}}});
    // height: of the plot area; the figure adds the margins (the bottom one fits the slanted names)
    const bottom = 20 + 6.2 * Math.min(40, Math.max(...ticks.text.map(t => String(t).replace(/<[^>]+>/g, '').length)));
    el.style.height = `${height + 10 + bottom}px`;
    draw(el, traces, {shapes, showlegend: false, margin: {l: 60, r: 20, t: 10, b: bottom},
      xaxis: axis({tickvals: ticks.vals, ticktext: ticks.text, tickangle: -40, ticks: '', showline: false, range: [-0.6, Math.max(ticks.n, 8) - 0.4], tickfont: {size: 11}}),
      yaxis: axis({range: [0, top], title: {text: title, font: {size: 11}}, nticks: 6})});
  }

  // GEP usage by cluster (x), one boxen per order value (e.g. age) inside each cluster, in the order colours
  function drawUsage() {
    const U = P && P.usage, el = $('usage-plot');
    drawUsageBySample();                                             // also when no cluster group is large enough
    if (!U || !U.groups.length) { Plotly.purge(el); el.textContent = 'No usage summary.'; return; }
    const data = U.data[gep];
    const used = new Set(row(gep).using || []);
    const cols = U.clusters.filter(c => U.groups.some(g => g[0] === c));
    const ages = U.ages.filter(a => U.groups.some(g => g[1] === a));
    const xOf = Object.fromEntries(cols.map((c, k) => [c, k]));
    const slot = 0.84 / ages.length, many = ages.length > 1;
    const top = Math.max(0.02, ...U.groups.map((g, k) => Math.max(data[k][8], ...data[k][10].map(r => r[1])))) * 1.05;
    const ageColour = a => U.colours[a] || css('--accent');
    bullets('usage-note', [`GEP ${gep}. x: clusters.${many ? ` Inside each cluster: one boxen per ${ORDER} value, in the ${ORDER} colours, in order.` : ''} Bold names: the clusters that use the GEP (${cols.filter(c => used.has(c)).length}).`,
      'Bands: the deciles of the usage of every nucleus, from the 10th to the 90th percentile. Bands get wider and darker towards the median. Line: the median.',
      `◆: the mean of each ${U.replicate || 'replicate'}. Groups with fewer than ${D.min_cells} nuclei are left out.`]);
    if (many) $('usage-note').insertAdjacentHTML('beforeend', `<li>${esc(ORDER)}: ${ages.map(a =>
      `<span style="color:${ageColour(a)}">■</span>&nbsp;${esc(a)}`).join(' &nbsp; ')}</li>`);
    const items = U.groups.map((g, gi) => {
      const [c, a] = g, d = data[gi], on = used.has(c), j = ages.indexOf(a);
      return {x: xOf[c] - 0.42 + slot * (j + 0.5), half: slot * 0.45, d, strong: on,
        colour: many ? ageColour(a) : (on ? css('--accent') : css('--muted')), reps: d[10].map(r => [`${U.replicate} ${r[0]}`, r[1], r[2]]),
        hover: `${esc(name(c))}${on ? ' (uses this GEP)' : ''}${many ? `, ${esc(a)}` : ''}: ${d[9].toLocaleString()} nuclei<br>median ${fmt(d[4])}<br>10th–90th percentile ${fmt(d[0])}–${fmt(d[8])}`};
    });
    boxen(el, items, {vals: cols.map((c, k) => k), n: cols.length, text: cols.map(c => used.has(c) ? `<b>${esc(name(c))}</b>` : esc(name(c)))},
      top, 'usage', 150);
  }

  // GEP usage by sample (x), one boxen each, in its order value's colour
  function drawUsageBySample() {
    const S = P && P.usage && P.usage.samples, el = $('usage-sample-plot');
    $('usage-sample').hidden = !S;
    if (!S || !S.names.length) { if (el.classList.contains('js-plotly-plot')) Plotly.purge(el); return; }
    const data = S.data[gep], U = P.usage;
    const top = Math.max(0.02, ...data.map(d => d[8])) * 1.05;
    bullets('usage-sample-note', [`GEP ${gep}. x: samples in samplesheet order${ORDER ? `, sorted by ${ORDER} first, in the ${ORDER} colours` : ''}. Every nucleus of the sample, all clusters together.`,
      'Bands and line as above. A sample with fewer than ' + D.min_cells + ' nuclei is left out.']);
    const items = S.names.map((s, k) => { const d = data[k], a = S.order[k];
      return {x: k, half: 0.38, d, strong: true, colour: U.colours[a] || css('--accent'),
        hover: `${esc(s)}${ORDER ? ` (${esc(a)})` : ''}: ${d[9].toLocaleString()} nuclei<br>median ${fmt(d[4])}<br>10th–90th percentile ${fmt(d[0])}–${fmt(d[8])}`}; });
    boxen(el, items, {vals: S.names.map((s, k) => k), n: S.names.length, text: S.names.map(esc)}, top, 'usage', 130);
  }

  // --- Heatmaps --------------------------------------------------------------------------------------------------
  const H = D.heatmaps, L = D.heatmap_log2;
  let view = H.cluster_order ? 'cluster_order' : H.cluster_sample ? 'cluster_sample' : 'by_cluster',
    scale = L ? 'log2' : 'usage';                                // log2 first; usage when the payload has no log2 data
  // log2 scale: log2((group mean + pseudo) / (the GEP's overall mean + pseudo)), clipped to ±clip for the colours
  // no heatmap_log2 in the payload: usage scale only (the toggle is hidden)
  const log2 = (v, g) => !L || v === null || L.overall[g] == null ? null : Math.log2((v + L.pseudo) / (L.overall[g] + L.pseudo));
  const clip = v => v === null ? null : Math.max(-L.clip, Math.min(L.clip, v));
  const grey = () => D.missing[Report.theme()];
  function spaced(blocks, gapSize = 0.5) {
    let offset = 0;
    return blocks.map((b, i) => { if (i && b !== blocks[i - 1]) offset += gapSize; return i + offset; });
  }
  function blockTraces(z, blocks, ys, xs, hover, colours) {
    const runs = [];
    blocks.forEach((b, i) => { if (!i || b !== blocks[i - 1]) runs.push([i, i + 1]); else runs[runs.length - 1][1] = i + 1; });
    return runs.flatMap(([a, b]) => {
      const rws = z.slice(a, b), y = ys.slice(a, b);
      const bse = {type: 'heatmap', x: xs, y, showscale: false, xgap: 0.5, ygap: 0.5};
      return [
        Object.assign({}, bse, {z: rws.map(r => r.map(v => v === null ? 1 : null)), colorscale: [[0, grey()], [1, grey()]], hoverinfo: 'skip'}),
        Object.assign({}, bse, {z: rws, ...colours, hoverongaps: false, text: hover.slice(a, b), hoverinfo: 'text'}),
      ];
    });
  }
  const colourbar = (colours, title) => ({type: 'scatter', mode: 'markers', x: [null], y: [null], hoverinfo: 'skip',
    marker: {color: [colours.zmin], cmin: colours.zmin, cmax: colours.zmax, colorscale: colours.colorscale, showscale: true,
             colorbar: {thickness: 8, len: 0.5, y: 1, yanchor: 'top', outlinewidth: 0, title: {text: title, font: {size: 10}}}}});
  function singleHeatmap(host, data) {
    const el = document.createElement('div');
    el.className = 'plot';
    el.style.height = `${Math.max(360, data.rows.length * (data.rows.length > 60 ? 14 : 26) + 90)}px`;
    host.append(el);
    const ys = spaced(data.blocks), xs = data.geps.map(g => `GEP ${g}`);
    const lz = data.z.map(r => r.map((v, j) => log2(v, data.geps[j])));
    const hover = data.z.map((r, i) => r.map((v, j) => `${data.blocks[i]} ${data.rows[i]}<br>${xs[j]}: ` +
      (v === null ? `fewer than ${D.min_cells} nuclei` : `mean usage ${fmt(v)}` + (L ? `<br>log2 enrichment ${fmt(lz[i][j])} ` +
       `(overall mean ${fmt(L.overall[data.geps[j]])})` : ''))));
    const colours = scale === 'log2'
      ? {colorscale: divAt(0.5), zmin: -L.clip, zmax: L.clip} : {colorscale: ramp('heatmap'), zmin: 0, zmax: 1};
    const z = scale === 'log2' ? lz.map(r => r.map(clip)) : data.z;
    const labels = data.rows.map((r, i) => data.blocks[i] && (!i || data.blocks[i] !== data.blocks[i - 1]) ? `${data.blocks[i]} · ${r}` : r);
    const strip = data.colours ? data.rows.map((r, i) => ({type: 'rect', xref: 'paper', yref: 'y', x0: -0.012, x1: -0.002,
      y0: ys[i] - 0.5, y1: ys[i] + 0.5, line: {width: 0}, fillcolor: data.colours[i] || grey()})) : [];
    // the row dendrogram (average linkage; reports/summaries.py usage_by_cluster) to the right of the rows: leaves at
    // the heatmap's edge, the root furthest right. Row positions count the rows; ys adds the gaps between blocks.
    const tree = data.tree && data.tree.length ? data.tree : null;
    const atRow = p => ys[Math.floor(p)] + (p - Math.floor(p));
    const links = tree ? tree.map(([x, h]) => ({type: 'scatter', mode: 'lines', x: h, y: x.map(atRow), xaxis: 'x2', yaxis: 'y',
      line: {color: css('--muted'), width: 1}, hoverinfo: 'skip', showlegend: false})) : [];
    const extra = tree ? {xaxis2: axis({domain: [0.9, 0.99], visible: false, rangemode: 'tozero'})} : {};
    draw(el, [...blockTraces(z, data.blocks, ys, xs, hover, colours), ...links,
      colourbar(colours, scale === 'log2' ? 'log2 enrichment' : 'mean usage')],
      {...extra, shapes: strip, margin: {l: 10, r: 10, t: 6, b: 50},
       xaxis: axis({ticks: '', showline: false, tickfont: {size: 10}, domain: [0, tree ? 0.89 : 1]}),
       yaxis: axis({autorange: 'reversed', tickvals: ys, ticktext: labels, ticks: '', showline: false,
         ticklabelstandoff: data.colours ? 14 : 0, tickfont: {size: data.rows.length > 60 ? 8 : 10.5}})});
  }
  function drawHeatmaps() {
    const host = $('heatmap-area');
    host.querySelectorAll('.js-plotly-plot').forEach(p => Plotly.purge(p));
    host.replaceChildren();
    singleHeatmap(host, H[view]);
    bullets('heatmap-note', [scale === 'log2'
      ? `One cell = log2 of the group's mean usage over the GEP's mean over every nucleus. 0 (white) = average; ` +
        `purple = more used, heritage blue = less used. ${L.pseudo} is added to both means, so a mean of 0 stays finite. ` +
        `Colours end at ±${L.clip} (${2 ** L.clip}-fold); hover gives the value. No cut-off. Every GEP.`
      : 'One cell = the mean GEP usage of one group. Scale 0–1. No cut-off. Every GEP.',
      `Grey: fewer than ${D.min_cells} nuclei.`,
      H[view].tree && H[view].tree.length && 'Rows: ordered by similarity of their usage (average linkage). The tree at the right shows it. Columns: each GEP at the row where it peaks.',
      view === 'cluster_order' && `One block of rows per cluster, one row per ${ORDER} value. The strip shows the ${ORDER} colour.`,
      view === 'cluster_sample' && 'One block of rows per cluster, one row per sample. Samples in samplesheet order' +
        (H.cluster_sample.colours ? `, sorted by ${ORDER} first. The strip shows the ${ORDER} colour.` : '.')]);
  }
  Report.segmented($('heatmap-view'), v => { view = v; drawHeatmaps(); });
  if (L) Report.segmented($('heatmap-scale'), v => { scale = v; drawHeatmaps(); });
  else $('heatmap-scale').style.display = 'none';            // .segmented's display wins over hidden

  // --- Programmes: within a cluster ------------------------------------------------------------------------------
  // Which GEPs split a cluster: per GEP, the mean and spread (standard deviation) of usage over the cluster's nuclei in
  // the report's sample; usage histograms of two GEPs; and the share A / (A + B), as used to split a cluster in two.
  // No usage cut-off and no GEP left out (conventions: mean usage, every GEP).
  const CL = (C.columns[D.cluster_column] || {}).type === 'cat' ? C.columns[D.cluster_column] : null;   // categories only
  const usageOf = g => (C.columns[gepCol(g)] || {}).values || [];
  // W.code (category index) identifies the cluster: two raw labels can clean to the same text
  const W = {code: CL ? Math.max(0, CL.categories.findIndex((_, k) => CL.codes.includes(k))) : -1, cluster: null, a: null, b: null, stats: null};
  const clusterCells = code => { const idx = [];
    CL.codes.forEach((c, i) => { if (c === code) idx.push(i); }); return idx; };
  const finite = v => v !== null && v !== undefined && isFinite(v);
  function withinStats(idx) {
    return D.all.map(g => {
      const u = usageOf(g), v = idx.map(i => u[i]).filter(finite), n = v.length;
      const mean = n ? v.reduce((s, x) => s + x, 0) / n : null;
      const sd = n > 1 ? Math.sqrt(v.reduce((s, x) => s + (x - mean) ** 2, 0) / (n - 1)) : null;
      const K = P && P.curves[g];          // mean usage per cluster over every nucleus (the knee curves)
      let other = null, otherName = '';
      if (K) K.clusters.forEach((c, i) => { if (clean(c) !== W.cluster && (other === null || K.means[i] > other)) { other = K.means[i]; otherName = clean(c); } });
      return {g, mean, sd, other, otherName};
    });
  }
  const wPickers = {};
  function withinPickers() {
    if (wPickers.cluster || !CL) return;
    wPickers.cluster = Report.picker($('pick-wcluster'), CL.categories.map((c, k) => ({value: String(k), label: name(c)})),
      String(W.code), v => { W.code = Number(v); W.a = W.b = null; W.table = null; drawWithin(); });
    const opts = D.all.map(g => ({value: g, label: `GEP ${g}`}));
    wPickers.a = Report.picker($('pick-wa'), opts, D.all[0], v => { W.a = v; drawWithin(); });
    wPickers.b = Report.picker($('pick-wb'), opts, D.all[1] ?? D.all[0], v => { W.b = v; drawWithin(); });
  }
  function hist(values, colour, label) {
    return {type: 'histogram', x: values, name: label, histnorm: 'percent', xbins: {start: 0, end: 1.0001, size: 0.02},
      marker: {color: colour, line: {width: 0}}, opacity: 0.75, hovertemplate: `${label}<br>usage %{x}<br>%{y:.1f}% of nuclei<extra></extra>`};
  }
  function drawWithin() {
    if (!CL) { bullets('within-cluster-note', ['No categorical cluster column in this report.']); return; }
    withinPickers();
    W.cluster = CL.categories[W.code];
    const idx = clusterCells(W.code);
    if (!W.stats || W.stats.code !== W.code) W.stats = {code: W.code, rows: withinStats(idx)};
    const rows = W.stats.rows, bySpread = rows.filter(r => finite(r.sd)).sort((x, y) => y.sd - x.sd);
    if (W.a === null) W.a = bySpread[0] ? bySpread[0].g : D.all[0];
    // GEP B: the GEPs anti-correlated with GEP A in this cluster (most negative ρ first); all GEPs when there are none
    const antiTested = !!(P && P.anti && P.anti[W.cluster]);           // no entry: too few nuclei or varying GEPs
    const anti = antiTested ? P.anti[W.cluster][W.a] || [] : [];
    const antiOpts = anti.map(([h, rho]) => ({value: D.all.find(g => Number(g) === h) ?? h, label: `GEP ${h} (ρ ${fmt(rho)})`}));
    wPickers.b.setOptions(antiOpts.length ? antiOpts : D.all.filter(g => g !== W.a).map(g => ({value: g, label: `GEP ${g}`})));
    if (W.b === null || W.b === W.a || (antiOpts.length && !antiOpts.some(o => o.value === W.b)))
      W.b = antiOpts.length ? antiOpts[0].value : (bySpread.find(r => r.g !== W.a) || {g: D.all.find(g => g !== W.a) ?? W.a}).g;
    wPickers.cluster.set(String(W.code)); wPickers.a.set(W.a); wPickers.b.set(W.b);
    bullets('within-cluster-note', [`Cluster ${name(W.cluster)}: ${idx.length.toLocaleString()} nuclei in the sample of this report. Every GEP is listed.`,
      'A GEP with a high spread and a low mean is used by part of the cluster only. It can mark a subtype or a state.',
      antiOpts.length ? `GEP B lists the GEPs anti-correlated with GEP ${W.a} in this cluster (Spearman ρ of usage < −${P.anti_rho}), most negative first.`
        : !(P && P.anti) ? null
        : antiTested ? `No GEP is anti-correlated with GEP ${W.a} in this cluster (ρ < −${P.anti_rho}), so GEP B lists every GEP.`
        : 'Anti-correlation in this cluster: not tested (too few nuclei, or fewer than 2 GEPs that vary), so GEP B lists every GEP.']);
    if (!W.table) {
      const cols = [{label: 'GEP', type: 'num'}, {label: 'mean usage', type: 'num', fmt}, {label: 'spread (SD)', type: 'num', fmt},
        {label: 'highest mean, other cluster', type: 'num', fmt, title: 'mean usage of the other cluster that uses this GEP most (every nucleus)'},
        {label: 'that cluster', type: 'text', clip: v => name(v)}, {label: 'active clusters', type: 'text', clip: (v, r) => usingNames(r[0])}];
      W.table = table('within-cluster-table', cols, rows.map(r => [Number(r.g), r.mean, r.sd, r.other, r.otherName, (row(r.g).using || []).join(', ')]),
        {sort: 2, desc: true, name: `geps_in_cluster_${W.cluster}`, onClick: r => { W.a = D.all.find(g => Number(g) === r[0]) ?? W.a; drawWithin(); },
         selected: r => Number(W.a) === r[0]});
    } else W.table.refresh();
    const A = usageOf(W.a), B = usageOf(W.b), a = idx.map(i => A[i]), b = idx.map(i => B[i]);
    const sa = rows.find(r => r.g === W.a) || {}, sb = rows.find(r => r.g === W.b) || {};
    $('wa-title').textContent = `Usage: GEP ${W.a} (A), GEP ${W.b} (B)`;
    bullets('wa-note', ['One bar = the % of the nuclei of the cluster in a usage bin of 0.02.',
      `GEP ${W.a}: mean ${fmt(sa.mean)}, spread ${fmt(sa.sd)}. GEP ${W.b}: mean ${fmt(sb.mean)}, spread ${fmt(sb.sd)}.`,
      'Two peaks: part of the cluster uses the GEP, and part does not.']);
    draw('wa-hist', [hist(a.filter(finite), css('--accent'), `GEP ${W.a}`), hist(b.filter(finite), D.missing[Report.theme()], `GEP ${W.b}`)],
      {barmode: 'overlay', showlegend: true, legend: {orientation: 'h', x: 1, xanchor: 'right', y: 1.02, yanchor: 'bottom'}, margin: {l: 55, r: 10, t: 24, b: 45},
       xaxis: axis({title: {text: 'usage'}, range: [0, 1]}), yaxis: axis({title: {text: '% of nuclei'}})});
    const share = [], none = [];
    a.forEach((x, i) => { const y = b[i]; if (!finite(x) || !finite(y)) return; if (x + y > 0) share.push(x / (x + y)); else none.push(i); });
    $('share-title').textContent = `Share A / (A + B)`;
    bullets('share-note', [`One value per nucleus. 1: the nucleus uses only GEP ${W.a} of the two. 0: only GEP ${W.b}.`,
      `${share.length.toLocaleString()} nuclei. ${none.length.toLocaleString()} nuclei use neither and are left out.`,
      'Two peaks with a gap suggest two subtypes; the gap is a place to cut. One wide peak suggests a gradient.']);
    draw('share-hist', share.length ? [hist(share, css('--accent'), 'share')] : [],
      {margin: {l: 55, r: 10, t: 10, b: 45}, xaxis: axis({title: {text: `GEP ${W.a} / (GEP ${W.a} + GEP ${W.b})`}, range: [0, 1]}),
       yaxis: axis({title: {text: '% of nuclei'}})});
  }

  // --- Programmes: choosing k ------------------------------------------------------------------------------------
  // New reliable GEPs per k (one line per reproducibility cut-off r), the chosen k, and the local-density histogram
  // of every k with its threshold.
  function drawKrule() {
    const K = D.k_rule;
    if (!K) return;
    const chosen = K.chosen.k, rs = Object.keys(K.new);
    bullets('krule-note', [`k grid: ${K.k.join(', ')}. Chosen: k = ${chosen} (${K.chosen.how}).`,
      'Reliable GEP: the share of runs with a spectrum at cosine ≥ ' + (K.rule.cosine ?? 0.9) + ' is at least r. New: no match at the previous k.',
      'The rule picks the k before the first step that adds no new reliable GEP. When the cut-offs pick different k, the smaller k is used.',
      K.chosen.extend && 'The rule did not stop in the grid. Extend the grid and run again.']);
    const shades = [css('--accent'), css('--muted'), css('--text')];
    const top = Math.max(1, ...rs.flatMap(r => K.new[r].filter(v => v !== null)));
    draw('krule-new', [...rs.map((r, i) => ({type: 'scatter', mode: 'lines+markers', name: r, x: K.k, y: K.new[r],
      line: {color: shades[i % shades.length], width: 1.5}, marker: {size: 6},
      hovertemplate: `${r}<br>k %{x}: %{y} new reliable GEPs<extra></extra>`})),
      {type: 'scatter', mode: 'lines', x: [chosen, chosen], y: [0, top * 1.1], name: `chosen k = ${chosen}`, hoverinfo: 'skip',
       line: {color: css('--text'), width: 1, dash: 'dot'}}],
      {showlegend: true, legend: {orientation: 'h', x: 1, xanchor: 'right', y: 1.02, yanchor: 'bottom'},
       xaxis: axis({title: {text: 'k'}, tickvals: K.k}), yaxis: axis({title: {text: 'new reliable GEPs'}, rangemode: 'tozero', dtick: 1})});
    // density histograms: small multiples, one per k
    const el = $('krule-hist'), ks = Object.keys(K.histograms).map(Number).sort((a, b) => a - b);
    const ncol = Math.min(ks.length, Math.max(2, Math.floor(el.clientWidth / 220))), nrow = Math.ceil(ks.length / ncol);
    el.style.height = `${nrow * 150 + 40}px`;
    const traces = [], lay = {annotations: [], shapes: [], margin: {l: 40, r: 10, t: 24, b: 30}};
    ks.forEach((k, i) => {
      const h = K.histograms[k], ax = i ? i + 1 : '', r = Math.floor(i / ncol), c = i % ncol;
      const x0 = c / ncol + 0.02, x1 = (c + 1) / ncol - 0.02, y1 = 1 - r / nrow - 0.06, y0 = 1 - (r + 1) / nrow + 0.04;
      const mids = h.counts.map((_, j) => (h.edges[j] + h.edges[j + 1]) / 2);
      lay[`xaxis${ax}`] = axis({domain: [x0, x1], anchor: `y${ax}`, tickfont: {size: 9}});
      lay[`yaxis${ax}`] = axis({domain: [y0, y1], anchor: `x${ax}`, tickfont: {size: 9}, type: 'log', dtick: 1});
      traces.push({type: 'bar', x: mids, y: h.counts.map(v => v || null), xaxis: `x${ax}`, yaxis: `y${ax}`,
        marker: {color: k === chosen ? css('--accent') : D.missing[Report.theme()]},
        hovertemplate: `k ${k}<br>local density %{x:.3f}: %{y} components<extra></extra>`});
      if (h.threshold !== null && h.threshold !== undefined && h.threshold <= Math.max(...h.edges))
        lay.shapes.push({type: 'line', xref: `x${ax}`, yref: `y${ax} domain`, x0: h.threshold, x1: h.threshold, y0: 0, y1: 1,
          line: {color: css('--text'), width: 1, dash: 'dot'}});
      lay.annotations.push({xref: 'paper', yref: 'paper', x: x0, y: y1, xanchor: 'left', yanchor: 'bottom', showarrow: false,
        text: `<b>k = ${k}</b> · threshold ${h.threshold ?? '–'}`, font: {size: 10.5, color: k === chosen ? css('--accent') : css('--text')}});
    });
    draw(el, traces, Object.assign(lay, {showlegend: false, bargap: 0}));
    const cols = K.steps.header.map(h => ({label: h, type: h === 'method' ? 'text' : 'num', fmt: v => v === null ? '' : String(v)}));
    table('krule-table', cols, K.steps.rows, {sort: 0, desc: false, name: 'k_rule_steps', selected: r => r[0] === chosen});
  }

  const progDrawers = {krule: drawKrule, summary: () => { drawSummary(); drawKneeGrid(); }, explorer: drawGep, within: drawWithin, usage: drawUsage, heatmaps: drawHeatmaps};
  const showPicker = () => document.querySelectorAll('.gep-only').forEach(e => { e.hidden = sub.programmes !== 'usage'; });
  subtabs('programmes', Object.fromEntries(Object.entries(progDrawers).map(([k, f]) => [k, () => { showPicker(); f(); }])));

  Report.start();
})().catch(Report.fail);

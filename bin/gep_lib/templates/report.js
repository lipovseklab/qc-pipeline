// The cNMF tabs of the report. All numbers come from the JSON in #report-data (see gep_lib/report.py).
(async () => {
  await Report.library('plotly-gz');
  const D = JSON.parse(await Report.unpack('report-data'));
  const C = D.cells;
  const $ = id => document.getElementById(id);
  const css = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  const ramp = kind => D.ramps[Report.theme()][kind].map((c, i, all) => [i / (all.length - 1), c]);
  const CONFIG = {responsive: false, displaylogo: false, modeBarButtonsToRemove: ['select2d', 'lasso2d', 'autoScale2d'],
                  toImageButtonOptions: {format: 'svg'}};

  function layout(extra) {
    return Object.assign({paper_bgcolor: css('--bg'), plot_bgcolor: css('--bg'), font: {color: css('--text'), size: 11,
      family: 'Arial, Helvetica, sans-serif'}, margin: {l: 50, r: 10, t: 26, b: 40}, showlegend: false,
      hoverlabel: {font: {size: 11}}}, extra);
  }
  const axis = extra => Object.assign({showgrid: false, zeroline: false, linecolor: css('--muted'), ticks: 'outside',
    tickcolor: css('--muted'), automargin: true}, extra);
  const draw = (id, traces, extra) => {
    const el = typeof id === 'string' ? $(id) : id;
    const page = layout(Object.assign({width: el.clientWidth, height: el.clientHeight}, extra));
    // legends are only a key: clicking one would grey the entry without hiding any cell
    page.legend = Object.assign({itemclick: false, itemdoubleclick: false}, page.legend);
    Plotly.react(el, traces, page, CONFIG);
  };
  const fmt = v => v === null || v === undefined ? 'missing' : Number(v).toPrecision(3);

  // --- maps ------------------------------------------------------------------------------------------------------
  function embeddingAxes() {
    const blank = {showgrid: false, zeroline: false, showticklabels: false, ticks: ''};
    return {xaxis: Object.assign({title: {text: `${C.axis} 1`, font: {size: 10}}}, blank),
            yaxis: Object.assign({title: {text: `${C.axis} 2`, font: {size: 10}}, scaleanchor: 'x'}, blank)};
  }
  const pointSize = el => Math.max(2, Math.min(6, Math.sqrt(el.clientWidth * el.clientHeight / C.x.length) * 0.9));

  // continuous values: low drawn first, so high values stay visible
  function numericTrace(x, y, values, el, name) {
    const order = values.map((v, i) => i).filter(i => values[i] !== null && x[i] !== null && y[i] !== null)
      .sort((a, b) => values[a] - values[b]);
    return [missingTrace(x, y, values, el), {type: 'scattergl', mode: 'markers', x: order.map(i => x[i]), y: order.map(i => y[i]),
      text: order.map(i => `${name}: ${fmt(values[i])}`), hoverinfo: 'text',
      marker: {size: pointSize(el), color: order.map(i => values[i]), colorscale: ramp('embedding'),
               cmin: order.length ? Math.min(0, values[order[0]]) : 0, cmax: (order.length && values[order[order.length - 1]]) || 1,
               colorbar: {thickness: 8, len: 0.7, outlinewidth: 0}}}];
  }
  function missingTrace(x, y, values, el, size) {
    const gone = values.map((v, i) => i).filter(i => values[i] === null);
    return {type: 'scattergl', mode: 'markers', x: gone.map(i => x[i]), y: gone.map(i => y[i]), text: gone.map(() => 'missing'),
            hoverinfo: 'text', marker: {size: size || pointSize(el), color: D.missing[Report.theme()]}};
  }
  // categories: one trace in the (random) cell order, so no category hides another; the legend uses empty traces
  function categoryTraces(x, y, column, el, name) {
    const colour = column.codes.map(c => c < 0 ? D.missing[Report.theme()] : column.colours[c]);
    const text = column.codes.map(c => `${name}: ${c < 0 ? 'missing' : column.categories[c]}`);
    const cells = {type: 'scattergl', mode: 'markers', x, y, text, hoverinfo: 'text', showlegend: false,
                   marker: {size: pointSize(el), color: colour}};
    return [cells, ...column.categories.map((label, i) => ({type: 'scatter', mode: 'markers', x: [null], y: [null],
      name: label, marker: {color: column.colours[i], size: 8}, hoverinfo: 'skip'}))];
  }
  function map(el, name, title, legend) {
    const column = C.columns[name];
    if (column.type === 'num') {
      draw(el, numericTrace(C.x, C.y, column.values, el, name), Object.assign({title: {text: title, font: {size: 12}}},
        embeddingAxes()));
    } else {
      draw(el, categoryTraces(C.x, C.y, column, el, name), Object.assign({title: {text: title, font: {size: 12}},
        showlegend: legend && column.categories.length <= 60,
        legend: {orientation: 'h', y: -0.08, font: {size: 10}, itemsizing: 'constant'}}, embeddingAxes()));
    }
  }

  // --- Projection ------------------------------------------------------------------------------------------------
  Report.onShow('projection', () => {
    const host = $('projection-maps');
    if (!host.children.length) D.projection_columns.forEach(() => {
      const el = document.createElement('div'); el.className = 'plot'; host.append(el);
    });
    D.projection_columns.forEach((name, i) => map(host.children[i], name, name, true));
  });

  // --- Explore obs -----------------------------------------------------------------------------------------------
  const options = Object.entries(C.columns).map(([name, c]) => ({value: name, label: name, group: c.group}));
  const numeric = options.filter(o => C.columns[o.value].type === 'num');
  const explore = {view: 'embedding', colour: D.cluster_column in C.columns ? D.cluster_column : options[0].value,
                   x: numeric[0] && numeric[0].value, y: numeric[1] ? numeric[1].value : numeric[0] && numeric[0].value};
  const drawExplore = () => {
    const el = $('explore-plot');
    $('explore-note').textContent = D.subsampled ? `${C.x.length.toLocaleString()} cells shown (subsample)` :
      `${C.x.length.toLocaleString()} cells`;
    document.querySelectorAll('.scatter-only').forEach(e => { e.hidden = explore.view !== 'scatter'; });
    if (explore.view === 'embedding') { map(el, explore.colour, explore.colour, true); return; }
    if (!explore.x) return;
    const x = C.columns[explore.x].values, y = C.columns[explore.y].values, column = C.columns[explore.colour];
    const hover = i => `${explore.x}: ${fmt(x[i])}<br>${explore.y}: ${fmt(y[i])}<br>${explore.colour}: ` +
      (column.type === 'num' ? fmt(column.values[i]) : column.categories[column.codes[i]] || 'missing');
    let traces;
    if (column.type === 'num') {
      const order = column.values.map((v, i) => i).filter(i => column.values[i] !== null)
        .sort((a, b) => column.values[a] - column.values[b]);
      traces = [missingTrace(x, y, column.values, el, 4), {type: 'scattergl', mode: 'markers', x: order.map(i => x[i]), y: order.map(i => y[i]),
        text: order.map(hover), hoverinfo: 'text', marker: {size: 4, color: order.map(i => column.values[i]),
        colorscale: ramp('embedding'), colorbar: {thickness: 8, len: 0.7, outlinewidth: 0}}}];
    } else {
      traces = categoryTraces(x, y, column, el, explore.colour);
      traces[0].text = x.map((v, i) => hover(i));
      traces[0].marker.size = 4;
    }
    draw(el, traces, {showlegend: column.type === 'cat' && column.categories.length <= 60,
      xaxis: axis({title: {text: explore.x}}), yaxis: axis({title: {text: explore.y}})});
  };
  Report.picker($('pick-colour'), options, explore.colour, v => { explore.colour = v; drawExplore(); });
  Report.picker($('pick-x'), numeric, explore.x, v => { explore.x = v; drawExplore(); });
  Report.picker($('pick-y'), numeric, explore.y, v => { explore.y = v; drawExplore(); });
  Report.segmented($('explore-view'), v => { explore.view = v; drawExplore(); });
  Report.onShow('explore', drawExplore);

  // --- GEP explorer ----------------------------------------------------------------------------------------------
  let gep = D.shown.length ? D.shown[0] : D.all[0];
  const chips = $('gep-chips');
  D.all.forEach(g => {
    const b = document.createElement('button');
    b.type = 'button';
    b.textContent = g;
    b.setAttribute('aria-label', `GEP ${g}`);
    if (!D.geps[g].shown) { b.className = 'unused'; b.title = 'not in use'; }
    b.addEventListener('click', () => { gep = g; drawGep(); });
    chips.append(b);
  });
  function lollipop(id, rows) {
    if (!rows.length) { draw(id, [], {annotations: [{text: 'no significant gene sets', showarrow: false, xref: 'paper',
      yref: 'paper', x: 0.5, y: 0.5}], xaxis: {visible: false}, yaxis: {visible: false}}); return; }
    const sorted = [...rows].sort((a, b) => a[1] - b[1]);
    const names = sorted.map(r => r[0].length > 60 ? r[0].slice(0, 58) + '…' : r[0]);
    const accent = D.accent[Report.theme()];
    const shapes = sorted.map((r, i) => ({type: 'line', x0: 0, x1: r[1], y0: i, y1: i, line: {color: accent, width: 1}}));
    draw(id, [{type: 'scatter', mode: 'markers', x: sorted.map(r => r[1]), y: names.map((n, i) => i),
      text: sorted.map(r => `${r[0]}<br>ULM score ${fmt(r[1])}`), hoverinfo: 'text', marker: {color: accent, size: 7}}],
      {shapes, margin: {l: 10, r: 10, t: 4, b: 34}, xaxis: axis({title: {text: 'ULM score'}, zeroline: true,
       zerolinecolor: css('--line')}), yaxis: axis({tickvals: names.map((n, i) => i), ticktext: names, ticks: '',
       showline: false})});
  }
  function drawGep() {
    const info = D.geps[gep];
    [...chips.children].forEach(b => b.setAttribute('aria-pressed', String(Number(b.textContent) === gep)));
    $('gep-note').textContent = `${info.cells.toLocaleString()} cells above ${D.cutoff}; highest cluster median ` +
      `${fmt(info.median)} (cluster ${info.cluster})` + (info.shown ? '' : ' — not in use');
    map($('gep-map'), `GEP_${gep}`, `GEP ${gep} usage`, false);
    [0, 1, 2].forEach(i => {
      const el = $(`gep-gene-${i}`);
      const row = info.genes[i];
      const values = row && C.expression[row[0]];
      if (!values) { Plotly.purge(el); el.textContent = ''; return; }
      draw(el, numericTrace(C.x, C.y, values, el, row[0]), Object.assign({title: {text: `<i>${row[0]}</i>` +
        (row[2] === null ? '' : ` · detected in ${row[2]}%`), font: {size: 12}}}, embeddingAxes()));
    });
    lollipop('gep-gobp', info.terms.gobp || []);
    lollipop('gep-collectri', info.terms.collectri || []);
    const table = $('gep-genes');
    table.replaceChildren();
    const head = table.createTHead().insertRow();
    ['rank', 'gene', 'score', '% detected'].forEach(t => { const th = document.createElement('th'); th.textContent = t; head.append(th); });
    const body = table.createTBody();
    info.genes.forEach((row, i) => {
      const tr = body.insertRow();
      [i + 1, row[0], fmt(row[1]), row[2] === null ? '' : row[2]].forEach(v => { tr.insertCell().textContent = v; });
    });
  }
  Report.onShow('geps', drawGep);

  // --- SuperPlots ------------------------------------------------------------------------------------------------
  const S = D.super;
  const chosen = {gep: S && D.shown[0], scope: 0};
  function superPanel(id, panel, title, ytitle, range) {
    const traces = [], bar = css('--text');
    panel.forEach((group, x) => group.violins.forEach(v => {
      const right = v.w.map(w => x + 0.4 * w), left = v.w.map(w => x - 0.4 * w).reverse();
      traces.push({type: 'scatter', mode: 'lines', x: [...right, ...left, right[0]], y: [...v.y, ...[...v.y].reverse(), v.y[0]],
        line: {color: v.c, width: 1}, hoverinfo: 'skip'});
    }));
    const points = panel.flatMap((group, x) => group.points.map(p => Object.assign({x: x + p.o}, p)));
    traces.push({type: 'scatter', mode: 'markers', x: points.map(p => p.x), y: points.map(p => p.y),
      text: points.map(p => [p.replicate && `${S.replicate}: ${p.replicate}`, p.batch && `${S.batch}: ${p.batch}`,
        `value ${fmt(p.y)}`, `${p.n.toLocaleString()} cells`].filter(Boolean).join('<br>')), hoverinfo: 'text',
      marker: {color: points.map(p => p.c), symbol: points.map(p => p.s), size: 9, line: {color: css('--bg'), width: 1}}});
    // mean over replicates and its SD, drawn after (over) the markers
    const lines = {x: [], y: []};
    panel.forEach((g, x) => {
      if (g.mean === null) return;
      lines.x.push(x - 0.24, x + 0.24, null); lines.y.push(g.mean, g.mean, null);
      if (g.sd !== null) {
        lines.x.push(x, x, null, x - 0.07, x + 0.07, null, x - 0.07, x + 0.07, null);
        lines.y.push(g.mean - g.sd, g.mean + g.sd, null, g.mean - g.sd, g.mean - g.sd, null, g.mean + g.sd, g.mean + g.sd, null);
      }
    });
    traces.push({type: 'scatter', mode: 'lines', x: lines.x, y: lines.y, line: {color: bar, width: 1.4}, hoverinfo: 'skip'});
    draw(id, traces, {title: {text: title, font: {size: 12}}, margin: {l: 50, r: 10, t: 26, b: 52},
      xaxis: axis({tickvals: S.groups.map((g, i) => i), range: [-0.6, S.groups.length - 0.4], ticks: '',
        ticktext: S.groups.map((g, i) => panel[i].n === null ? g : `${g}<br>n=${panel[i].n}`), tickfont: {size: 10},
        tickangle: 0}),
      yaxis: axis({title: {text: ytitle}, range})});
  }
  function drawSuper() {
    if (!S || !chosen.gep) return;
    const scopes = S.data[chosen.gep];
    const whisker = g => g.mean === null ? [] : [g.mean + (g.sd || 0)];
    const top = Math.max(0.05, ...scopes.flatMap(s => s.usage.flatMap(g => [...g.violins.flatMap(v => v.y),
      ...g.points.map(p => p.y), ...whisker(g)])));
    const data = scopes[chosen.scope];
    const topFraction = Math.max(1, ...scopes.flatMap(s => s.fraction.flatMap(whisker)));
    superPanel('super-usage', data.usage, 'usage per cell', 'usage', [0, top * 1.05]);
    superPanel('super-fraction', data.fraction, `fraction of cells with usage > ${D.cutoff}`, 'fraction', [0, topFraction * 1.05]);
  }
  if (S && D.shown.length) {
    Report.picker($('pick-super-gep'), D.shown.map(g => ({value: g, label: `GEP ${g}`})), chosen.gep,
      v => { chosen.gep = v; drawSuper(); });
    Report.picker($('pick-super-scope'), S.scopes.map((s, i) => ({value: i, label: s})), 0,
      v => { chosen.scope = v; drawSuper(); });
    const legend = $('super-legend');
    const title = document.createElement('span');
    title.textContent = `${S.legend_title}:`;
    legend.append(title);
    S.legend.forEach(([label, colour]) => {
      const item = document.createElement('span'), dot = document.createElement('i');
      dot.style.background = colour;
      item.append(dot, label);
      legend.append(item);
    });
    $('super-note').textContent = `Outlines: all cells. Markers: mean of each ${S.replicate || S.batch}` +
      (S.replicate && S.batch && S.replicate !== S.batch ? ` × ${S.batch}` : '') +
      (S.replicate ? `. Bar: mean over ${S.replicate} values; whiskers: SD, only for n ≥ 3. n counts ${S.replicate} values. No tests.`
                   : `. No replicate column: no n, mean or SD (${S.batch} values are technical).`) +
      ` Groups under ${D.min_cells} cells are left out.`;
  } else {
    $('super-note').textContent = 'SuperPlots need a replicate or batch column and at least one GEP in use.';
  }
  Report.onShow('super', drawSuper);

  // --- Heatmaps --------------------------------------------------------------------------------------------------
  const H = D.heatmaps;
  let view = 'cluster_age';
  const grey = () => D.missing[Report.theme()];
  // positions with a gap wherever the block changes
  function spaced(blocks, gap = 0.5) {
    let offset = 0;
    return blocks.map((b, i) => { if (i && b !== blocks[i - 1]) offset += gap; return i + offset; });
  }
  // one heatmap trace per run of a block, so blocks are separated by white space
  function blockTraces(z, blocks, ys, xs, hover, zmax) {
    const runs = [];
    blocks.forEach((b, i) => { if (!i || b !== blocks[i - 1]) runs.push([i, i + 1]); else runs[runs.length - 1][1] = i + 1; });
    return runs.flatMap(([a, b]) => {
      const rows = z.slice(a, b), y = ys.slice(a, b);
      const base = {type: 'heatmap', x: xs, y, showscale: false};
      return [
        Object.assign({}, base, {z: rows.map(r => r.map(v => v === null ? 1 : null)), colorscale: [[0, grey()], [1, grey()]],
          hoverinfo: 'skip'}),
        Object.assign({}, base, {z: rows, colorscale: ramp('heatmap'), zmin: 0, zmax, hoverongaps: false,
          text: hover.slice(a, b), hoverinfo: 'text'}),
      ];
    });
  }
  const colourbar = (zmax, title) => ({type: 'scatter', mode: 'markers', x: [null], y: [null], hoverinfo: 'skip',
    marker: {color: [0], cmin: 0, cmax: zmax, colorscale: ramp('heatmap'), showscale: true,
             colorbar: {thickness: 8, len: 0.5, y: 1, yanchor: 'top', outlinewidth: 0, title: {text: title, font: {size: 10}}}}});
  const ageStrip = (ages, y0, y1) => ages.map((a, i) => ({type: 'rect', xref: 'x', yref: 'paper', x0: i - 0.5, x1: i + 0.5,
    y0, y1, line: {width: 0}, fillcolor: H.age_colours[a] || grey()}));

  function singleHeatmap(host, data, rowLabels) {
    const el = document.createElement('div');
    el.className = 'plot';
    el.style.height = `${Math.max(host.clientHeight - 4, data.rows.length * 16 + 90)}px`;
    host.append(el);
    const ys = spaced(data.blocks), xs = data.geps.map(g => `GEP ${g}`);
    const hover = data.z.map((r, i) => r.map((v, j) => `${data.blocks[i]} ${data.rows[i]}<br>${xs[j]}: ` +
      (v === null ? `fewer than ${D.min_cells} cells` : `${fmt(v)}% of cells`)));
    const labels = data.rows.map((r, i) => data.blocks[i] ? `${data.blocks[i]} · ${r}` : r);
    draw(el, [...blockTraces(data.z, data.blocks, ys, xs, hover, 100), colourbar(100, '% cells')],
      {margin: {l: 10, r: 10, t: 6, b: 40}, xaxis: axis({ticks: '', showline: false}),
       yaxis: axis({autorange: 'reversed', tickvals: ys, ticktext: rowLabels ? rowLabels : labels, ticks: '', showline: false})});
  }
  function drawHeatmaps() {
    const host = $('heatmap-area');
    host.querySelectorAll('.js-plotly-plot').forEach(p => Plotly.purge(p));
    host.replaceChildren();
    const note = $('heatmap-note');
    note.textContent = `% of cells with usage > ${D.cutoff}, on a fixed 0–100 scale. Grey: fewer than ${D.min_cells} cells. ` +
      'Only GEPs in use.';
    if (view === 'by_cluster' || view === 'by_age') { singleHeatmap(host, H[view]); return; }
    if (view === 'cluster_age') {
      const G = H.cluster_age;
      const wrap = document.createElement('div');
      wrap.className = 'small-multiples';
      host.append(wrap);
      const ys = spaced(G.blocks);
      const height = Math.max(240, G.clusters.length * 15 + 80);
      G.geps.forEach(item => {
        const el = document.createElement('div');
        el.className = 'plot';
        el.style.height = `${height}px`;
        wrap.append(el);
      });
      G.geps.forEach((item, k) => {
        const hover = item.z.map((r, i) => r.map((v, j) => `${G.blocks[i]} cluster ${G.clusters[i]}, ${G.ages[j]}<br>` +
          (v === null ? `fewer than ${D.min_cells} cells` : `${fmt(v)}% of cells`)));
        const traces = blockTraces(item.z, G.blocks, ys, G.ages.map((a, i) => i), hover, 100);
        if (!k) traces.push(colourbar(100, '%'));
        draw(wrap.children[k], traces, {title: {text: `GEP ${item.gep}`, font: {size: 12}}, margin: {l: 40, r: 40, t: 24, b: 44},
          shapes: ageStrip(G.ages, -0.05, -0.015),
          xaxis: axis({tickvals: G.ages.map((a, i) => i), ticktext: G.ages, tickangle: -90, tickfont: {size: 9}, ticks: '',
            showline: false, range: [-0.5, G.ages.length - 0.5], ticklabelstandoff: 12}),
          yaxis: axis({autorange: 'reversed', tickvals: ys, ticks: '', showline: false, tickfont: {size: 9},
            ticktext: G.clusters.map((c, i) => G.blocks[i] ? `${G.blocks[i]} · ${c}` : c)})});
      });
      note.textContent += ' Rows are clusters, grouped by cell type.';
      return;
    }
    const G = H.genes;
    if (!G) { host.textContent = 'No gene heatmap for this run.'; return; }
    note.textContent = 'Log-normalised expression of each GEP\'s top genes by age, scaled to each gene\'s maximum. ' +
      'The number before a gene is its GEP. Grey: too few cells.';
    const wrap = document.createElement('div');
    wrap.className = 'small-multiples';
    host.append(wrap);
    const height = Math.max(260, G.genes.length * 13 + 110);
    // which GEPs each gene is a top-three gene of
    const owners = gene => D.shown.filter(g => D.geps[g].genes.slice(0, 3).some(r => r[0] === gene)).join(', ');
    const labels = G.genes.map(g => `${owners(g)} · <i>${g}</i>`);
    G.scopes.forEach(() => { const el = document.createElement('div'); el.className = 'plot'; el.style.height = `${height}px`; wrap.append(el); });
    G.scopes.forEach((scope, k) => {
      const hover = scope.z.map((r, i) => r.map((v, j) => `<i>${G.genes[i]}</i>, ${G.ages[j]}<br>` +
        (v === null ? 'too few cells' : `${fmt(scope.raw[i][j])} (max ${fmt(G.max[i])})`)));
      const ys = G.genes.map((g, i) => i);
      const traces = blockTraces(scope.z, G.genes.map(() => ''), ys, G.ages.map((a, i) => i), hover, 1);
      if (!k) traces.push(colourbar(1, 'of max'));
      draw(wrap.children[k], traces, {title: {text: scope.name, font: {size: 12}}, margin: {l: 70, r: 40, t: 24, b: 66},
        shapes: ageStrip(G.ages, -0.034, -0.008),
        xaxis: axis({tickvals: G.ages.map((a, i) => i), ticktext: G.ages, tickangle: -90, tickfont: {size: 9}, ticks: '',
          showline: false, range: [-0.5, G.ages.length - 0.5], ticklabelstandoff: 12}),
        yaxis: axis({autorange: 'reversed', tickvals: ys, ticktext: labels, ticks: '', showline: false,
          tickfont: {size: 9}})});
    });
  }
  Report.segmented($('heatmap-view'), v => { view = v; drawHeatmaps(); });
  Report.onShow('heatmaps', drawHeatmaps);

  // --- Dot plot --------------------------------------------------------------------------------------------------
  Report.onShow('dotplot', () => {
    const P = D.dotplot, el = $('dot-plot');
    if (!P) { el.textContent = D.dotplot_note; return; }
    const xs = spaced(P.gene_blocks, 1), ys = spaced(P.row_blocks, 0.6);
    const width = Math.max(el.parentElement.clientWidth, xs.length * 14 + 120);
    el.style.width = `${width}px`;
    el.style.height = `${Math.max(el.parentElement.clientHeight - 4, ys.length * 22 + 140)}px`;
    const x = [], y = [], size = [], colour = [], text = [];
    P.rows.forEach((row, i) => P.genes.forEach((gene, j) => {
      x.push(xs[j]); y.push(ys[i]); size.push(P.pct[i][j]); colour.push(P.scaled[i][j]);
      text.push(`<i>${gene}</i>, cluster ${row}<br>${fmt(P.pct[i][j])}% detected<br>mean ${fmt(P.mean[i][j])}`);
    }));
    const biggest = Math.min(16, (width - 120) / (xs[xs.length - 1] + 1) * 1.05);
    draw(el, [{type: 'scatter', mode: 'markers', x, y, text, hoverinfo: 'text', marker: {size, sizemode: 'area',
      sizeref: 2 * 100 / (biggest * biggest),     // so a dot of p % has diameter biggest * sqrt(p / 100), as in the key
      sizemin: 0, opacity: 1, color: colour, cmin: 0, cmax: 2.5, colorscale: ramp('embedding'),
      line: {width: 0}, colorbar: {thickness: 8, len: 0.4, y: 1, yanchor: 'top', outlinewidth: 0,
      title: {text: 'scaled', font: {size: 10}}}}, showlegend: false},
      // size key: dots of 25, 50 and 100 % at the same scale as the plot
      ...[25, 50, 100].map(p => ({type: 'scatter', mode: 'markers', x: [null], y: [null], name: `${p}%`, hoverinfo: 'skip',
        marker: {size: biggest * Math.sqrt(p / 100), color: css('--muted')}}))],
      {showlegend: true, legend: {x: 1.02, y: 0.45, yanchor: 'top', itemsizing: 'trace', title: {text: '% detected', font: {size: 10}}},
       margin: {l: 10, r: 90, t: 10, b: 80},
       xaxis: axis({tickvals: xs, ticktext: P.genes.map(g => `<i>${g}</i>`), tickangle: -90, tickfont: {size: 10}, ticks: '',
         showline: false}),
       yaxis: axis({autorange: 'reversed', tickvals: ys, ticktext: P.rows.map((r, i) => P.row_blocks[i] ?
         `${P.row_blocks[i]} · ${r}` : r), ticks: '', showline: false})});
  });

  Report.start();
})().catch(Report.fail);

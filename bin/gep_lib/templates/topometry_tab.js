// The TopOMetry tab, shared by the QC report and the analysis (cNMF) report. Self-contained: its own small helpers.
// Usage, after Plotly is loaded: TopoTab.init(D.topometry). Needs the panel from _shared.html.j2 (topometry_panel).
// Payload: gep_lib.qc.topometry().
const TopoTab = (() => {
  const $ = id => document.getElementById(id);
  const css = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;');
  const CONFIG = {responsive: false, displaylogo: false, modeBarButtonsToRemove: ['select2d', 'lasso2d', 'autoScale2d'],
                  toImageButtonOptions: {format: 'svg'}};
  const bullets = (id, items) => { $(id).innerHTML = items.filter(Boolean).map(s => `<li>${esc(s)}</li>`).join(''); };
  const layout = extra => Object.assign({paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)',
    font: {color: css('--text'), size: 12, family: css('--font')}, margin: {l: 56, r: 10, t: 28, b: 44}, showlegend: false,
    hoverlabel: {font: {size: 12, family: css('--font')}, bgcolor: css('--bg'), bordercolor: css('--line')}}, extra);
  const axis = extra => Object.assign({showgrid: false, zeroline: false, linecolor: css('--line'), linewidth: 1, ticks: 'outside',
    tickcolor: css('--line'), ticklen: 4, automargin: true}, extra);
  const draw = (el, traces, extra) => { el = typeof el === 'string' ? $(el) : el;
    Plotly.react(el, traces, layout(Object.assign({width: el.clientWidth, height: el.clientHeight}, extra)), CONFIG); };
  const blank = {visible: false};
  const map = (el, xy, colour, text, extra) => draw(el, [{type: 'scattergl', mode: 'markers', x: xy.x, y: xy.y, text,
    hoverinfo: 'text', marker: Object.assign({size: 2.5, opacity: 0.35}, colour)}],
    Object.assign({xaxis: blank, yaxis: Object.assign({scaleanchor: 'x'}, blank), margin: {l: 4, r: 4, t: 28, b: 4}}, extra));
  const catColour = c => ({color: c.codes.map(k => k < 0 ? css('--line') : c.colours[k])});
  const catText = c => c.codes.map(k => c.categories[k] ?? 'missing');
  const ramp = () => [[0, css('--panel')], [1, css('--accent')]];
  // UCL diverging: heritage blue low, purple high (the UCL diverging palette)
  const DIV = ['#166073', '#24a0bf', '#acefff', '#f7f7f7', '#ddbdff', '#993bff', '#361a54'];
  const diverging = () => DIV.map((c, i) => [i / (DIV.length - 1), c]);
  const median = v => { const s2 = v.filter(x => x !== null && isFinite(x)).sort((x, y) => x - y); return s2[Math.floor((s2.length - 1) / 2)]; };
  function buttons(id, items, onChange) {
    const host = $(id);
    host.innerHTML = items.map(([v, l], i) => `<button type="button" data-value="${esc(v)}" aria-pressed="${i === 0}">${esc(l)}</button>`).join('');
    let cur = items.length ? items[0][0] : null;
    Report.segmented(host, v => { cur = v; onChange(v); });
    return () => cur;
  }

  function init(T) {
    if (!T) return;
    const tpColour = buttons('tp-colour', [['cluster', T.cluster_label || 'cluster'], ...(T.removed ? [['removed', 'removed nuclei']] : []),
      ['ecc', 'local eccentricity']], () => Report.redraw());
    Report.onShow('topometry', () => {
      const E = T.evaluation, ix = name => E.header.indexOf(name), scores = ['PF1', 'PJS', 'SP'].filter(s => ix(s) >= 0);
      const reps = E.rows.map(r => r[ix('representation')]), kinds = E.rows.map(r => r[ix('kind')]);
      const used = [T.basis, T.projection].filter(Boolean).map(String);
      const isUsed = rep => used.some(u => rep === u || rep.toLowerCase() === u.toLowerCase().replace(/^x_/, ''));
      const local = scores.filter(x => x !== 'SP'), glob = scores.filter(x => x === 'SP');
    const label = r => isUsed(r) ? `<b><span style="color:${css('--accent')}">${r} (used)</span></b>` : r;
    // two row blocks (bases, 2-D maps) with white space between, three column blocks (local, global, mean)
    const groups = ['basis', 'map'].map(k => E.rows.map((r, i) => [r, i]).filter(([, i]) => kinds[i] === k)).filter(g => g.length);
    const n = groups.reduce((a, g) => a + g.length, 0), gap = 0.1, unit = (1 - gap * (groups.length - 1)) / n;
    let top = 1;
    const ydom = groups.map(g => { const d = [top - g.length * unit, top]; top = d[0] - gap; return d; });
    const cols = [[local, [0, 0.46], 'local'], [glob, [0.52, 0.71], 'global'], [['mean'], [0.79, 1], 'mean']];
    const traces = [], layoutAxes = {};
    // local and global colours: one range per column block over all rows (mean: 0-1 within each row block)
    const span = cs => { const all = E.rows.flatMap(r => cs.map(c => r[ix(c)])).filter(v => v != null); return [Math.min(...all), Math.max(...all)]; };
    const ranges = cols.map(([cs]) => cs[0] === 'mean' ? [0, 1] : span(cs));
    groups.forEach((g, gi) => {
      const ya = gi ? `y${gi + 1}` : 'y';
      layoutAxes[gi ? `yaxis${gi + 1}` : 'yaxis'] = axis({domain: ydom[gi], autorange: 'reversed', tickvals: g.map(([r]) => r[ix('representation')]),
        ticktext: g.map(([r]) => label(r[ix('representation')])), showline: false, ticks: ''});
      const means = g.map(([r]) => r[ix('mean')]), lo = Math.min(...means), hi = Math.max(...means);
      cols.forEach(([cs], ci) => {
        const z = cs[0] === 'mean' ? g.map(([r]) => [hi > lo ? (r[ix('mean')] - lo) / (hi - lo) : 1]) : g.map(([r]) => cs.map(c => r[ix(c)]));
        const zf = z.flat().filter(v => v != null), [zlo, zhi] = ranges[ci];
        const zp = Math.min(0.98, Math.max(0.02, (median(zf) - zlo) / Math.max(zhi - zlo, 1e-9))), hh = (DIV.length - 1) / 2;
        const zdiv = DIV.map((c, k) => [k <= hh ? zp * k / hh : zp + (1 - zp) * (k - hh) / hh, c]);
        traces.push({type: 'heatmap', x: cs, y: g.map(([r]) => r[ix('representation')]), z, xaxis: ci ? `x${ci + 1}` : 'x', yaxis: ya,
          zmin: zlo, zmax: zhi, colorscale: T.diverging ? zdiv : ramp(), showscale: false, text: g.map(([r]) => cs.map(c => r[ix(c)] == null ? '' : r[ix(c)].toFixed(3))), texttemplate: '%{text}',
          xgap: 2, ygap: 2, hovertemplate: '%{y}<br>%{x} %{text}<extra></extra>'});
      });
    });
    cols.forEach(([, dom], ci) => { layoutAxes[ci ? `xaxis${ci + 1}` : 'xaxis'] = axis({side: 'top', domain: dom, anchor: 'y', showline: false, ticks: ''}); });
    const sc = {size: 12, color: css('--muted'), variant: 'small-caps'};
    draw('tp-eval', traces, Object.assign(layoutAxes, {
      shapes: cols.map(([, dom]) => ({type: 'line', xref: 'paper', yref: 'paper', x0: dom[0], x1: dom[1], y0: 1.075, y1: 1.075,
        line: {color: css('--muted'), width: 1}})),
      annotations: cols.map(([, dom, t]) => ({text: t, x: (dom[0] + dom[1]) / 2, xanchor: 'center', xref: 'paper', y: 1.08, yref: 'paper', yanchor: 'bottom',
        showarrow: false, font: sc})).concat(groups.map((g, gi) => ({text: kinds[g[0][1]] === 'basis' ? 'bases' : '2-D maps',
        x: 0, xref: 'paper', xanchor: 'right', xshift: -6, y: ydom[gi][1], yref: 'paper', yanchor: 'bottom', showarrow: false, font: sc}))),
      margin: {l: 200, r: 10, t: 78, b: 10}}));
    bullets('tp-eval-note', ['One row = one representation. Top block: bases (high-dimensional). Bottom block: 2-D maps. Higher is better.',
        'Local scores (PF1, PJS): how well each nucleus keeps its nearest neighbours. Global score (SP): how well the overall shape is kept.',
        'Mean: the mean of PF1, PJS and SP. Rows are sorted by it within each block. Purple bold: the basis and map this run used.',
        'Colour is scaled separately for local, global and mean (mean: within each block), so compare colours only within a block.',
        T.diverging ? 'Colour: centred on the median of each column group in each block (white). Blue = below, purple = above.' : '']);
      if (T.eigen) {
      // TopOMetry's decay_plot (tg.eigenspectrum()): eigengap = number of positive eigenvalues if any are <= 0,
      // otherwise argmax of the first differences + 1
      const ev = T.eigen.eigenvalues, idx = ev.map((_, i) => i);
      const diff = ev.slice(1).map((v, i) => v - ev[i]);
      const npos = ev.filter(v => v > 0).length;
      const gap = npos === ev.length ? diff.indexOf(Math.max(...diff)) + 1 : npos;
      const vline = (xa, ya) => ({type: 'line', xref: xa, yref: ya + ' domain', x0: gap, x1: gap, y0: 0, y1: 1,
        line: {color: css('--text'), width: 1.2, dash: 'dash'}});
      draw('tp-id', [
        {type: 'scatter', mode: 'lines', x: idx, y: ev, line: {color: css('--accent'), width: 2}, name: 'eigenvalue',
         hovertemplate: 'eigenvector %{x}<br>eigenvalue %{y:.4f}<extra></extra>', showlegend: false},
        {type: 'scatter', mode: 'markers', x: idx.slice(0, -1), y: diff.map(Math.abs), xaxis: 'x2', yaxis: 'y2',
         marker: {color: css('--accent'), size: 5}, showlegend: false,
         hovertemplate: 'eigenvalue %{x}<br>|first difference| %{y:.2e}<extra></extra>'}],
        {xaxis: axis({title: 'eigenvectors', domain: [0, 0.44]}), yaxis: axis({title: 'eigenvalues'}),
         xaxis2: axis({title: 'eigenvalues', domain: [0.56, 1], anchor: 'y2'}),
         yaxis2: axis({title: 'first derivative (abs)', type: 'log', anchor: 'x2', dtick: 1, exponentformat: 'power'}),
         shapes: [vline('x', 'y'), vline('x2', 'y2')],
         title: {text: `Spectrum decay and eigengap (${gap})`, font: {size: 13}, x: 0.5, xanchor: 'center'},
         margin: {l: 64, r: 16, t: 34, b: 44}});
      bullets('tp-id-note', [`Left: the eigenvalues of the ${T.eigen.name} basis, largest first. Right: the absolute difference between neighbouring eigenvalues (log scale).`,
        `Dashed line: the eigengap (${gap}), by the rule of TopOMetry's eigenspectrum plot. ` + (npos === ev.length
          ? 'All eigenvalues are positive, so the eigengap is the largest first difference.'
          : `${ev.length - npos} eigenvalues are negative, so the eigengap is the number of positive eigenvalues.`),
        `The basis keeps ${T.eigen.n_components} components. A slow, smooth decay means many components carry signal.`,
        T.global_id ? `Global intrinsic dimension: ${Object.entries(T.global_id).map(([k, v]) => `${k} ${v}`).join(', ')}.` : '']);
    } else if (T.local_id) {
      const L = T.local_id;
      draw('tp-id', [{type: 'bar', x: L.edges.slice(0, -1), y: L.counts, marker: {color: css('--accent')},
        hovertemplate: 'local dimension %{x}<br>%{y:,} nuclei<extra></extra>'}],
        {bargap: 0, xaxis: axis({title: 'local intrinsic dimension (per nucleus)'}), yaxis: axis({title: 'nuclei'})});
      bullets('tp-id-note', [`Median local dimension: ${L.median}. Axis cut at the 99th percentile (${L.p99}).`,
        `Global estimates: ${Object.entries(T.global_id).map(([k, v]) => `${k} ${v}`).join(', ')}.`]);
    }
    const host = $('tp-maps'), mode = tpColour();
      if (!host.childElementCount) T.maps.forEach(() => { const d = document.createElement('div'); d.style.height = '280px'; host.append(d); });
      // eccentricity: one diverging scale for all maps, centred on the median over all maps; limits at the 1st/99th percentile
      const all = T.maps.flatMap(mp => mp.ecc || []).sort((x, y) => x - y), qa = f => all[Math.floor(f * (all.length - 1))];
      const ECC_MID = qa(0.5), ECC_LO = qa(0.01), ECC_HI = Math.max(qa(0.99), ECC_LO + 0.01), hd = (DIV.length - 1) / 2;
      const ep = Math.min(0.98, Math.max(0.02, (ECC_MID - ECC_LO) / (ECC_HI - ECC_LO)));
      const eccScale = DIV.map((c, k) => [k <= hd ? ep * k / hd : ep + (1 - ep) * (k - hd) / hd, c]);
      T.maps.forEach((mp, i) => {
        let colour, text;
        if (mode === 'ecc') { colour = {color: mp.ecc, colorscale: eccScale, cmin: ECC_LO, cmax: ECC_HI, colorbar: i === T.maps.length - 1 ? {thickness: 8, len: 0.7} : undefined, showscale: i === T.maps.length - 1};
          text = mp.ecc.map(v => `local eccentricity ${v}`); }
        else if (mode === 'removed') { colour = catColour(T.removed); text = catText(T.removed); }
        else { colour = catColour(T.colour); text = catText(T.colour); }
        map(host.children[i], mp, colour, text, {title: {text: `${isUsed(mp.name) ? '<b>' + mp.name + ' (used)</b>' : mp.name} · eccentricity ${T.eccentricity[mp.name]}`,
          font: {size: 12, color: isUsed(mp.name) ? css('--accent') : css('--text')}, x: 0.02}});
      });
      $('tp-legend').innerHTML = mode === 'removed' ? T.removed.categories.map((c, j) => `<span><i style="background:${T.removed.colours[j]}"></i>${esc(c)}</span>`).join('')
        : mode === 'ecc' ? `Local eccentricity, centred on the median of all maps (${ECC_MID.toFixed(2)}): <span style="color:${DIV[1]}">■</span> rounder than the median · <span style="color:${DIV[3]}">■</span> median · <span style="color:${DIV[5]}">■</span> more stretched` : '';
      bullets('tp-maps-note', ['One map per 2-D embedding. The same sample of nuclei in every map. Choose the colouring with the buttons.',
        ...(T.removed ? ['Removed nuclei: doublets, or the first outlier rule that removes the nucleus. Kept: grey.'] : []),
        `Local eccentricity: per nucleus, how stretched its ${T.k_ecc} nearest neighbours are on that map (0 = round, 1 = a line). Colour: blue = rounder than the median over all maps, purple = more stretched. Many purple nuclei mean the map draws cells as strings.`,
        'Number in the title: eccentricity of the whole map (0 = round cloud, near 1 = long and thin).']);
    });
  }
  return {init};
})();

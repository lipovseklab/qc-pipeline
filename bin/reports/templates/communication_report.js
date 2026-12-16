// The communication report. All numbers come from the JSON in #report-data (bin/communication_report.py,
// reports/communication_page.py). The replicate list chooses the run every tab shows; "research-backed only" (when
// the resource has evidence labels) and the Type list (when it has types) redraw every tab from those interactions.
// Shared helpers: Report.ui (base.js).
(async () => {
  await Report.library('plotly-gz');
  const D = JSON.parse(await Report.unpack('report-data'));
  const {$, css, esc, bullets, n0, axis, draw, DIV, buttons} = Report.ui;
  const HAS = D.has, C = Object.fromEntries(D.cols.map((c, i) => [c, i]));
  const opt = (sel, vals, first) => { sel.replaceChildren(...(first ? [new Option(first, '')] : []), ...vals.map(v => new Option(v, v))); };

  // --- the run shown: replicate, evidence and type view (views '<evidence>' or '<evidence>|<type>') ----------------
  let evidence = 'all';
  opt($('rep'), D.replicates);
  const R = () => D.per[$('rep').value];
  // a pathway with no edge in a view comes without its matrix (payload size): all zeros
  Object.values(D.per).forEach(r => Object.values(r.views).forEach(v => Object.values(v.pw || {}).forEach(p => {
    if (!p.m) p.m = r.groups.map(() => r.groups.map(() => 0)); })));
  const itype = () => HAS.type ? $('itype').value : '';
  const V = () => R().views[evidence + (itype() ? '|' + itype() : '')];
  const typeNote = () => itype() ? ` Type: ${itype()}.` : '';
  // the table holds the top N of each pairing over all types (rank_in_pairing) and inside each type (rank_in_type)
  const topNote = () => itype() ? ` Type ${itype()}: the top ${D.top_n} of its interactions in each pairing (rank_in_type).` : '';
  $('rep').addEventListener('change', () => { fillGroups(); Report.redraw(); });
  if (HAS.evidence) Report.segmented($('evidence'), v => { evidence = v; Report.redraw(); });
  if (HAS.type) $('itype').addEventListener('change', () => Report.redraw());
  // the group lists, each with its first option ('' = all; null = no such option); a list keeps its choice when it can
  const groupSelects = {'net-group': null, 'net-receiver': 'all receivers', 'dot-group': null, 'pw-group': 'all groups'};
  function fillGroups() {
    Object.entries(groupSelects).filter(([id]) => $(id)).forEach(([id, first]) => { const cur = $(id).value; opt($(id), R().groups, first);
      if ([...$(id).options].some(o => o.value === cur)) $(id).value = cur; });
  }
  fillGroups();
  const breakdown = (v, s, t) => `${v.counts[s][t]} edges` + (v.research ? `: ${v.research[s][t]} research-backed` : '')
    + (v.caveat[s][t] ? `, ${v.caveat[s][t]} with a caveat` : '');
  const purple = () => [[0, css('--bg')], [1, css('--accent')]];          // counts: 0 = background
  // edge counts: 0 = background; the top is at least 1, so a map with no edges is empty, not mid-purple
  // the largest value, at least `lo`; a loop, not Math.max(...xs), which fails on very long arrays (many groups)
  const maxOf = (xs, lo) => xs.reduce((a, b) => Math.max(a, b), lo);
  const countScale = m => ({colorscale: purple(), zmin: 0, zmax: maxOf(m.flat(), 1)});
  const magnitude = () => [[0, css('--accent-soft')], [1, css('--accent')]]; // dots: the lowest still shows
  const divScale = z => { const lim = maxOf(z.flat().filter(v => v !== null).map(Math.abs), 0.5);
    return {colorscale: DIV.map((c, i) => [i / (DIV.length - 1), c]), zmid: 0, zmin: -lim, zmax: lim}; };
  const log2 = (m, ok) => m.map((r, s) => r.map((v, t) => ok(s, t) && v > 0 ? Math.log2(v) : null));

  // --- Overview -----------------------------------------------------------------------------------------------
  function plainTable(id, head, rows, order) {
    const host = $(id), t = document.createElement('table');
    const tr = (cells, tag) => { const r = document.createElement('tr');
      cells.forEach(c => { const d = document.createElement(tag); d.textContent = typeof c === 'number' ? (Number.isInteger(c) ? n0(c) : c.toPrecision(3)) : c;
        if (typeof c === 'number') d.className = 'num'; r.append(d); }); return r; };
    const th = document.createElement('thead'); th.append(tr(head, 'th'));
    const tb = document.createElement('tbody'); rows.forEach(r => tb.append(tr(r, 'td')));
    t.append(th, tb); host.replaceChildren(t);
    Report.tableTools(host, {name: host.dataset.name, order, data: () => [head, rows]});
  }
  Report.onShow('overview', () => {
    bullets('ov-note', [
      `${D.replicates.length === 1 ? 'One LIANA+ run' : `One LIANA+ run per replicate (${D.replicates.length})`}. The replicate list at the top chooses the run every tab shows.`,
      `Edge rule: ${D.edge_rule}. Each run has its own cut-off (table below).`,
      'A group enters a run only with enough nuclei in that replicate (Methods). Runs with different groups are not fully comparable.',
      HAS.evidence ? '"Research-backed only" redraws every tab from the interactions with a research article behind them.' : null,
      HAS.type ? `The Type list (${D.types.join(', ')}) redraws every tab from the interactions of one type. Observed / expected is then within that type.` : 'No Type list: the interactions have no type in the resource, or only one.']);
    plainTable('ov-reps', D.rep_table.header, D.rep_table.rows, 'replicate');
    bullets('ov-groups-note', ['Nuclei with a label, per replicate. Groups below the size limit of a run are left out of it.']);
    plainTable('ov-groups', D.group_table.header, D.group_table.rows, 'group order of the label column');
  });

  // --- Network: a circle of groups; line width = observed / expected (log2) or edges ---------------------------
  // top: each sender's strongest share of its pairings; top_in: each receiver's (or the chosen receiver's)
  const net = {view: 'top', weight: 'both'};
  Report.segmented($('net-view'), v => { net.view = v; Report.redraw(); });
  Report.segmented($('net-weight'), v => { net.weight = v; Report.redraw(); });
  ['net-group', 'net-receiver'].forEach(id => $(id).addEventListener('change', () => Report.redraw()));
  Report.onShow('network', () => {
    const r = R(), v = V(), G = r.groups, n = G.length, ratio = net.weight === 'both';
    const rcv = net.view === 'top_in' ? G.indexOf($('net-receiver').value) : -1;
    const single = net.view === 'sends' || net.view === 'receives' || rcv >= 0;
    const W = ratio ? v.both : v.counts, grp = rcv >= 0 ? rcv : G.indexOf($('net-group').value);
    const inward = net.view === 'receives' || net.view === 'top_in';
    $('net-group').disabled = !(net.view === 'sends' || net.view === 'receives');
    $('net-receiver').disabled = net.view !== 'top_in';
    const ang = G.map((g, i) => Math.PI / 2 - 2 * Math.PI * i / n), X = ang.map(Math.cos), Y = ang.map(Math.sin);
    const smax = Math.max(...r.size), size = r.size.map(s => 12 + 28 * Math.sqrt(s / smax));
    const strongest = es => { if (!es.length) return es;
      const k = Math.max(1, Math.ceil(D.top_share * es.length)), cut = es.map(e => e[2]).sort((a, b) => b - a)[k - 1];
      return es.filter(e => e[2] >= cut); };   // ties at the cut-off are kept
    // the pairings of group a: what it sends (out) or what it receives, as [sender, receiver, weight]
    const edges = (a, out) => { const es = [];
      for (let b = 0; b < n; b++) { const [s, t] = out ? [a, b] : [b, a]; if (v.counts[s][t] > 0) es.push([s, t, W[s][t] ?? 0]); }
      return es; };
    let sel = [];
    for (let s = 0; s < n; s++) {
      if (net.view === 'top_in') { if (rcv < 0 || s === rcv) sel.push(...strongest(edges(s, false))); continue; }
      const row = edges(s, true);
      if (net.view === 'top') sel.push(...strongest(row));
      else if (net.view === 'all') sel.push(...row);
      else if (net.view === 'sends' && s === grp) sel.push(...row);
      else if (net.view === 'receives') sel.push(...row.filter(e => e[1] === grp));
    }
    const tw = w => ratio ? Math.max(Math.log2(w), 0) : w, wmax = maxOf(sel.map(e => tw(e[2])), 1e-9);
    const top4 = new Set(sel.slice().sort((a, b) => b[2] - a[2]).slice(0, 4).map(e => e[0] + ',' + e[1]));
    const ranked = net.view === 'top' || net.view === 'top_in';
    const grey = e => ratio ? (!ranked && e[2] <= 1) : (single && !ranked && !top4.has(e[0] + ',' + e[1]));
    const pairs = new Set(sel.map(e => e[0] + ',' + e[1])), ann = [], hx = [], hy = [], ht = [];
    const loops = {x: [], y: [], size: [], color: [], width: [], text: []};
    sel.sort((a, b) => grey(b) - grey(a));          // grey first, coloured on top
    for (const e of sel) {
      const [s, t, w] = e, lw = 0.6 + 7 * tw(w) / wmax, col = grey(e) ? 'rgba(150,150,150,0.5)' : r.colour[s];
      const label = `${esc(G[s])} → ${esc(G[t])}<br>${ratio ? '×' + w.toFixed(2) + ' of expected<br>' : ''}${breakdown(v, s, t)}`;
      if (s === t) { loops.x.push(X[s]); loops.y.push(Y[s]); loops.size.push(size[s] + 16); loops.color.push(col); loops.width.push(lw); loops.text.push(label); continue; }
      let dx = X[t] - X[s], dy = Y[t] - Y[s]; const L = Math.hypot(dx, dy); dx /= L; dy /= L;
      const off = pairs.has(t + ',' + s) ? 0.025 : 0, px = -dy * off, py = dx * off;
      const x0 = X[s] + dx * 0.06 + px, y0 = Y[s] + dy * 0.06 + py, x1 = X[t] - dx * 0.08 + px, y1 = Y[t] - dy * 0.08 + py;
      ann.push({x: x1, y: y1, ax: x0, ay: y0, xref: 'x', yref: 'y', axref: 'x', ayref: 'y', showarrow: true, arrowhead: 2,
        arrowsize: Math.min(1.6, Math.max(0.5, 2.4 / lw)), arrowwidth: lw, arrowcolor: col, opacity: 0.85, text: ''});
      hx.push(x0 + (x1 - x0) * 0.6); hy.push(y0 + (y1 - y0) * 0.6); ht.push(label);
    }
    const labels = G.map((g, i) => { let t = esc(g);
      if (single) { const e = sel.find(x => (inward ? x[0] : x[1]) === i && !grey(x));
        if (e) t += ` <b>${ratio ? '×' + e[2].toFixed(2) : ''} (${v.counts[e[0]][e[1]]})</b>`; }
      return t; });
    const hide = {visible: false, range: [-1.35, 1.35]};
    draw('net', [
      {x: hx, y: hy, text: ht, mode: 'markers', hoverinfo: 'text', marker: {size: 12, opacity: 0}, type: 'scatter'},
      {x: loops.x, y: loops.y, text: loops.text, mode: 'markers', hoverinfo: 'text', type: 'scatter',
       marker: {symbol: 'circle-open', size: loops.size, color: loops.color, line: {width: loops.width, color: loops.color}}},
      {x: X, y: Y, mode: 'markers', type: 'scatter', hoverinfo: 'text',
       text: G.map((g, i) => `${esc(g)}: ${n0(r.size[i])} nuclei; sends ${v.counts[i].reduce((a, b) => a + b, 0)}, receives ${v.counts.reduce((a, x) => a + x[i], 0)}`),
       marker: {size, color: r.colour, line: {width: G.map((g, i) => single && i === grp ? 3 : 0), color: css('--text')}}},
      {x: X.map(x => x * 1.17), y: Y.map(y => y * 1.17), text: labels, mode: 'text', type: 'scatter', hoverinfo: 'skip',
       textposition: X.map(x => x > 0.1 ? 'middle right' : x < -0.1 ? 'middle left' : 'middle center')}],
      {annotations: ann, margin: {l: 0, r: 0, t: 0, b: 0}, xaxis: hide, yaxis: Object.assign({scaleanchor: 'x'}, hide), hovermode: 'closest'});
    const pct = `${+(D.top_share * 100).toPrecision(3)}%`;
    const what = {top: `the strongest ${pct} of each sender's pairings (${sel.length} pairings)`, all: `all ${sel.length} pairings`,
      top_in: rcv >= 0 ? `the strongest ${pct} of the pairings that ${G[rcv]} receives (${sel.length} pairings)` : `the strongest ${pct} of each receiver's pairings (${sel.length} pairings)`,
      sends: `what ${G[grp]} sends`, receives: `what ${G[grp]} receives`}[net.view];
    bullets('net-note', [`Shown: ${what}. Replicate: ${$('rep').value}.${typeNote()}`,
      `Line width: ${ratio ? 'log2 of observed / expected (thinnest = ×1)' : 'number of edges'}. Arrows point from sender to receiver.`,
      'Node size: nuclei in the group. Ring: signals within the group.',
      ratio && !ranked ? 'Grey: at or below expected.' : null,
      net.view === 'top_in' ? `Strongest: by ${ratio ? 'observed / expected' : 'edges'}; ties at the cut-off are kept. Line colour: the sender.` : null,
      single ? (ranked ? `Labels: every sender shown (${ratio ? '×ratio, ' : ''}number of edges).`
        : ratio ? 'Labels: every partner above expected (×ratio, number of edges).' : 'The four strongest partners are coloured and labelled.') : null,
      HAS.uptake ? 'Uptake receptors are left out (Heatmaps tab).' : null]);
  });

  // --- Heatmaps ------------------------------------------------------------------------------------------------
  function heat(id, G, z, text, title, extra) {
    draw(id, [Object.assign({z, x: G, y: G, text, hoverinfo: 'text', type: 'heatmap', xgap: 1, ygap: 1}, extra)],
      {title: {text: title, font: {size: 13}, x: 0.01}, margin: {l: 10, b: 10, t: 34, r: 10},
       xaxis: axis({tickangle: -60, title: {text: 'receiver'}}), yaxis: axis({autorange: 'reversed', title: {text: 'sender'}})});
  }
  // observed / expected of a part (pathway, uptake): part total x sender's share x receiver's share of all edges
  function oe(m, v) {
    const tot = v.counts.flat().reduce((a, b) => a + b, 0), mt = m.flat().reduce((a, b) => a + b, 0);
    const rs = v.counts.map(r => r.reduce((a, b) => a + b, 0) / tot), cs = v.counts[0].map((_, t) => v.counts.reduce((a, r) => a + r[t], 0) / tot);
    return m.map((r, s) => r.map((x, t) => x > 0 && rs[s] * cs[t] > 0 ? x / (mt * rs[s] * cs[t]) : null));
  }
  Report.onShow('heatmaps', () => {
    const r = R(), v = V(), G = r.groups;
    const txt = G.map((g, s) => G.map((h, t) => `${esc(G[s])} → ${esc(G[t])}<br>×${(v.both[s][t] ?? 0).toFixed(2)} of expected<br>${breakdown(v, s, t)}`));
    const lz = log2(v.both, (s, t) => v.counts[s][t] > 0);
    heat('heat-both', G, lz, txt, 'observed / expected (log2)', divScale(lz));
    heat('heat-count', G, v.counts, txt, 'edges per sender → receiver', countScale(v.counts));
    if (HAS.uptake && v.uptake) {
      const ut = G.map((g, s) => G.map((h, t) => `${esc(G[s])} → ${esc(G[t])}<br>${v.uptake[s][t]} uptake edges`));
      const uz = oe(v.uptake, v).map(row => row.map(x => x === null ? null : Math.log2(x)));
      heat('heat-up-both', G, uz, ut, 'uptake receptors: observed / expected (log2)', divScale(uz));
      heat('heat-up', G, v.uptake, ut, 'uptake receptors: edges', countScale(v.uptake));
    }
    bullets('heat-note', [`Rows send, columns receive.${typeNote()}`,
      `Edge: one ligand–receptor interaction between a sender and a receiver that passes the edge rule (${D.edge_rule}; Methods). The edges heatmap counts them for each sender → receiver.`,
      'Observed / expected: edges × overall mean / (sender mean × receiver mean). Heritage blue = fewer than expected, purple = more, white = as expected. Empty = no edge.',
      HAS.uptake ? 'Uptake observed / expected: uptake edges / (all uptake edges × the sender\'s share × the receiver\'s share of the signalling edges). Empty = no uptake edge, or a group with no signalling edges (no expected value); the uptake count heatmap shows the edges.' : null,
      HAS.uptake ? 'Uptake receptors (receptor class "uptake", e.g. scavenger and cargo receptors) are counted apart: they take up their ligand rather than signal.' : null]);
  });

  // --- Pathways ------------------------------------------------------------------------------------------------
  if (HAS.pathway) {
    // Left: one pathway (heatmap, pairs). Right: every listed pathway as a bar (the same list in every replicate and
    // view), clickable. "Edges of" counts the bars for one group (sends or receives); Sort by only sorts the bars.
    let dir = 'sends', scale = 'both';
    Report.segmented($('pw-dir'), x => { dir = x; Report.redraw(); });
    Report.segmented($('pw-scale'), x => { scale = x; Report.redraw(); });
    ['pw-group', 'pw-order', 'pw'].forEach(id => $(id).addEventListener('change', () => Report.redraw()));
    Report.onShow('pathways', () => {
      const r = R(), v = V(), G = r.groups, gi = G.indexOf($('pw-group').value), cur = $('pw').value;
      $('pw-dir').style.display = gi < 0 ? 'none' : '';          // .segmented sets display, so not hidden
      const count = p => gi < 0 ? v.pw[p].n
        : dir === 'sends' ? v.pw[p].m[gi].reduce((a, b) => a + b, 0) : v.pw[p].m.reduce((a, row) => a + row[gi], 0);
      // "size" with a group chosen: by that group's edges (sends or receives), not the view's totals; ties keep the
      // view's size order
      const sorted = v.orders[$('pw-order').value], list = sorted.map(p => [p, count(p)]);
      if ($('pw-order').value === 'size' && gi >= 0) list.sort((a, b) => b[1] - a[1]);
      if ($('pw').options.length !== sorted.length || [...$('pw').options].some(o => !v.pw[o.value]))
        $('pw').replaceChildren(...[...sorted].sort().map(p => new Option(p, p)));
      $('pw').value = v.pw[cur] ? cur : sorted[0];
      const name = $('pw').value, p = v.pw[name];
      if (!p) { bullets('pw-info', [`No pathway has at least ${D.min_pathway} edges in any replicate.`]);
        Plotly.purge($('pw-heat')); Plotly.purge($('pw-bar')); $('pw-lr').replaceChildren(); return; }
      bullets('pw-info', [p.n ? `${name}: ${p.n} edges. Median specificity_rank ${p.median.toPrecision(2)}. Edges per ligand-receptor pair: ${p.breadth}.${typeNote()}`
        : `${name}: no edge in this replicate and view.${typeNote()}`,
        'Observed / expected: the pathway\'s edges / (its total × the sender\'s share × the receiver\'s share of the signalling edges). Empty = no edge, or no expected value.',
        p.n ? 'Top ligand-receptor pairs (edges); faded = weaker evidence, orange = a caveat:' : null]);
      $('pw-lr').replaceChildren(...p.lr.map(([x, res, cav]) => { const li = document.createElement('li'); li.textContent = x;
        li.className = (res ? '' : 'weak') + (cav ? ' cav' : ''); return li; }));
      const txt = G.map((g, s) => G.map((h, t) => `${esc(G[s])} → ${esc(G[t])}<br>${p.m[s][t]} ${esc(name)} edges`));
      if (scale === 'both') { const z = oe(p.m, v).map(row => row.map(x => x === null ? null : Math.log2(x)));
        heat('pw-heat', G, z, txt, `${name}: observed / expected (log2)`, divScale(z)); }
      else heat('pw-heat', G, p.m, txt, `${name}: edges`, countScale(p.m));
      bullets('pw-bar-note', [`Every pathway with at least ${D.min_pathway} edges in at least one replicate (${list.length}). Click a bar to open it.`,
        gi < 0 ? 'Bars: the edges of each pathway in this replicate and view.' : `Bars: the edges that ${G[gi]} ${dir}.`]);
      const show = [...list].reverse(), on = css('--accent'), off = css('--muted');
      $('pw-bar').style.height = `${Math.max(300, list.length * 18 + 70)}px`;
      draw('pw-bar', [{type: 'bar', orientation: 'h', x: show.map(x => x[1]), y: show.map(x => x[0]),
        marker: {color: show.map(x => x[0] === name ? on : off)}, hovertemplate: '%{y}: %{x} edges<extra></extra>'}],
        {margin: {l: 10, r: 10, t: 10, b: 40}, bargap: 0.25, xaxis: axis({title: {text: 'edges'}, rangemode: 'tozero'}),
         yaxis: axis({automargin: true, tickfont: {size: 11}, ticktext: show.map(x => x[0] === name ? `<b>${esc(x[0])}</b>` : esc(x[0])),
           tickvals: show.map(x => x[0])})});
      $('pw-bar').removeAllListeners && $('pw-bar').removeAllListeners('plotly_click');
      $('pw-bar').on('plotly_click', e => { $('pw').value = e.points[0].y; Report.redraw(); });
    });
  }

  // --- Dot plot: one group's top ligand-receptor pairs with each partner -----------------------------------------
  let dotDir = 'sends';
  Report.segmented($('dot-dir'), x => { dotDir = x; Report.redraw(); });
  ['dot-group', 'dot-n'].forEach(id => $(id).addEventListener('change', () => Report.redraw()));
  const research = row => !HAS.evidence || row[C.evidence] === 'research';
  const rowsNow = () => D.table.filter(row => row[C.replicate] === $('rep').value && (evidence === 'all' || research(row))
    && (itype() ? row[C.type] === itype() && row[C.rank_in_type] <= D.top_n : row[C.rank_in_pairing] <= D.top_n));
  Report.onShow('dot', () => {
    const G = R().groups, g = $('dot-group').value, send = dotDir === 'sends', k = +$('dot-n').value, cav = css('--caveat') || '#E36C2A';
    const rows = rowsNow().filter(row => (send ? row[C.source] : row[C.target]) === g);
    const lr = row => `${row[C.ligand]} → ${row[C.receptor]}`, best = {};
    rows.forEach(row => { best[lr(row)] = Math.min(best[lr(row)] ?? 1, row[C.specificity_rank]); });
    const keep = Object.keys(best).sort((a, b) => best[a] - best[b]).slice(0, k), ks = new Set(keep);
    const rr = rows.filter(row => ks.has(lr(row))), partner = row => send ? row[C.target] : row[C.source];
    const sp = rr.map(row => -Math.log10(Math.max(row[C.specificity_rank], 1e-6))), spm = Math.max(1e-9, ...sp);
    const hasCav = rr.map(row => !!row[C.caveat]);
    $('dot').style.height = `${Math.max(420, keep.length * 26 + 260)}px`;     // about 26 px per pair: dots do not overlap
    draw('dot', [{type: 'scatter', mode: 'markers', x: rr.map(partner), y: rr.map(lr),
      marker: {size: sp.map(x => 6 + 17 * x / spm), color: rr.map(row => 1 - row[C.magnitude_rank]), colorscale: magnitude(), cmin: 0, cmax: 1,
               colorbar: {title: {text: 'magnitude'}, thickness: 12}, opacity: rr.map(row => research(row) ? 1 : 0.45),
               line: {width: hasCav.map(c => c ? 2.5 : 0.5), color: hasCav.map(c => c ? cav : css('--line'))}},
      text: rr.map(row => `${esc(row[C.source])} → ${esc(row[C.target])}<br>${esc(lr(row))}${C.pathway !== undefined ? ' (' + esc(row[C.pathway]) + ')' : ''}` +
        `<br>specificity_rank ${row[C.specificity_rank]}, magnitude_rank ${row[C.magnitude_rank]}<br>rank in pairing ${row[C.rank_in_pairing]}${itype() ? `, rank in type ${row[C.rank_in_type]}` : ''}` +
        (HAS.evidence ? `<br>evidence: ${esc(row[C.evidence])}` : '') + (row[C.caveat] ? `<br>caveat: ${esc(row[C.caveat_detail])}` : '') +
        `<br>edge in ${row[C.edge_in]} of ${row[C.tested_in]} replicates`), hoverinfo: 'text'}],
      {title: {text: `${g} ${send ? 'sends to' : 'receives from'} (replicate ${$('rep').value}${itype() ? ', ' + itype() : ''})`, font: {size: 13}, x: 0.01},
       margin: {l: 10, b: 10, t: 34, r: 10},
       xaxis: axis({categoryorder: 'array', categoryarray: G, tickangle: -60}), yaxis: axis({categoryorder: 'array', categoryarray: keep.slice().reverse()})});
    $('dot-legend').textContent = '';
    bullets('dot-note', [`Rows: ${g}'s ${keep.length} ligand-receptor pairs with the best specificity_rank, from the top ${D.top_n} of each pairing.${topNote()}`,
      'Size: specificity (−log10 specificity_rank). Colour: magnitude (1 − magnitude_rank).',
      HAS.evidence ? `Faded: weaker evidence (${D.weak.join(', ') || 'none'}).` : null,
      'Orange outline: a caveat (hover for the reason).']);
  });

  // --- Table: top N per pairing, every replicate ---------------------------------------------------------------
  const filters = ['t-source', 't-target', 't-pathway'].filter(id => $(id));
  const colOf = {'t-source': 'source', 't-target': 'target', 't-pathway': 'pathway'};
  filters.forEach(id => { opt($(id), [...new Set(D.table.map(row => row[C[colOf[id]]]))].filter(Boolean).sort(), 'all');
    $(id).addEventListener('change', () => Report.redraw()); });
  $('t-edges').addEventListener('change', () => Report.redraw());
  const NUM = new Set(['rank_in_pairing', 'rank_in_type', 'specificity_rank', 'magnitude_rank', 'edge_in', 'top_n_in', 'tested_in'].map(c => C[c]));
  const SHOWN = D.cols.map((c, i) => i).filter(i => D.cols[i] !== 'caveat_detail');
  let sortCol = null, sortDir = 1;
  Report.onShow('table', () => {
    let rows = rowsNow().filter(row => filters.every(id => !$(id).value || row[C[colOf[id]]] === $(id).value)
      && (!$('t-edges').checked || row[C.edge] === 'yes'));
    if (sortCol !== null) rows = rows.slice().sort((a, b) => sortDir * (NUM.has(sortCol) ? a[sortCol] - b[sortCol] : String(a[sortCol]).localeCompare(String(b[sortCol]))));
    const host = $('t-table'), t = document.createElement('table'), head = document.createElement('tr');
    SHOWN.forEach(i => { const th = document.createElement('th'); th.className = 'sortable';
      th.textContent = D.cols[i] + (sortCol === i ? (sortDir > 0 ? ' ▲' : ' ▼') : '');
      th.addEventListener('click', () => { sortDir = sortCol === i ? -sortDir : 1; sortCol = i; Report.redraw(); }); head.append(th); });
    const thead = document.createElement('thead'); thead.append(head);
    const tbody = document.createElement('tbody');
    rows.slice(0, 500).forEach(row => { const tr = document.createElement('tr');
      if (!research(row)) tr.className = 'weak';
      if (row[C.caveat]) tr.classList.add('cav');
      SHOWN.forEach(i => { const td = document.createElement('td'); td.textContent = row[i];
        if (NUM.has(i)) td.className = 'num'; if (i === C.caveat && row[i]) td.title = row[C.caveat_detail]; tr.append(td); });
      tbody.append(tr); });
    t.append(thead, tbody); host.replaceChildren(t);
    Report.tableTools(host, {name: `communication_top${D.top_n}_${$('rep').value}` + (evidence === 'all' ? '' : '_research') + (itype() ? '_type-' + D.type_files[itype()] : ''), order: "LIANA's rank (specificity_rank, then magnitude_rank)",
      reset: () => { sortCol = null; Report.redraw(); }, data: () => [D.cols, rows]});
    bullets('t-note', [`Top ${D.top_n} interactions of each sender → receiver pairing (ties kept), replicate ${$('rep').value}.${topNote()} ${n0(rows.length)} rows${rows.length > 500 ? '; the first 500 are shown, downloads hold all' : ''}.`,
      'Every interaction of every replicate: tables/interactions.csv.gz. Edges by sender group: the Excel workbook.',
      'edge_in / tested_in: in how many replicates it is an edge, of those that tested both groups (with the same comparison value, when compare_within is set: by the subset, else by communication_compare_within). replication "not replicated": only one replicate tested both groups.',
      HAS.evidence ? 'Faded rows: weaker evidence. Orange: a caveat (hover the caveat cell for the reason).' : 'Orange: a caveat (hover the caveat cell for the reason).']);
  });

  Report.start();
})().catch(e => Report.fail(e));

// Generic parts of the report layout: theme switch, tabs, and a searchable grouped dropdown.
// The address can open a tab (and a sub-tab) and a theme: report.html#programmes, #programmes/usage or #programmes,dark.
// `Report.onShow(tab, draw)` registers what draws a tab; it runs when the tab is shown, and again after a theme change
// or a window resize.
const Report = (() => {
  const drawers = {};
  let current = null;
  const root = document.documentElement;
  const stored = (() => { try { return localStorage.getItem('report-theme'); } catch (e) { return null; } })();
  const system = window.matchMedia('(prefers-color-scheme: dark)');
  let chosen = stored;

  function theme() { return root.dataset.theme || 'light'; }
  function applyTheme() {
    root.dataset.theme = chosen || (system.matches ? 'dark' : 'light');
    redraw();
  }
  function redraw() { if (current && drawers[current]) requestAnimationFrame(drawers[current]); }
  function show(tab) {
    // browsers allow only a limited number of WebGL plots at once: free those of the tab being left
    if (current && current !== tab) {
      document.querySelectorAll(`#panel-${current} .js-plotly-plot`).forEach(plot => Plotly.purge(plot));
    }
    current = tab;
    document.querySelectorAll('[role="tab"]').forEach(b => b.setAttribute('aria-selected', String(b.dataset.tab === tab)));
    document.querySelectorAll('[role="tabpanel"]').forEach(p => { p.hidden = p.id !== `panel-${tab}`; });
    redraw();
  }
  function onShow(tab, draw) { drawers[tab] = draw; }

  // text stored as base64 of its gzip in the element `id`
  async function unpack(id) {
    const bytes = Uint8Array.from(atob(document.getElementById(id).textContent.trim()), c => c.charCodeAt(0));
    const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
    return new Response(stream).text();
  }
  async function library(id) {
    const script = document.createElement('script');
    script.textContent = await unpack(id);
    document.head.append(script);
  }
  function fail(error) {
    const message = document.getElementById('loading');
    message.textContent = 'This report could not be opened. It needs a browser from 2023 or later ' +
      `(Chrome, Edge, Firefox or Safari). ${error}`;
    message.hidden = false;
  }

  function start() {
    document.getElementById('loading').hidden = true;
    document.querySelectorAll('[role="tab"]').forEach(b => b.addEventListener('click', () => show(b.dataset.tab)));
    document.getElementById('theme-toggle').addEventListener('click', () => {
      chosen = theme() === 'dark' ? 'light' : 'dark';
      try { localStorage.setItem('report-theme', chosen); } catch (e) { /* private window: not remembered */ }
      applyTheme();
    });
    system.addEventListener('change', () => { if (!chosen) applyTheme(); });
    const figs = document.getElementById('figures-download');
    if (figs) figs.addEventListener('click', () => figures(figs).catch(e => fail(e)));
    let timer;
    window.addEventListener('resize', () => { clearTimeout(timer); timer = setTimeout(redraw, 150); });
    const [path, wanted] = location.hash.slice(1).split(',');
    const tab = (path || '').split('/')[0];
    if (wanted === 'light' || wanted === 'dark') chosen = wanted;
    const tabs = [...document.querySelectorAll('[role="tab"]')].map(b => b.dataset.tab);
    current = tabs[0];
    applyTheme();
    show(tabs.includes(tab) ? tab : tabs[0]);
  }

  // options: [{value, label, group}]; returns {get, set}
  function picker(host, options, value, onChange) {
    const wrap = document.createElement('span');
    wrap.className = 'picker';
    const button = document.createElement('button');
    button.type = 'button';
    button.setAttribute('aria-haspopup', 'listbox');
    const menu = document.createElement('div');
    menu.className = 'menu';
    menu.hidden = true;
    const search = document.createElement('input');
    search.type = 'search';
    search.placeholder = 'Search…';
    search.setAttribute('aria-label', 'Search the list');
    const list = document.createElement('ul');
    list.setAttribute('role', 'listbox');
    menu.append(search, list);
    wrap.append(button, menu);
    host.replaceChildren(wrap);

    let selected = value;
    let visible = [];
    let active = 0;
    const label = v => (options.find(o => o.value === v) || {label: v}).label;

    function fill() {
      const words = search.value.trim().toLowerCase();
      visible = options.filter(o => `${o.label} ${o.group || ''}`.toLowerCase().includes(words));
      active = Math.min(active, Math.max(visible.length - 1, 0));
      list.replaceChildren();
      let group = null;
      visible.forEach((o, i) => {
        if (o.group && o.group !== group) {
          group = o.group;
          const head = document.createElement('li');
          head.className = 'group';
          head.textContent = group;
          list.append(head);
        }
        const item = document.createElement('li');
        item.className = 'option' + (i === active ? ' active' : '');
        item.setAttribute('role', 'option');
        item.setAttribute('aria-selected', String(o.value === selected));
        item.textContent = o.label;
        item.addEventListener('mousedown', e => { e.preventDefault(); choose(o.value); });
        list.append(item);
      });
    }
    function open(state) {
      menu.hidden = !state;
      if (state) { search.value = ''; active = Math.max(options.findIndex(o => o.value === selected), 0); fill(); search.focus(); }
    }
    function set(v) { selected = v; button.textContent = label(v); }
    function choose(v) { set(v); open(false); button.focus(); onChange(v); }

    button.addEventListener('click', () => open(menu.hidden));
    search.addEventListener('input', () => { active = 0; fill(); });
    search.addEventListener('keydown', e => {
      if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
        e.preventDefault();
        active = (active + (e.key === 'ArrowDown' ? 1 : -1) + visible.length) % Math.max(visible.length, 1);
        fill();
        const el = list.querySelector('.active');
        if (el) el.scrollIntoView({block: 'nearest'});
      } else if (e.key === 'Enter' && visible[active]) {
        e.preventDefault();
        choose(visible[active].value);
      } else if (e.key === 'Escape') { open(false); button.focus(); }
    });
    // closes the menu on a click outside; removed once this picker is replaced (pickers are rebuilt)
    const outside = e => {
      if (!wrap.isConnected) { document.removeEventListener('mousedown', outside); return; }
      if (!wrap.contains(e.target)) menu.hidden = true;
    };
    document.addEventListener('mousedown', outside);
    set(value);
    // setOptions: a new list (the current value is kept; set() another one if it left the list)
    return {get: () => selected, set, setOptions: o => { options = o; }};
  }

  function segmented(host, onChange) {
    host.querySelectorAll('button').forEach(b => b.addEventListener('click', () => {
      host.querySelectorAll('button').forEach(o => o.setAttribute('aria-pressed', String(o === b)));
      onChange(b.dataset.value);
    }));
  }

  // --- table downloads: CSV, and Excel as a minimal .xlsx (stored zip, inline strings; no library needed) -----------
  // Saving: inside the claude.ai artifact viewer through its downloads capability; elsewhere a plain browser download.
  const dl = window.claude && window.claude.use ? window.claude.use('downloads').catch(() => null) : Promise.resolve(null);
  async function save(name, blob) {
    const d = await dl;
    if (d) { try { await d.save({filename: name, data: blob}); } catch (e) { if (e && e.code !== 'declined') alert('Download not available here: ' + (e.message || e.code)); } return; }
    const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name;
    document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000); }
  // text that a spreadsheet would run as a formula gets a leading apostrophe; numbers stay numbers
  const safe = v => typeof v === 'string' && /^[=+\-@\t\r]/.test(v) && !/^[+-]?\d/.test(v) ? `'${v}` : v;
  const csvCell = v => { const t = String(safe(v) ?? ''); return /[",\r\n]/.test(t) ? `"${t.replace(/"/g, '""')}"` : t; };
  const toCsv = (head, rows) => [head, ...rows].map(r => r.map(csvCell).join(',')).join('\r\n') + '\r\n';
  const CRC = (() => { const t = new Uint32Array(256); for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })();
  const crc32 = b => { let c = 0xFFFFFFFF; for (const x of b) c = CRC[(c ^ x) & 255] ^ (c >>> 8); return (c ^ 0xFFFFFFFF) >>> 0; };
  function zip(files, type = 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet') {
    // [[name, text or bytes]] -> Blob (stored, no compression)
    const enc = new TextEncoder(), out = [], cen = []; let off = 0;
    for (const [fname, text] of files) {
      const nm = enc.encode(fname), data = typeof text === 'string' ? enc.encode(text) : text, crc = crc32(data), h = new DataView(new ArrayBuffer(30)), c = new DataView(new ArrayBuffer(46));
      [[0, 0x04034b50, 4], [4, 20, 2], [6, 0, 2], [8, 0, 2], [10, 0, 2], [12, 33, 2], [14, crc, 4], [18, data.length, 4], [22, data.length, 4], [26, nm.length, 2], [28, 0, 2]]
        .forEach(([o, v, w]) => w === 4 ? h.setUint32(o, v, true) : h.setUint16(o, v, true));
      [[0, 0x02014b50, 4], [4, 20, 2], [6, 20, 2], [8, 0, 2], [10, 0, 2], [12, 0, 2], [14, 33, 2], [16, crc, 4], [20, data.length, 4], [24, data.length, 4], [28, nm.length, 2], [30, 0, 2], [32, 0, 2], [34, 0, 2], [36, 0, 2], [38, 0, 4], [42, off, 4]]
        .forEach(([o, v, w]) => w === 4 ? c.setUint32(o, v, true) : c.setUint16(o, v, true));
      out.push(h, nm, data); cen.push(c, nm); off += 30 + nm.length + data.length;
    }
    const size = cen.reduce((a, x) => a + x.byteLength, 0), e = new DataView(new ArrayBuffer(22));
    [[0, 0x06054b50, 4], [4, 0, 2], [6, 0, 2], [8, files.length, 2], [10, files.length, 2], [12, size, 4], [16, off, 4], [20, 0, 2]]
      .forEach(([o, v, w]) => w === 4 ? e.setUint32(o, v, true) : e.setUint16(o, v, true));
    return new Blob([...out, ...cen, e], {type});
  }
  function toXlsx(sheet, head, rows) {
    const x = v => String(v).replace(/[&<>"]/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'})[c]);
    const cell = v => typeof v === 'number' && isFinite(v) ? `<c><v>${v}</v></c>` : `<c t="inlineStr"><is><t xml:space="preserve">${x(v ?? '')}</t></is></c>`;
    const S = 'http://schemas.openxmlformats.org/', R = S + 'officeDocument/2006/relationships';
    return zip([
      ['[Content_Types].xml', `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Types xmlns="${S}package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/></Types>`],
      ['_rels/.rels', `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="${S}package/2006/relationships"><Relationship Id="rId1" Type="${R}/officeDocument" Target="xl/workbook.xml"/></Relationships>`],
      ['xl/workbook.xml', `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><workbook xmlns="${S}spreadsheetml/2006/main" xmlns:r="${R}"><sheets><sheet name="${x(sheet)}" sheetId="1" r:id="rId1"/></sheets></workbook>`],
      ['xl/_rels/workbook.xml.rels', `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="${S}package/2006/relationships"><Relationship Id="rId1" Type="${R}/worksheet" Target="worksheets/sheet1.xml"/></Relationships>`],
      ['xl/worksheets/sheet1.xml', `<?xml version="1.0" encoding="UTF-8" standalone="yes"?><worksheet xmlns="${S}spreadsheetml/2006/main"><sheetData>` +
        [head, ...rows].map(r => '<row>' + r.map(cell).join('') + '</row>').join('') + '</sheetData></worksheet>']]);
  }
  function download(base, kind, head, rows) {
    if (kind === 'csv') save(base + '.csv', new Blob([toCsv(head, rows)], {type: 'text/csv'}));   // no BOM: R and pandas read the header as is; Excel users get .xlsx
    else save(base + '.xlsx', toXlsx(base.slice(0, 31), head, rows));
  }

  // --- every figure of the report as one zip of SVG + PNG files ------------------------------------------------------
  // Each tab, and each of its sub-tabs, is shown and drawn in turn; every plot on it is exported as drawn (current
  // theme and choices). Names: <tab>[-<sub-tab>]-<plot id>.svg / .png. The tab that was open is shown again at the end.
  const frames = n => new Promise(res => { const step = k => k ? requestAnimationFrame(() => step(k - 1)) : setTimeout(res, 60); step(n); });
  const bytes = url => url.startsWith('data:image/svg+xml,') ? new TextEncoder().encode(decodeURIComponent(url.slice(19)))
    : Uint8Array.from(atob(url.split(',')[1]), c => c.charCodeAt(0));
  async function figures(button) {
    const was = current, files = [], label = button.textContent;
    // while the export drives the tabs, a user click on a tab would hide the tab being saved and drop its plots
    const block = e => { if (e.isTrusted && e.target.closest('[role="tab"], .subtabs button')) e.stopPropagation(); };
    button.disabled = true;
    document.addEventListener('click', block, true);
    try {
      for (const tab of [...document.querySelectorAll('[role="tab"]')].map(b => b.dataset.tab)) {
        show(tab); await frames(3);
        const subs = [...document.querySelectorAll(`.subtabs[data-tab="${tab}"] button`)];
        for (const sub of subs.length ? subs : [null]) {
          if (sub) { sub.click(); await frames(3); }
          button.textContent = `Saving ${tab}${sub ? ' / ' + sub.dataset.value : ''}…`;
          const plots = [...document.querySelectorAll(`#panel-${tab} .js-plotly-plot`)].filter(el => el.offsetParent && el._fullLayout);
          for (const [i, el] of plots.entries()) {
            const name = `${tab}${sub ? '-' + sub.dataset.value : ''}-${el.id || 'plot' + (i + 1)}`;
            const size = {width: el.clientWidth, height: el.clientHeight};
            files.push([`${name}.svg`, bytes(await Plotly.toImage(el, {format: 'svg', ...size}))]);
            files.push([`${name}.png`, bytes(await Plotly.toImage(el, {format: 'png', scale: 2, ...size}))]);
          }
        }
      }
      const title = (document.title || 'report').replace(/[^A-Za-z0-9_.-]+/g, '_');
      await save(`${title}_figures.zip`, zip(files, 'application/zip'));
    } finally {
      document.removeEventListener('click', block, true);
      show(was); button.textContent = label; button.disabled = false;
    }
  }

  // A tool row above a table: the default order, a reset button, CSV and Excel downloads of the rows as shown.
  // opts: {name (file name), order (text), reset(), data() -> [header, rows]}. Returns the row element.
  function tableTools(host, opts) {
    let bar = host.previousElementSibling;
    if (!bar || !bar.classList.contains('table-tools')) {
      bar = document.createElement('div');
      bar.className = 'table-tools';
      host.before(bar);
    }
    bar.replaceChildren();
    const span = document.createElement('span');
    span.textContent = `Default order: ${opts.order}. Click a column to sort.`;
    bar.append(span);
    const button = (text, fn) => { const b = document.createElement('button'); b.type = 'button'; b.className = 'tbtn';
      b.textContent = text; b.addEventListener('click', fn); bar.append(b); };
    if (opts.reset) button('Reset order', opts.reset);
    const lead = document.createElement('span'); lead.textContent = 'Download:'; bar.append(lead);
    button('CSV', () => { const [h, r] = opts.data(); download(opts.name, 'csv', h, r); });
    button('Excel', () => { const [h, r] = opts.data(); download(opts.name, 'xlsx', h, r); });
    return bar;
  }

  // --- shared drawing helpers for the report scripts (Report.ui) --------------------------------------------------
  const ui = (() => {
    const $ = id => document.getElementById(id);
    const css = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;');
    // a note as bullet points: one item per point (text, escaped)
    const bullets = (id, items) => { $(id).innerHTML = items.filter(Boolean).map(s => `<li>${esc(s)}</li>`).join(''); };
    const n0 = v => v === null || v === undefined ? '' : Number(v).toLocaleString('en-GB', {maximumFractionDigits: 0});
    const CONFIG = {responsive: false, displaylogo: false, modeBarButtonsToRemove: ['select2d', 'lasso2d', 'autoScale2d'],
                    toImageButtonOptions: {format: 'svg'}};
    const layout = extra => Object.assign({paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)',
      font: {color: css('--text'), size: 12, family: css('--font')}, margin: {l: 56, r: 10, t: 28, b: 44}, showlegend: false,
      hoverlabel: {font: {size: 12, family: css('--font')}, bgcolor: css('--bg'), bordercolor: css('--line')}}, extra);
    const axis = extra => Object.assign({showgrid: false, zeroline: false, linecolor: css('--line'), linewidth: 1, ticks: 'outside',
      tickcolor: css('--line'), ticklen: 4, automargin: true}, extra);
    // draw into an element (or its id), sized to the element; `page` adjusts the finished layout. Plotly gets a copy:
    // it writes domain and range back into the layout's axis objects, and shared ones (`blank`) would carry them to
    // the next plot (the damage grid then drew every gene in one box)
    const draw = (el, traces, extra, page = l => l) => { el = typeof el === 'string' ? $(el) : el;
      Plotly.react(el, traces, structuredClone(page(layout(Object.assign({width: el.clientWidth, height: el.clientHeight}, extra)))), CONFIG); };
    const blank = {visible: false};
    // a 2-D map: one dot per nucleus, `colour` merged into the marker
    const map = (el, xy, colour, text, extra) => draw(el, [{type: 'scattergl', mode: 'markers', x: xy.x, y: xy.y, text,
      hoverinfo: 'text', marker: Object.assign({size: 2.5, opacity: 0.35}, colour)}],
      Object.assign({xaxis: blank, yaxis: Object.assign({scaleanchor: 'x'}, blank), margin: {l: 4, r: 4, t: 28, b: 4}}, extra));
    const catColour = c => ({color: c.codes.map(k => k < 0 ? css('--line') : c.colours[k])});
    const catText = c => c.codes.map(k => c.categories[k] ?? 'missing');
    // UCL diverging: heritage blue low, white, purple high; divAt(p) puts white at position p (0-1)
    const DIV = ['#166073', '#24a0bf', '#acefff', '#f7f7f7', '#ddbdff', '#993bff', '#361a54'];
    const divAt = p => { p = Math.min(0.98, Math.max(0.02, p)); const h = (DIV.length - 1) / 2;
      // the last stop exactly 1: p + (1 - p) can round above 1, and Plotly then drops the scale for its default
      return DIV.map((c, i) => [i === DIV.length - 1 ? 1 : i <= h ? p * i / h : p + (1 - p) * (i - h) / h, c]); };
    const median = v => { const s = v.filter(x => x !== null && isFinite(x)).sort((x, y) => x - y), m = s.length >> 1;
      return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };     // even count: mean of the two middle values
    // a segmented control filled from [value, label] pairs; returns a getter for the chosen value
    function buttons(id, items, onChange) {
      const host = $(id);
      host.replaceChildren(...items.map(([v, l], i) => {          // DOM, not markup: names are data
        const b = document.createElement('button');
        b.type = 'button'; b.dataset.value = v; b.setAttribute('aria-pressed', String(i === 0)); b.textContent = l;
        return b;
      }));
      let cur = items.length ? items[0][0] : null;
      segmented(host, v => { cur = v; onChange(v); });
      return () => cur;
    }
    // sub-tabs of a tab: the address (#tab/sub) can choose one; drawers.common(cur) runs before the chosen drawer.
    // `state[tab]` holds the current sub-tab, for scripts that need it elsewhere.
    function subtabs(tab, drawers, state = {}) {
      const host = document.querySelector(`.subtabs[data-tab="${tab}"]`);
      if (!host) { onShow(tab, () => {}); return; }
      const fromHash = location.hash.slice(1).split(',')[0].split('/');
      const values = [...host.querySelectorAll('button')].map(b => b.dataset.value);
      state[tab] = fromHash[0] === tab && values.includes(fromHash[1]) ? fromHash[1] : values[0];
      host.querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.value === state[tab])));
      const show = () => {
        document.querySelectorAll(`.subpanel[data-tab="${tab}"]`).forEach(p => {
          const on = p.dataset.sub === state[tab];
          if (!on && !p.hidden) p.querySelectorAll('.js-plotly-plot').forEach(x => Plotly.purge(x));
          p.hidden = !on;
        });
        (drawers.common || (() => {}))(state[tab]);
        (drawers[state[tab]] || (() => {}))();
      };
      segmented(host, v => { state[tab] = v; show(); });
      onShow(tab, show);
    }
    return {$, css, esc, bullets, n0, CONFIG, layout, axis, draw, blank, map, catColour, catText, DIV, divAt, median,
            buttons, subtabs};
  })();

  return {theme, onShow, start, redraw, picker, segmented, unpack, library, fail, download, tableTools, ui};
})();

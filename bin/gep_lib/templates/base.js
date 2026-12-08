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
    return {get: () => selected, set};
  }

  function segmented(host, onChange) {
    host.querySelectorAll('button').forEach(b => b.addEventListener('click', () => {
      host.querySelectorAll('button').forEach(o => o.setAttribute('aria-pressed', String(o === b)));
      onChange(b.dataset.value);
    }));
  }

  return {theme, onShow, start, redraw, picker, segmented, unpack, library, fail};
})();

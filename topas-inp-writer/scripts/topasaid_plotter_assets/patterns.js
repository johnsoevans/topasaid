/* The pattern list (Multiple patterns) for topasaid_plotter.py: its rows are drawn here, not by Dash. */

// The server sends the rows (mp_data: [key, name, path] each, only when the list changes) and their state
// (mp_state: the keys ticked, the scales, the pattern shown). A box changed here shows at once and goes to
// the server as a numbered edit (mp_edit); a state that does not count an edit yet (ack) gets it put back on
// top, so quick clicks are never undone by a slow answer. As Dash components, each row was five, and
// Dash's page code took seconds over 200 rows and half a minute over 1000.
// Selection, colours, the ✕ and scrolling to the row shown are in rows.js, as for the other lists.
(function () {
  var page = Math.random().toString(36).slice(2), seq = 0, pending = [];
  var data = {rev: null, rows: [], empty: ''}, stamp = 0, on = {}, scale = {}, cur = null;
  var els = {}, drawnBox = null, drawnRev;
  var apply = function (e) {
    e.keys.forEach(function (k) {
      if ('on' in e) { on[k] = e.on; }
      if ('scale' in e) { scale[k] = e.scale; }
    });
  };
  var el = function (tag, css, props) {
    var x = document.createElement(tag);
    x.style.cssText = css;
    return Object.assign(x, props || {});
  };
  var proto = null;
  var blank = function () {                 // one row, copied for each pattern (as ui.py's list_row)
    var r = el('div', 'display:flex;align-items:center;gap:4px;padding:1px 2px');
    r.appendChild(el('input', 'margin-right:2px', {type: 'checkbox', className: 'rp-mp-tick'}));
    r.appendChild(el('span', 'display:inline-block;width:18px;height:8px;margin:0 3px;border-radius:2px;cursor:pointer;' +
                     'background:transparent;border:1px solid #bbb', {title: 'Colour: click to pick one (for every selected row).'}));
    r.appendChild(el('span', 'flex:1 1 0%;overflow:hidden;text-overflow:ellipsis;white-space:nowrap'));
    r.appendChild(el('input', 'width:52px', {type: 'number', min: 0, step: 0.1, title: 'Scale factor (1 = as measured).'}));
    r.appendChild(el('span', '', {className: 'rp-del', textContent: '✕',
                     title: 'Remove from this list. When this row is selected, every selected row is removed.'}));
    return r;
  };
  var build = function (box) {
    proto = proto || blank();
    els = {};
    var all = document.createDocumentFragment();
    data.rows.forEach(function (d) {
      var r = proto.cloneNode(true), c = r.children;
      r.dataset.key = d[0];
      r.title = d[2];
      c[1].id = 'mp_sw_' + d[0];
      c[2].textContent = d[1];
      els[d[0]] = {row: r, tick: c[0], fac: c[3], cur: false};
      all.appendChild(r);
    });
    if (!data.rows.length) { all.appendChild(el('div', '', {className: 'rp-note', textContent: data.empty || ''})); }
    box.replaceChildren(all);
    drawnBox = box;
    drawnRev = data.rev;
  };
  var draw = function () {
    var box = document.getElementById('mp_rows');
    if (!box) { return; }
    if (box !== drawnBox || data.rev !== drawnRev) { build(box); }
    data.rows.forEach(function (d) {
      var k = d[0], e = els[k], t = !!on[k], f = String(scale[k] || 1), c = k === cur;
      if (e.tick.checked !== t) { e.tick.checked = t; }
      if (e.fac.value !== f && e.fac !== document.activeElement) { e.fac.value = f; }
      if (e.cur !== c) {                    // the pattern shown (ui.py's CURRENT_STYLE; rows.js scrolls to it)
        e.cur = c;
        e.row.style.background = c ? 'var(--rp-current, #ffe8a3)' : '';
        e.row.style.fontWeight = c ? '600' : '';
      }
    });
  };
  // from the server (callbacks.js's pattern_list)
  window._rpPatterns = function (rows, state) {
    if (rows && rows.rev !== data.rev) { data = rows; }
    if (state && state.n >= stamp) {
      stamp = state.n;
      on = {};
      state.on.forEach(function (k) { on[k] = true; });
      scale = Object.assign({}, state.scale);
      cur = state.cur;
      var ack = (state.ack || {})[page] || 0;
      pending = pending.filter(function (e) { return e.seq > ack; });
      pending.forEach(apply);
    }
    draw();
  };
  window._rpTicked = function () { return data.rows.filter(function (d) { return on[d[0]]; }).length; };
  document.addEventListener('change', function (ev) {
    var t = ev.target, box = document.getElementById('mp_rows');
    if (!box || !box.contains(t)) { return; }
    var r = t.closest('[data-key]');
    if (!r) { return; }
    var e = {seq: ++seq};
    if (t.type === 'checkbox') {            // a box of a selected row: every selected row the same
      e.keys = window._rpTargets('mp_rows', r.dataset.key);
      e.on = t.checked;
    } else {
      var f = parseFloat(t.value);
      e.keys = [r.dataset.key];
      e.scale = f > 0 ? f : 1;              // blank or 0: no factor
      t.value = String(e.scale);
    }
    apply(e);
    pending.push(e);
    draw();
    window.dash_clientside.set_props('mp_edit', {data: {page: page, edits: pending.slice(), t: Date.now()}});
  });
  document.addEventListener('keydown', function (ev) {      // Enter in a scale box: as leaving it
    var box = document.getElementById('mp_rows');
    if (ev.key === 'Enter' && ev.target.type === 'number' && box && box.contains(ev.target)) { ev.target.blur(); }
  });
})();

/* Row selection for topasaid_plotter.py. Dash serves this folder (assets_folder) and loads every
   .css and .js file in it, in name order. */

// Row selection in the pattern list (mp_rows), the entries list (lib_rows) and the Rietveld phases
// list (phase_rows: no ✕, and a click shows nothing), as in a file list:
// a click on a row (not its tick or scale box) shows that pattern / entry (row_pick) and selects
// it; Shift-click selects the block from there, Ctrl-click adds or removes one row; Esc clears;
// Invert selection (mp_invert, lib_invert; Ctrl+I over the list) selects the rows not selected.
// Ticking or unticking a box of a selected row sets every selected row the same (tick_range; the
// pattern list, whose rows and boxes are patterns.js's, does it there).
// Colours: a row's colour box (either list), or Colour selected… (patterns), opens the browser's
// colour picker for the row (or every selected row); Auto colours clears them (colour_range, with
// the list). A row's ✕ takes it (or every selected row) off its list (row_delete). Clicks on the
// plot's curves and surface rows select the same way (callbacks.js's click calls _rpPick with the
// order drawn); the pattern list's selection goes to the server (mp_selection) for the map's dashed
// boxes and the colours of "grey all but shown and selected". Right-click on a pattern in the plot
// unticks it (mp_click). The selection is kept by row key and repainted when the server redraws the
// rows, and with it the colour boxes of the pattern and entries rows (_rpColours, from the server).
(function () {
  var lists = {mp_rows: 'mp', lib_rows: 'lib', phase_rows: 'ph', lb_rows: 'lb'}, anchor = {};
  // the labels list (labels.js): selection as the others; its edits all go to the server as lb_edit
  var labelEdit = function (keys, field, value) {
    dc().set_props('lb_edit', {data: {keys: keys, field: field, value: value, t: Date.now()}});
  };
  var none = function () { var s = {}; for (var id in lists) { s[id] = []; } return s; };
  var sel = none();
  var dc = function () { return window.dash_clientside; };
  var where = function (el) {
    for (var id in lists) { var box = document.getElementById(id); if (box && box.contains(el)) { return id; } }
    return null;
  };
  var rows = function (id) {
    var box = document.getElementById(id);
    return box ? Array.prototype.slice.call(box.querySelectorAll('[data-key]')) : [];
  };
  // a row's colour box: the colour of its curve, an empty outline when it is not drawn (as ui.py's _swatch).
  // Set only when it differs: a style set makes the observer below call paint again.
  var fill = function (r, c) {
    var sw = r.querySelector('[id*="_sw"]');
    if (!sw || (sw._rpCol === c && sw.style.background === sw._rpBg)) { return; }
    sw.style.background = c || 'transparent';
    sw.style.border = c ? 'none' : '1px solid #bbb';
    sw._rpCol = c;
    sw._rpBg = sw.style.background;
  };
  var paint = function () {
    for (var id in lists) {
      var chosen = {};
      sel[id].forEach(function (k) { chosen[k] = true; });
      var cols = (window._rpColours || {})[lists[id]];       // (not the phases list: the server sets its boxes)
      rows(id).forEach(function (r) {
        r.classList.toggle('rp-sel', !!chosen[r.dataset.key]);
        if (cols) { fill(r, cols[r.dataset.key] || ''); }
        if (id === 'mp_rows') {                    // a cluster's number, over the colour box (plotter.css)
          var sw = r.querySelector('[id*="_sw"]'), tag = ((window._rpColours || {}).tag || {})[r.dataset.key];
          if (sw && sw.dataset.tag !== tag) { if (tag) { sw.dataset.tag = tag; } else { delete sw.dataset.tag; } }
        }
      });
    }
  };
  window._rpPaint = paint;                 // callbacks.js's row_colours: new colours from the server
  var sent = '';
  var tell = function () {                 // the pattern selection to the server, when it changes
    var v = JSON.stringify(sel.mp_rows);
    if (v !== sent) { sent = v; dc().set_props('mp_selection', {data: {keys: sel.mp_rows.slice(), t: Date.now()}}); }
  };
  // mode: plain (show it, select it alone) | shift (block from the anchor, in order) | ctrl (toggle)
  var pick = function (id, k, mode, order) {
    order = order || rows(id).map(function (x) { return x.dataset.key; });
    var i = order.indexOf(anchor[id]);
    if (mode === 'shift' && i >= 0 && order.indexOf(k) >= 0) {
      var j = order.indexOf(k);
      sel[id] = order.slice(Math.min(i, j), Math.max(i, j) + 1);
    } else if (mode === 'ctrl') {
      var n = sel[id].indexOf(k);
      if (n >= 0) { sel[id].splice(n, 1); } else { sel[id].push(k); }
      anchor[id] = k;
    } else {
      sel[id] = [k];
      anchor[id] = k;
      if (id !== 'lb_rows') { dc().set_props('row_pick', {data: {list: lists[id], key: k, t: Date.now()}}); }
    }
    paint();
    tell();
  };
  window._rpPick = pick;
  var invert = function (id) {             // Invert selection: the rows not selected (nothing selected: all)
    sel[id] = rows(id).map(function (x) { return x.dataset.key; })
                      .filter(function (k) { return sel[id].indexOf(k) < 0; });
    paint();
    tell();
  };
  var over = null;                         // the list under the mouse, for Ctrl+I
  document.addEventListener('mouseover', function (e) { over = where(e.target); });
  var hex = function (c) {                 // 'rgb(r, g, b)' -> '#rrggbb'
    var m = (c || '').match(/\d+/g);
    if (!m || m.length < 3) { return '#1f77b4'; }
    return '#' + m.slice(0, 3).map(function (v) { return ('0' + (+v).toString(16)).slice(-2); }).join('');
  };
  var picker = null;
  var choose = function (list, keys, start, e) { // the browser's colour picker, opened at the mouse
    if (!keys.length) { return; }
    if (!picker) {
      picker = document.createElement('input');
      picker.type = 'color';
      picker.style.cssText = 'position:fixed;width:1px;height:1px;opacity:0;border:0;padding:0;';
      document.body.appendChild(picker);
      picker.addEventListener('change', function () {
        if (picker._list === 'lb') { labelEdit(picker._keys, 'color', picker.value); return; }
        dc().set_props('colour_range', {data: {list: picker._list, keys: picker._keys, colour: picker.value,
                                               t: Date.now()}});
      });
    }
    picker._list = list;
    picker._keys = keys;
    picker.value = start;
    picker.style.left = (e ? e.clientX : 100) + 'px';
    picker.style.top = (e ? e.clientY : 100) + 'px';
    try { if (picker.showPicker) { picker.showPicker(); } else { picker.click(); } }
    catch (err) { picker.click(); }            // showPicker can refuse (NotAllowedError)
  };
  var swatchOf = function (id, k) {
    var r = rows(id).filter(function (x) { return x.dataset.key === k; })[0];
    var sw = r && r.querySelector('[id*="_sw"]');
    return sw ? hex(getComputedStyle(sw).backgroundColor) : '#1f77b4';
  };
  // a row's ✕ or colour box acts on every selected row when that row is selected, else on it alone
  var targets = function (id, k) { return sel[id].indexOf(k) >= 0 ? sel[id].slice() : [k]; };
  window._rpTargets = targets;
  window._rpLabelEdit = labelEdit;
  document.addEventListener('click', function (e) {
    var t = e.target;
    if (t.closest('#mp_colour_sel')) { choose('mp', sel.mp_rows.slice(), swatchOf('mp_rows', sel.mp_rows[0]), e); return; }
    if (t.closest('#mp_colour_auto, #mp_colour_auto2')) {
      dc().set_props('colour_range', {data: {list: 'mp', keys: sel.mp_rows.length ? sel.mp_rows.slice() : null,
                                             colour: null, t: Date.now()}});
      return;
    }
    if (t.closest('#mp_invert')) { invert('mp_rows'); return; }
    if (t.closest('#lib_invert')) { invert('lib_rows'); return; }
    if (t.closest('#lib_colour_auto')) {                     // every entry, selected or not
      dc().set_props('colour_range', {data: {list: 'lib', keys: null, colour: null, t: Date.now()}});
      return;
    }
    var id = where(t);
    if (!id) { return; }
    var r = t.closest('[data-key]');
    if (!r) { return; }
    var k = r.dataset.key;
    if (t.closest('.rp-del')) {                              // the row's ✕: off the list (row_delete)
      var gone = targets(id, k);
      sel[id] = sel[id].filter(function (x) { return gone.indexOf(x) < 0; });
      if (id === 'lb_rows') { labelEdit(gone, 'delete', null); }
      else { dc().set_props('row_delete', {data: {list: lists[id], keys: gone, t: Date.now()}}); }
      paint();
      tell();
      return;
    }
    if (t.closest('[id*="_sw"]')) {                          // the row's colour box
      choose(lists[id], targets(id, k), swatchOf(id, k), e);
      return;
    }
    if (t.closest('input, label, button')) { return; }      // the tick and scale boxes act as before
    pick(id, k, e.shiftKey ? 'shift' : ((e.ctrlKey || e.metaKey) ? 'ctrl' : 'plain'));
  });
  document.addEventListener('change', function (e) {
    var t = e.target, id = where(t);
    if (!id || id === 'lb_rows' || id === 'mp_rows' || t.type !== 'checkbox') { return; }   // (mp_rows: patterns.js)
    var r = t.closest('[data-key]');
    if (r && sel[id].length > 1 && sel[id].indexOf(r.dataset.key) >= 0) {
      dc().set_props('tick_range', {data: {list: lists[id], keys: sel[id].slice(), on: t.checked, t: Date.now()}});
    }
  }, true);
  document.addEventListener('keydown', function (e) {
    if (e.key === 'Escape') { sel = none(); paint(); tell(); return; }
    // Ctrl+I (Cmd+I): Invert selection in the list under the mouse; not while typing in a box (a
    // focused tick box or view button is no reason to skip it)
    var t = e.target, typing = t.isContentEditable || t.tagName === 'TEXTAREA' ||
        (t.tagName === 'INPUT' && ['checkbox', 'radio', 'button'].indexOf(t.type) < 0);
    if ((e.ctrlKey || e.metaKey) && !e.altKey && !e.shiftKey && (e.key === 'i' || e.key === 'I') && over
        && over !== 'phase_rows' && !typing) {
      e.preventDefault();
      invert(over);
    }
  });
  document.addEventListener('contextmenu', function (e) {  // right-click on a pattern in the plot: untick it
    var g = document.getElementById('graph'), info = window._rpInfo;
    if (!g || !g.contains(e.target) || !info || !info.multi) { return; }
    var gd = g.querySelector('.js-plotly-plot'), h = gd && gd._hoverdata && gd._hoverdata[0];
    if (!h) { return; }
    e.preventDefault();
    dc().set_props('mp_click', {data: {curve: h.curveNumber, y: h.y, ctrl: true, t: Date.now()}});
  });
  // keep the current row (the shown pattern, the highlighted entry: CURRENT_STYLE's bold, set by the
  // server) in view in its scrolling box when it changes, e.g. stepping with ◀ ▶ or the arrow keys.
  // Only when it changes, so scrolling the list by hand or ticking a box does not jump back. A list
  // whose panel is hidden is scrolled when the panel is shown (the ResizeObserver below).
  var shownKey = {};
  var follow = function () {
    for (var id in lists) {
      var box = document.getElementById(id);
      if (!box || !box.clientHeight) { delete shownKey[id]; continue; }
      var cur = rows(id).filter(function (x) { return x.style.fontWeight === '600'; })[0];
      // a redraw can pass through a moment with no current row: that is not a change
      if (!cur || cur.dataset.key === shownKey[id]) { continue; }
      shownKey[id] = cur.dataset.key;
      var b = box.getBoundingClientRect(), q = cur.getBoundingClientRect(), pad = q.height;
      if (q.top < b.top + pad) { box.scrollTop -= (b.top + pad - q.top); }
      else if (q.bottom > b.bottom - pad) { box.scrollTop += (q.bottom - b.bottom + pad); }
    }
  };
  // repaint the selection when the server redraws a list or restyles its rows (the highlighted
  // entry): watch the lists only (the whole page would include Plotly's hover labels, changing on
  // every mouse move over the plot). The lists exist once the layout is drawn, so attach when they
  // appear.
  var queued = false, watched = {};
  var later = function () {
    if (!queued) { queued = true; requestAnimationFrame(function () { queued = false; paint(); follow(); }); }
  };
  var repaint = new MutationObserver(later);
  var sized = window.ResizeObserver ? new ResizeObserver(later) : null;   // a hidden list shown again
  var attach = function () {
    var all = true;
    for (var id in lists) {
      var box = document.getElementById(id);
      if (box && watched[id] !== box) {
        repaint.observe(box, {childList: true, subtree: true, attributes: true, attributeFilter: ['style']});
        if (sized) { sized.observe(box); }
        watched[id] = box;
      }
      all = all && !!box;
    }
    return all;
  };
  if (!attach()) {
    var wait = new MutationObserver(function () { if (attach()) { wait.disconnect(); paint(); } });
    wait.observe(document.body, {childList: true, subtree: true});
  }
})();

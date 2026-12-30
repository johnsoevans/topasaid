/* The label button (above the plot) and the labels list (Peak search and labels). While the button is on
   (window._rpLabel) a click on the plot sends its place to the server (lb_click), which adds a label at the
   nearest peak top (Alt-click: exactly there); clicks then neither measure nor select, and dragging still
   zooms. The rows' boxes and buttons send lb_edit through rows.js (_rpLabelEdit), for every selected row
   where the change can apply to them all. */
(function () {
  var on = false, down = null;
  var $ = function (id) { return document.getElementById(id); };
  var set = function (v) {
    if (v) {                                   // one of ruler, move and label at a time
      ['ruler_btn', 'move_btn'].forEach(function (b) { if ($(b) && $(b).classList.contains('active')) { $(b).click(); } });
    }
    on = window._rpLabel = v;
    if ($('label_btn')) { $('label_btn').classList.toggle('active', on); }
    if ($('plot_area')) { $('plot_area').classList.toggle('rp-labelling', on); }
    if ($('cursor_readout')) {
      $('cursor_readout').textContent = on ? 'label on: click a peak to label it, Alt-click for the exact place (Esc or the button to stop)' : '';
    }
  };
  document.addEventListener('click', function (e) {
    if (!e.target.closest) { return; }
    if (e.target.closest('#label_btn')) { set(!on); }
    else if (on && e.target.closest('#ruler_btn, #move_btn')) { set(false); }
  }, true);
  window.addEventListener('keydown', function (e) {
    if (e.key === 'Escape' && on) { set(false); e.stopPropagation(); }
  }, true);

  document.addEventListener('mousedown', function (e) {
    down = null;
    var g = $('graph'), box = e.target.closest && e.target.closest('.nsewdrag');
    if (!on || e.button !== 0 || !g || !box || !g.contains(box) || box.getAttribute('data-subplot') !== 'xy') { return; }
    var gd = g.querySelector('.js-plotly-plot'), h = gd && gd._hoverdata && gd._hoverdata[0], i = window._rpInfo || {};
    down = {x: e.clientX, y: e.clientY, gd: gd, key: h && i.traces ? i.traces[h.curveNumber] || null : null};
  }, true);
  window.addEventListener('mouseup', function (e) {
    var d = down, fl = d && d.gd && d.gd._fullLayout;
    down = null;
    if (!fl || !fl.xaxis || !fl.yaxis || Math.max(Math.abs(e.clientX - d.x), Math.abs(e.clientY - d.y)) > 3) { return; }
    var r = d.gd.getBoundingClientRect(), xa = fl.xaxis, ya = fl.yaxis;
    var px = (xa.range[1] - xa.range[0]) / xa._length, py = (ya.range[1] - ya.range[0]) / ya._length;
    window.dash_clientside.set_props('lb_click', {data: {
      x: xa.range[0] + (d.x - r.left - xa._offset) * px, y: ya.range[1] - (d.y - r.top - ya._offset) * py,
      px: Math.abs(px), py: Math.abs(py), key: d.key, alt: !!e.altKey, t: Date.now()}});
    follow();
  }, true);

  // a label added: its row (the last) into view
  var follow = function () {
    var box = $('lb_rows');
    if (!box) { return; }
    var n = box.children.length, ob = new MutationObserver(function () {
      if (box.children.length > n) { box.scrollTop = box.scrollHeight; }
      ob.disconnect();
    });
    ob.observe(box, {childList: true});
    setTimeout(function () { ob.disconnect(); }, 5000);
  };

  // Shift- or Ctrl-click anywhere on a row, its boxes too: select it, and change nothing
  var many = function (e) {
    var r = (e.shiftKey || e.ctrlKey || e.metaKey) && e.target.closest && e.target.closest('#lb_rows [data-key]');
    if (!r || e.button !== 0) { return; }
    e.preventDefault(); e.stopPropagation();
    if (e.type === 'click') { window._rpPick('lb_rows', r.dataset.key, e.shiftKey ? 'shift' : 'ctrl'); }
  };
  document.addEventListener('mousedown', many, true);
  document.addEventListener('click', many, true);

  var send = function (el, value) {
    var f = el.closest('[data-f]'), row = el.closest('[data-key]');
    if (!f || !row || !window._rpLabelEdit) { return; }
    var field = f.dataset.f, k = row.dataset.key;
    window._rpLabelEdit(field === 'x' || field === 'y' ? [k] : window._rpTargets('lb_rows', k), field, value);
  };
  document.addEventListener('change', function (e) {
    var t = e.target;
    if (t.tagName === 'INPUT' && t.closest('#lb_rows')) { send(t, t.type === 'checkbox' ? t.checked : t.value); }
  });
  document.addEventListener('click', function (e) {
    var b = e.target.closest && e.target.closest('#lb_rows button[data-f]');
    if (b) { send(b, b.dataset.v); }
  });
})();

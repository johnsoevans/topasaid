/* The move button (beside the ruler above the plot): while on, dragging on the plot moves the
   pattern shown instead of zooming. Sideways: its shift (the Manipulate panel's Amount box: zero or
   sample height, as chosen there); up and down: its scale. Each drag does one or the other, whichever
   way it starts. The page slides the curves while dragging (an SVG transform); on release the
   panel's box gets the new value and the server redraws. Needs window._rpInfo (cursor_info), with
   mn = {kind, value, scale, geom, radius, ysc} and cur = the shown pattern's list key. */
(function () {
  var on = false, drag = null;
  var say = function (t) { var r = document.getElementById('cursor_readout'); if (r) { r.textContent = t; } };
  var HINT = 'move on: drag the pattern sideways to shift it, up or down to scale it (Esc or the button to stop)';
  var set = function (v) {
    on = v;
    var b = document.getElementById('move_btn'), a = document.getElementById('plot_area');
    if (b) { b.classList.toggle('active', on); }
    if (a) { a.classList.toggle('rp-moving', on); }
    if (on && window._rpRuler) { document.getElementById('ruler_btn').click(); }
    say(on ? HINT : '');
  };
  document.addEventListener('click', function (e) {
    if (!e.target.closest) { return; }
    if (e.target.closest('#move_btn')) { set(!on); }
    else if (on && e.target.closest('#ruler_btn') && !window._rpRuler) { set(false); }
  }, true);

  // x shown -> 2θ (or the native x of a TOF or unknown axis); NaN where there is none
  var native = function (x, i) {
    if (i.unit === 'native') { return x; }
    if (i.axis !== '2theta' || !i.lam) { return NaN; }
    return 360 / Math.PI * Math.asin(i.unit === 'd' ? i.lam / (2 * x) : i.lam * x / (4 * Math.PI));
  };
  // degrees moved at 2θ = t for a height of 1 mm (shift_of in pattern_ops.py)
  var perMm = function (t, m) {
    var r = Math.PI / 180;
    return (m.geom === 'cap' ? Math.cos(t * r) : 2 * Math.cos(t * r / 2)) / m.radius / r;
  };
  // the curves that move: in the single view all but the library entries' (sideways), or only those of
  // the main panel (up and down); in overlay and waterfall the shown pattern's
  var groups = function (gd, i, up) {
    var out = [];
    Array.prototype.forEach.call(gd.querySelectorAll('g.trace.scatter'), function (el) {
      var cd = el.__data__, t = cd && cd[0] && cd[0].trace;
      if (!t) { return; }
      var mine = i.multi ? (i.traces && i.traces[t.index] === i.cur)
                         : (i.still || []).indexOf(t.legendgroup) < 0 && (!up || (t.yaxis || 'y') === 'y');
      if (mine) { out.push(el); }
    });
    return out;
  };
  var calc = function (e) {
    var d = drag, m = d.info.mn, dx = e.clientX - d.x0, dy = e.clientY - d.y0;
    if (!d.way) {
      if (Math.max(Math.abs(dx), Math.abs(dy)) < 5) { return null; }
      d.way = Math.abs(dx) >= Math.abs(dy) ? 'x' : 'y';
      d.els = groups(d.gd, d.info, d.way === 'y');
    }
    if (d.way === 'x') {
      var a = native(d.xv, d.info), b = native(d.xv + dx / d.xlen * d.xspan, d.info), k = 1;
      if (m.kind === 'height') { k = perMm(a, m); }
      if (!isFinite(a) || !isFinite(b)) { return {bad: 'move needs the native x axis here (Display: X axis)'}; }
      if (Math.abs(k) < 0.02) { return {bad: 'a capillary displacement hardly moves the peaks here (near 90°): drag at another angle'}; }
      return {id: 'mn_shift', value: Math.round((m.value + (b - a) / k) * 1e4) / 1e4, css: 'translate(' + dx + 'px,0)',
              text: (m.kind === 'height' ? 'displacement ' : 'zero ')};
    }
    // up and down: about the pattern's own zero line, so that the point grabbed follows the mouse
    var f, css;
    if (m.ysc === 'log') {
      f = Math.pow(10, -dy / d.ylen * d.yspan); css = 'translate(0,' + dy + 'px)';
    } else {
      var from = d.zero - d.y0, to = d.zero - e.clientY;          // px above the zero line
      if (from < 8) { return {bad: 'to scale, start the drag on a peak, above the zero line'}; }
      f = Math.max(to / from, 0.01);
      var z = d.zero - d.top;                                     // the zero line in the plot's own px
      css = 'translate(0,' + z * (1 - f) + 'px) scale(1,' + f + ')';
      if (m.ysc === 'sqrt') { f = f * f; }
    }
    return {id: 'mn_scale', value: +(m.scale * f).toPrecision(3), css: css, text: 'scale × '};
  };
  var clear = function (els) { els.forEach(function (el) { el.style.transform = ''; el.style.transformOrigin = ''; }); };

  document.addEventListener('mousedown', function (e) {
    var g = document.getElementById('graph'), i = window._rpInfo;
    if (!on || e.button !== 0 || !g || !g.contains(e.target) || !e.target.closest('.nsewdrag')) { return; }
    e.preventDefault(); e.stopPropagation();                      // no box zoom, no click
    if (!i || !i.mn || !i.cur || i.view === 'surface') { say('move works in Single, Overlay and Waterfall'); return; }
    var gd = g.querySelector('.js-plotly-plot') || g, fl = gd._fullLayout, xa = fl.xaxis, ya = fl.yaxis;
    var box = gd.getBoundingClientRect(), base = 0;
    if (i.view === 'waterfall' && i.wf && i.wf.levels) {          // the shown pattern's own zero line
      for (var t in i.traces) { if (i.traces[t] === i.cur) { base = (i.wf.levels[t] || 0) * i.wf.yoff / 100 * i.wf.tall; } }
    }
    drag = {x0: e.clientX, y0: e.clientY, gd: gd, info: i, way: null, els: [],
            xlen: xa._length, xspan: xa.range[1] - xa.range[0], ylen: ya._length, yspan: ya.range[1] - ya.range[0]};
    drag.xv = xa.range[0] + (e.clientX - box.left - xa._offset) / xa._length * drag.xspan;
    drag.top = box.top + ya._offset;
    drag.zero = drag.top + (ya.range[1] - base) / drag.yspan * ya._length;
    document.body.style.cursor = 'move';
  }, true);
  window.addEventListener('mousemove', function (e) {
    if (!drag) { return; }
    e.preventDefault(); e.stopPropagation();
    var v = calc(e);
    if (!v) { return; }
    if (v.bad) { say(v.bad); return; }
    say(v.text + v.value + (v.id === 'mn_shift' ? (drag.info.mn.kind === 'height' ? ' mm' : drag.info.axis === '2theta' ? '°' : '') : ''));
    drag.els.forEach(function (el) { el.style.transformOrigin = '0 0'; el.style.transform = v.css; });
  }, true);
  window.addEventListener('mouseup', function (e) {
    if (!drag) { return; }
    e.preventDefault(); e.stopPropagation();
    var v = calc(e), d = drag, done = false;
    drag = null;
    document.body.style.cursor = '';
    if (!v || v.bad) { clear(d.els); return; }
    var end = function () {                                        // once the redraw is in (or 5 s at most)
      if (done) { return; }
      done = true;
      clear(d.els);
      if (d.gd.removeListener) { d.gd.removeListener('plotly_afterplot', end); }
    };
    if (d.gd.on) { d.gd.on('plotly_afterplot', end); }
    setTimeout(end, 5000);
    window.dash_clientside.set_props(v.id, {value: v.value});
  }, true);
  window.addEventListener('keydown', function (e) {
    if (e.key !== 'Escape' || !on) { return; }
    if (drag) { clear(drag.els); drag = null; document.body.style.cursor = ''; } else { set(false); }
    e.stopPropagation();
  }, true);
})();

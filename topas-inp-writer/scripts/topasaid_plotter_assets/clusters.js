/* The clusters' tree in Trends (topasaid_plotter_clusters.py): the dashed cut line is
   dragged, or a click at a height moves it there. While it is dragged only the line moves, with the
   number of clusters in the cursor readout; on release the 'Cut at' slider gets the value, and the
   server cuts the tree and draws it again. The tree is the plot whose layout.meta.tree is set. */
(function () {
  var NEAR = 7, STILL = 4;          // px: how near the line a press takes hold of it; a click moves less than this
  var drag = null, press = null, timer = null, hand = null;

  // the tree under the mouse: {gd, tree, y (px in its panel), ax, line (px)}, or null
  var at = function (e) {
    var g = document.getElementById('graph');
    if (!g || !g.contains(e.target)) { return null; }
    var gd = g.querySelector('.js-plotly-plot'), fl = gd && gd._fullLayout;
    var tree = fl && fl.meta && fl.meta.tree;
    if (!tree || !fl.xaxis || !fl.yaxis || (e.target.closest && e.target.closest('.modebar'))) { return null; }
    var r = gd.getBoundingClientRect(), x = e.clientX - r.left - fl.xaxis._offset, y = e.clientY - r.top - fl.yaxis._offset;
    if (x < 0 || x > fl.xaxis._length || y < 0 || y > fl.yaxis._length) { return null; }
    return {gd: gd, tree: tree, y: y, ax: fl.yaxis, line: fl.yaxis.l2p(tree.cut)};
  };
  // the cut at y px: a distance the slider can hold
  var cutAt = function (ax, tree, y) {
    var top = Math.ceil(1.02e3 * tree.joins[tree.joins.length - 1]) / 1e3;
    return Math.round(1e3 * Math.min(Math.max(ax.p2l(y), 0.001), Math.max(top, 0.01))) / 1e3;
  };
  var say = function (tree, cut) {
    var r = document.getElementById('cursor_readout'), k = 1;
    tree.joins.forEach(function (h) { if (h > cut) { k += 1; } });
    if (r) { r.textContent = 'cut at ' + cut.toFixed(3) + ': ' + k + ' cluster' + (k > 1 ? 's' : ''); }
  };
  var lineOf = function (gd) { return gd.querySelector('.shapelayer path[data-index="0"]'); };
  var send = function (gd, tree, cut, el) {
    if (cut === Math.round(1e3 * tree.cut) / 1e3) { if (el) { el.style.transform = ''; } return; }
    var clear = function () {
      if (el) { el.style.transform = ''; }
      if (gd.removeListener) { gd.removeListener('plotly_afterplot', clear); }
    };
    if (gd.on) { gd.on('plotly_afterplot', clear); }
    setTimeout(clear, 5000);
    window.dash_clientside.set_props('cl_cut', {value: cut});
  };

  window.addEventListener('mousedown', function (e) {
    press = null;
    if (e.button !== 0 || e.altKey || e.shiftKey || e.ctrlKey || window._rpRuler) { return; }
    var t = at(e);
    if (!t) { return; }
    clearTimeout(timer);
    if (Math.abs(t.y - t.line) <= NEAR) {
      e.preventDefault(); e.stopPropagation();          // not a box zoom
      drag = {gd: t.gd, tree: t.tree, ax: t.ax, line: t.line, y0: e.clientY, y: t.y, cut: t.tree.cut, el: lineOf(t.gd)};
    } else {
      press = {x: e.clientX, y: e.clientY, n: e.detail, t: t};     // (Plotly covers the page until the release)
    }
  }, true);

  window.addEventListener('mousemove', function (e) {
    if (drag) {
      e.preventDefault(); e.stopPropagation();
      drag.cut = cutAt(drag.ax, drag.tree, drag.line + e.clientY - drag.y0);
      drag.moved = drag.moved || Math.abs(e.clientY - drag.y0) >= 2;
      if (drag.el) { drag.el.style.transform = 'translateY(' + (drag.ax.l2p(drag.cut) - drag.line) + 'px)'; }
      say(drag.tree, drag.cut);
      return;
    }
    var t = e.buttons ? null : at(e), near = t && Math.abs(t.y - t.line) <= NEAR;
    var el = near ? t.gd.querySelector('.xy .nsewdrag, .nsewdrag') : null;
    if (hand && hand !== el) { hand.style.cursor = ''; }
    if (el) { el.style.cursor = 'ns-resize'; }
    hand = el;
  }, true);

  window.addEventListener('mouseup', function (e) {
    if (drag) {
      var d = drag;
      drag = null;
      e.preventDefault(); e.stopPropagation();
      if (d.moved) { send(d.gd, d.tree, d.cut, d.el); }
      return;
    }
    var p = press, t = p && p.t;
    press = null;
    if (!t || p.n > 1 || Math.abs(e.clientX - p.x) + Math.abs(e.clientY - p.y) >= STILL) { return; }
    // a pattern or a cluster's number under the mouse: its own click; below the leaves: nothing
    if ((t.gd._hoverdata || []).length || t.ax.p2l(t.y) <= 0) { return; }
    timer = setTimeout(function () { send(t.gd, t.tree, cutAt(t.ax, t.tree, t.y), null); }, 350);     // not a double click
  }, true);
}());

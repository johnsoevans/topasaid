/* The plot drawn for its real size, for topasaid_plotter.py. Dash serves this folder
   (assets_folder) and loads every .css and .js file in it, in name order. */

// The server draws the plot at a size in px (fonts, hkl lanes and peak labels are worked out for
// it), so it is not stretched here: the page watches the plot area and, once a resize has been
// still for 0.3 s, sends its size once (the plot_size store); the server redraws at that size
// (RietApp.fit_window). Nothing is sent during a drag, nor when the size has not changed. The
// first size goes at once (50 ms), whatever it is: the server draws nothing until it has one.
(function () {
  var last = null, timer = null, first = true;
  var measure = function (el) {
    var cs = getComputedStyle(el), ro = document.getElementById('cursor_readout');
    var w = el.clientWidth - parseFloat(cs.paddingLeft) - parseFloat(cs.paddingRight);
    var h = el.clientHeight - parseFloat(cs.paddingTop) - parseFloat(cs.paddingBottom)
            - (ro ? ro.offsetHeight : 0);
    return {w: Math.floor(w) - 1, h: Math.floor(h) - 1};
  };
  var send = function (el) {
    var s = measure(el);
    if (!first && (s.w < 100 || s.h < 80)) { return; }    // hidden, or a window too small to draw in
    first = false;
    if (last && Math.abs(last.w - s.w) < 3 && Math.abs(last.h - s.h) < 3) { return; }
    last = s;
    window.dash_clientside.set_props('plot_size', {data: s});
  };
  var start = function () {
    var el = document.getElementById('plot_area'), dc = window.dash_clientside;
    if (!el || !window.ResizeObserver || !dc || !dc.set_props) { setTimeout(start, 200); return; }
    new ResizeObserver(function () {
      if (timer) { clearTimeout(timer); }
      timer = setTimeout(function () { timer = null; send(el); }, first ? 50 : 300);
    }).observe(el);
  };
  start();
})();

// The side panel can be widened by dragging its corner (plotter.css): the name over it in the top
// bar follows its width (--rp-side-w), so its edge line still continues the panel's.
(function () {
  var start = function () {
    var side = document.querySelector('.rp-side'), root = document.getElementById('app_root');
    if (!side || !root || !window.ResizeObserver) { setTimeout(start, 200); return; }
    new ResizeObserver(function () {
      if (side.offsetWidth > 0) { root.style.setProperty('--rp-side-w', side.offsetWidth + 'px'); }
    }).observe(side);
  };
  start();
})();

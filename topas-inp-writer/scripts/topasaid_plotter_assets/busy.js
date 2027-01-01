/* "Drawing 1000 patterns…" and a wait cursor while a slow drawing is on its way, for topasaid_plotter.py.
   Dash serves this folder (assets_folder) and loads every .css and .js file in it, in name order. */

// The page asks the server for a new figure (update's reply), then Plotly draws it, and nothing on the
// page can change while it does. So the note goes up while the page still waits for the server: at once
// when many patterns are ticked, else only if the reply takes more than 0.7 s. It goes when Plotly says
// it has drawn, or, when the reply held no new figure, soon after the reply. It costs one look at the start of each
// request; the ticked rows are counted only for a figure in a view of many patterns.
(function () {
  var MANY = 200, LATE = 700, note = null, late = null, end = null, waiting = 0;
  var view = function () {
    var v = document.querySelector('#view input:checked');
    return v ? v.value : '';
  };
  var ticked = function () {
    return ['overlay', 'waterfall', 'surface'].indexOf(view()) < 0 ? 0 :
        window._rpTicked();
  };
  var hide = function () {
    clearTimeout(late); clearTimeout(end);
    if (note) { note.remove(); note = null; document.body.classList.remove('rp-busy'); }
  };
  var show = function (n) {
    var area = document.getElementById('plot_area');
    if (note || !area) { return; }
    var b = area.getBoundingClientRect();
    note = document.createElement('div');
    note.className = 'rp-busy-note';
    note.textContent = n > 1 ? 'Drawing ' + n + ' patterns…' : 'Drawing…';
    note.style.left = (b.left + b.width / 2) + 'px';
    note.style.top = (b.top + 40) + 'px';
    document.body.appendChild(note);
    document.body.classList.add('rp-busy');
  };
  var listen = function () {                 // the plot's own 'drawn' event (once for each plot element)
    var gd = document.querySelector('#graph .js-plotly-plot');
    if (gd && gd.on && !gd._rpBusy) {
      gd._rpBusy = true;
      gd.on('plotly_afterplot', function () { if (!waiting) { hide(); } });
    }
  };
  var fetch0 = window.fetch;
  window.fetch = function (url, opt) {
    var body = opt && opt.body, reply = fetch0.apply(this, arguments);
    if (typeof body !== 'string' || body.slice(0, 40).indexOf('"output":"..graph.figure') < 0) { return reply; }
    listen();
    waiting += 1;
    clearTimeout(late); clearTimeout(end);
    var n = ticked();
    if (n >= MANY && view() !== 'surface') { show(n); } else { late = setTimeout(function () { show(n); }, LATE); }
    var over = function () {
      waiting -= 1;
      if (waiting) { return; }
      clearTimeout(late);
      listen();
      end = setTimeout(hide, 1000);          // (runs only once the page is free again)
    };
    reply.then(over, over);
    return reply;
  };
})();

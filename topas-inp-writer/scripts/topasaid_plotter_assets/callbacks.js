/* The clientside callbacks for topasaid_plotter.py. Dash serves this folder (assets_folder) and loads every
   .css and .js file in it, in name order. */

// Registered as ClientsideFunction('tplot', <name>) in topasaid_plotter.py.
window.dash_clientside = Object.assign({}, window.dash_clientside);
window.dash_clientside.tplot = {
  // The cursor readout above the plot, all in the browser (no server call per mouse move): the
  // x under the mouse in 2θ, d and Q (from the axis shown and the wavelength); two clicks measure
  // the difference, a third starts again; a new plot clears the marks.
  cursor: function(hover, click, info) {
    var dc = window.dash_clientside, trig = dc.callback_context.triggered.map(function (t) { return t.prop_id; });
    if (!info) { window._rpMarks = []; return ''; }
    if (trig.indexOf('cursor_info.data') >= 0) { window._rpMarks = []; }
    var conv = function (x) {
      var d = null, tt = null, lam = info.lam;
      if (info.unit === 'd') { d = x; } else if (info.unit === 'Q') { d = 2 * Math.PI / x; }
      else if (info.axis === '2theta') { tt = x; } else { return null; }
      if (tt === null && lam && lam / (2 * d) <= 1) { tt = 360 / Math.PI * Math.asin(lam / (2 * d)); }
      if (d === null && lam) { d = lam / (2 * Math.sin(tt * Math.PI / 360)); }
      return {tt: tt, d: d, q: d ? 2 * Math.PI / d : null};
    };
    var fmt = function (c, x, dlt) {
      if (!c) { return (info.axis === 'tof' ? 'TOF ' : 'x ') + x.toPrecision(7); }
      var out = [];
      if (c.tt !== null) { out.push((dlt ? 'Δ2θ ' : '2θ ') + c.tt.toFixed(4) + '°'); }
      if (c.d !== null) { out.push((dlt ? 'Δd ' : 'd ') + c.d.toFixed(5) + ' Å'); }
      if (c.q !== null) { out.push((dlt ? 'ΔQ ' : 'Q ') + c.q.toFixed(5) + ' Å⁻¹'); }
      return out.join('   ');
    };
    var px = function (ev) {          // a waterfall drawn with an x step keeps the true x in customdata
      var p = ev && ev.points && ev.points[0];
      if (p && info.wf && info.wf.xstep && typeof p.customdata === 'number') { return p.customdata; }
      return (p && typeof p.x === 'number') ? p.x : null;
    };
    var m = window._rpMarks || [];
    if (trig.indexOf('graph.clickData') >= 0 && px(click) !== null && !window._rpShift && !window._rpMod
        && info.view !== 'surface') {
      m = (m.length === 1) ? [m[0], px(click)] : [px(click)];
    }
    window._rpMarks = m;
    var text = '', x = px(hover);
    if (x !== null) { text = fmt(conv(x), x, false); }
    if (m.length === 2) {
      var a = conv(m[0]), b = conv(m[1]), dl;
      if (a && b) {
        dl = {tt: (a.tt !== null && b.tt !== null) ? Math.abs(b.tt - a.tt) : null,
              d: (a.d !== null && b.d !== null) ? Math.abs(b.d - a.d) : null,
              q: (a.q !== null && b.q !== null) ? Math.abs(b.q - a.q) : null};
      }
      text += (text ? '      |      ' : '') + 'measured: ' + fmt(dl || null, Math.abs(m[1] - m[0]), true);
    } else if (m.length === 1) {
      text += (text ? '      |      ' : '') + 'click a second point to measure';
    }
    return text;
  },

  // Mouse on the plot, installed once (cursor_info: None in trends, 'wf' = the waterfall steps drawn):
  // - waterfall, middle-button drag: sets the y and x steps so that the top pattern follows the mouse
  // (pseudo 3D); the page slides the patterns while dragging, the server redraws on release;
  // - wheel: pans x (away from you = to the left, x min smaller); Shift + wheel zooms x about the
  // mouse (away = narrower). The page moves the axis at once; the server gets it as a box zoom of
  // x (relayoutData) once the wheel has been still for 0.3 s.
  drag: function(info) {
    window._rpInfo = info || null;
    window._rpWf = info ? info.wf : null;
    if (window._rpDragOn) { return window.dash_clientside.no_update; }
    window._rpDragOn = true;
    var drag = null, last = 0;
    var send = function (v) {
      window.dash_clientside.set_props('mp_offset', {value: v.y});
      window.dash_clientside.set_props('mp_xoffset', {value: v.x});
    };
    var calc = function (e) {
      var w = drag.wf, top = Math.max(w.top, 1e-9);
      var dx = (e.clientX - drag.x0) / drag.xlen * drag.xspan;
      var dy = -(e.clientY - drag.y0) / drag.ylen * drag.yspan;
      var x = w.xoff + (w.xbase ? dx / top / w.xbase * 100 : 0);
      var y = Math.max(0, w.yoff + (w.tall ? dy / top / w.tall * 100 : 0));
      return {x: Math.round(x * 10) / 10, y: Math.round(y * 10) / 10};
    };
    var say = function (v) {
      var r = document.getElementById('cursor_readout');
      if (r) { r.textContent = 'waterfall step: y ' + v.y + ' % of the tallest, x ' + v.x + ' % of the range'; }
    };
    // Fast preview: each pattern's traces slide in the page (an SVG transform: no redraw by the
    // server) by its level (wf.levels, per trace index) times the change of step; the server
    // redraws once, on release. Without levels (an older figure), the old way: a redraw every 0.3 s.
    var groups = function (gd, w) {
      if (!w || !w.levels) { return null; }
      var out = [];
      Array.prototype.forEach.call(gd.querySelectorAll('g.trace.scatter'), function (el) {
        var cd = el.__data__, t = cd && cd[0] && cd[0].trace;
        var lev = t ? w.levels[t.index] : null;
        if (lev !== null && lev !== undefined) { out.push({el: el, lev: lev}); }
      });
      return out.length ? out : null;
    };
    var slide = function (v) {
      var w = drag.wf;
      var px = ((v.x - w.xoff) / 100 * w.xbase) * drag.xlen / drag.xspan;      // per level
      var py = -((v.y - w.yoff) / 100 * w.tall) * drag.ylen / drag.yspan;
      drag.groups.forEach(function (g) {
        g.el.style.transform = 'translate(' + (g.lev * px) + 'px,' + (g.lev * py) + 'px)';
      });
    };
    var unslide = function (gd, gs) {           // once the server's redraw is in (or 5 s at most)
      var done = false, clear = function () {
        if (done) { return; }
        done = true;
        gs.forEach(function (g) { g.el.style.transform = ''; });
        if (gd.removeListener) { gd.removeListener('plotly_afterplot', clear); }
      };
      if (gd.on) { gd.on('plotly_afterplot', clear); }
      setTimeout(clear, 5000);
    };
    document.addEventListener('mousedown', function (e) {
      var g = document.getElementById('graph');
      if (g && g.contains(e.target)) {          // for click and cursor
        window._rpMod = !!(e.ctrlKey || e.metaKey); window._rpShift = !!e.shiftKey;
      }
      if (e.button !== 1 || !window._rpWf || !g || !g.contains(e.target)) { return; }
      var gd = g.querySelector('.js-plotly-plot') || g, fl = gd._fullLayout;
      if (!fl || !fl.xaxis || !fl.yaxis) { return; }
      e.preventDefault(); e.stopPropagation();
      drag = {x0: e.clientX, y0: e.clientY, wf: window._rpWf, gd: gd,
              xlen: fl.xaxis._length, xspan: fl.xaxis.range[1] - fl.xaxis.range[0],
              ylen: fl.yaxis._length, yspan: fl.yaxis.range[1] - fl.yaxis.range[0]};
      try { drag.groups = groups(gd, window._rpWf); } catch (err) { drag.groups = null; }
      document.body.style.cursor = 'move';
    }, true);
    window.addEventListener('mousemove', function (e) {
      if (!drag) { return; }
      e.preventDefault(); e.stopPropagation();
      var v = calc(e), now = Date.now();
      say(v);
      if (drag.groups) { slide(v); return; }
      if (now - last > 300) { last = now; send(v); }
    }, true);
    window.addEventListener('mouseup', function (e) {
      if (!drag) { return; }
      e.preventDefault(); e.stopPropagation();
      var v = calc(e);
      if (drag.groups) { slide(v); unslide(drag.gd, drag.groups); }
      send(v);
      drag = null;
      document.body.style.cursor = '';
    }, true);
    var pend = null, timer = null, frame = null;
    document.addEventListener('wheel', function (e) {
      var g = document.getElementById('graph');
      if (!window._rpInfo || drag || !g || !g.contains(e.target)) { return; }
      var gd = g.querySelector('.js-plotly-plot') || g, fl = gd._fullLayout;
      var d = e.deltaY || e.deltaX;                // Shift turns the wheel sideways in some browsers
      if (!fl || !fl.xaxis || !fl.xaxis.range || !d) { return; }
      e.preventDefault(); e.stopPropagation();
      var xa = fl.xaxis, r = pend || xa.range.slice(), span = r[1] - r[0], away = d < 0;
      // how far: one mouse-wheel notch (about 100 px) = one step; a trackpad's many small events
      // add up to the same for the same finger travel (deltaMode 1 = lines, 2 = pages)
      var px = Math.abs(d) * (e.deltaMode === 1 ? 33 : e.deltaMode === 2 ? 400 : 1);
      var k = Math.min(px / 100, 3);
      if (e.shiftKey) {                            // zoom about the mouse
        var f = Math.pow(away ? 0.8 : 1.25, k);
        var u = (e.clientX - gd.getBoundingClientRect().left - xa._offset) / xa._length;
        var c = r[0] + Math.min(Math.max(u, 0), 1) * span;
        r = [c - (c - r[0]) * f, c + (r[1] - c) * f];
      } else {                                     // pan a tenth of the range
        var s = (away ? -0.1 : 0.1) * k * span;
        r = [r[0] + s, r[1] + s];
      }
      pend = r;
      // Fast preview, as the waterfall drag: the page moves the x axis itself (Plotly.react with the
      // same traces: no relayout event, so nothing goes to the server) at most once a frame; the
      // server redraws once, when the wheel has been still for 0.3 s (its Y max, ranges, boxes)
      if (!frame) {
        frame = window.requestAnimationFrame(function () {
          frame = null;
          if (!pend) { return; }
          var lay = Object.assign({}, gd.layout);
          lay.xaxis = Object.assign({}, gd.layout.xaxis, {range: pend.slice(), autorange: false});
          window.Plotly.react(gd, gd.data, lay);
        });
      }
      if (timer) { clearTimeout(timer); }
      timer = setTimeout(function () {
        timer = null;
        var q = pend; pend = null;
        window.dash_clientside.set_props('graph', {relayoutData: {'xaxis.range[0]': q[0], 'xaxis.range[1]': q[1]}});
      }, 300);
    }, {capture: true, passive: false});
    return window.dash_clientside.no_update;
  },

  // Clicks on the plot in the multi views (the modifiers are noted by drag's mousedown listener):
  // overlay / waterfall: Shift-click on a curve makes it the one shown (mp_click), Ctrl-click adds
  // it to the list's selection or takes it out, a plain click measures (cursor). Surface: a click
  // on a row shows and selects it, Shift-click selects the rows from the last one, Ctrl-click adds
  // or removes one (rows.js's _rpPick). Right-click unticks a pattern (rows.js).
  click: function(click, info) {
    var no = window.dash_clientside.no_update, p = click && click.points && click.points[0];
    if (!p || !info || !info.multi) { return no; }
    var mode = window._rpShift ? 'shift' : (window._rpMod ? 'ctrl' : 'plain');
    if (info.view === 'surface') {
      if (p.curveNumber !== 0 || !info.rows || typeof p.y !== 'number' || !window._rpPick) { return no; }
      var best = -1, d = Infinity;
      info.rows_y.forEach(function (y, i) { if (Math.abs(y - p.y) < d) { d = Math.abs(y - p.y); best = i; } });
      if (best >= 0) { window._rpPick('mp_rows', info.rows[best], mode, info.rows); }
      return no;
    }
    if (mode === 'ctrl') {
      var k = info.traces && info.traces[p.curveNumber];
      if (k && window._rpPick) { window._rpPick('mp_rows', k, 'ctrl'); }
      return no;
    }
    if (mode !== 'shift') { return no; }
    return {curve: p.curveNumber, y: p.y, ctrl: false, t: Date.now()};
  },

  // The side panel (RietApp.page_callbacks): a rail icon shows its panel; the active one's icon
  // hides the side panel (the plot takes the width) and shows it again. state: {keys, active, open}.
  // Outputs: each panel's style, each rail button's class, the side panel's class, the state,
  // the rail's status icon (shown while the panel is hidden; a click on it shows the panel).
  panel: function() {
    var args = Array.prototype.slice.call(arguments), st = args[args.length - 1] || {};
    var keys = st.keys || [], active = st.active, open = st.open !== false;
    var trig = String(window.dash_clientside.callback_context.triggered_id || '');
    var k = trig.replace(/^rail_/, '');
    var view = args[args.length - 3], to = {overlay: 'multi', waterfall: 'multi', surface: 'multi', trends: 'trends'};
    if (trig === 'model_clear') { active = 'files'; open = true; }      // New: start again from Open / import
    else if (trig === 'view') {                                // the user picked a view: its panel, if one is shown
      if (!open || !to[view] || keys.indexOf(to[view]) < 0) { return window.dash_clientside.no_update; }
      active = to[view];
    } else if (k === 'status') { open = true; }           // the status icon: the last panel again
    else if (keys.indexOf(k) >= 0) {
      if (k === active && open) { open = false; } else { active = k; open = true; }
    }
    return keys.map(function (x) { return x === active ? {} : {display: 'none'}; })
      .concat(keys.map(function (x) { return 'rp-rail-btn' + (x === active && open ? ' active' : ''); }))
      .concat(['rp-side' + (open ? '' : ' rp-hidden'), {keys: keys, active: active, open: open},
               open ? {display: 'none'} : {}]);
  },

  // The manual beside the plot: the rail's Help icon shows or hides it, its Close button hides it.
  help: function(_n, _c, style) {
    var show = window.dash_clientside.callback_context.triggered_id === 'rail_help'
               && (style || {}).display === 'none';
    return [show ? {} : {display: 'none'}, 'rp-rail-btn' + (show ? ' active' : '')];
  },

  // Light / dark: the rail's toggle and Style settings' switch set the Theme setting (the hidden
  // 'theme' box: light | dark, saved, and drawn by the figure) and keep each other in step;
  // theme_page follows it with Bootstrap's colour mode on the page.
  theme_sync: function(_n, sw, theme) {
    var trig = window.dash_clientside.callback_context.triggered_id;
    var dark = trig === 'rail_theme' ? theme !== 'dark' : !!sw;
    return [dark ? 'dark' : 'light', dark];
  },
  theme_page: function(theme) {
    document.documentElement.setAttribute('data-bs-theme', theme === 'dark' ? 'dark' : 'light');
    return window.dash_clientside.no_update;
  },

  // The Model drop-down's hover text: the model note (how many files, from where).
  model_title: function(note) { return typeof note === 'string' ? note : ''; },

  // The top bar's 'Models:' (or 'File:' when one file is open: no Model drop-down).
  nav_label: function(style) { return (style || {}).display === 'none' ? 'File:' : 'Models:'; },

  // The empty-plot card's buttons press the Open / import panel's Open…, Open folder… and Open
  // session… (which need not be shown).
  click_other: function() {
    var to = {empty_open: 'open_btn', empty_open_dir: 'open_dir', empty_open_session: 'session_open'}[
      window.dash_clientside.callback_context.triggered_id];
    var b = to && document.getElementById(to);
    if (b) { b.click(); }
    return window.dash_clientside.no_update;
  },

  // Display: the AsLS boxes grey out when the background model is rolling (they do nothing then).
  asls_dim: function(est) { return est === 'rolling' ? 'rp-off' : ''; },

  // New (model_clear) empties the Search match chemistry box too.
  clear_text: function() { return ''; },

  // A session opened (session_reload set): the page reloads, so its layout shows the session.
  reload_page: function(t) {
    if (t) { window.location.reload(); }
    return '';
  },

  // Exports rendered by the page (the server's export_routes): one image, the figure on screen or
  // the one sent (req.fig), posted to the server under the job's token.
  export_one: async function(req) {
    if (!req) { return window.dash_clientside.no_update; }
    var out = {token: req.token, name: req.name, error: null};
    try {
      var gd = document.querySelector('#graph .js-plotly-plot');
      var src = req.fig || gd, L = req.fig ? req.fig.layout : gd.layout;
      var u = await Plotly.toImage(src, {format: req.fmt, width: L.width, height: L.height, scale: req.scale});
      var r = await (await fetch('_tplot/img/' + req.token + '/0', {method: 'POST', body: u})).json();
      out.error = r.error || null;
    } catch (e) { out.error = String((e && e.message) || e); }
    return out;
  },

  // Export all models: each figure fetched, drawn off screen, rendered and posted back in turn, so only
  // one is in memory at a time; the status line counts them.
  export_all: async function(req) {
    if (!req || !req.token) { return window.dash_clientside.no_update; }
    var dc = window.dash_clientside, done = 0, bad = [];
    var div = document.createElement('div');
    div.style.position = 'absolute'; div.style.left = '-10000px'; div.style.top = '0';
    document.body.appendChild(div);
    try {
      for (var i = 0; i < req.n; i++) {
        try {
          var f = await (await fetch('_tplot/fig/' + req.token + '/' + i)).json();
          if (f.error) { throw new Error(f.error); }
          await Plotly.newPlot(div, f.data, f.layout, {staticPlot: true});
          var u = await Plotly.toImage(div, {format: 'png', width: f.layout.width, height: f.layout.height,
                                             scale: req.scale});
          var r = await (await fetch('_tplot/img/' + req.token + '/' + i, {method: 'POST', body: u})).json();
          if (r.error) { throw new Error(r.error); }
          done++;
        } catch (e) { bad.push(req.names[i] + ': ' + ((e && e.message) || e)); }
        Plotly.purge(div);
        dc.set_props('export_status', {children: 'Rendering… ' + (i + 1) + ' of ' + req.n});
      }
    } finally { document.body.removeChild(div); }
    return {token: req.token, done: done, bad: bad};
  }

};

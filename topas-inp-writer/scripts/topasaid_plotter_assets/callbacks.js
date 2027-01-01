/* The clientside callbacks for topasaid_plotter.py. Dash serves this folder (assets_folder) and loads every
   .css and .js file in it, in name order. */

// Registered as ClientsideFunction('tplot', <name>) in topasaid_plotter.py.
window.dash_clientside = Object.assign({}, window.dash_clientside);
window.dash_clientside.tplot = {
  // The colours of the lists' rows, one value for all of them: rows.js paints the colour boxes.
  // The pattern list's rows and their state from the server: drawn by patterns.js.
  pattern_list: function (rows, state) {
    window._rpPatterns(rows, state);
    return window.dash_clientside.no_update;
  },
  row_colours: function (c) {
    window._rpColours = c || {};
    if (window._rpPaint) { window._rpPaint(); }
    return window.dash_clientside.no_update;
  },
  // Overlay / waterfall, another pattern shown: only the styles that differ are changed (RietApp's
  // figure_step), not the whole figure. p: base (the figure sent whole that p.set and p.ann are worked
  // out from), set {trace: {'line.width': value ...}}, ann (its annotations; null = the base's), top
  // [the highlighted patterns' traces, the current one's], to lie over the others, lie (the patterns'
  // traces, the lowest first). What an earlier step
  // changed goes back to the base's own value first, so a step that never arrived does no harm.
  step: function (p) {
    var no = window.dash_clientside.no_update, gd = document.querySelector('#graph .js-plotly-plot');
    if (!p || !gd || !gd.data || !window.Plotly) { return no; }
    var get = function (o, path) { return path.split('.').reduce(function (q, k) { return q === undefined || q === null ? undefined : q[k]; }, o); };
    var st = window._rpStep;
    if (!st || st.base !== p.base) { st = window._rpStep = {base: p.base, was: {}, ann: gd.layout.annotations || [], annNow: false}; }
    var want = {}, props = {};
    Object.keys(st.was).forEach(function (i) { want[i] = Object.assign({}, st.was[i]); });
    Object.keys(p.set).forEach(function (i) {
      st.was[i] = st.was[i] || {}; want[i] = want[i] || {};
      Object.keys(p.set[i]).forEach(function (k) {
        if (!(k in st.was[i])) { st.was[i][k] = get(gd.data[i], k); }
        want[i][k] = p.set[i][k];
      });
    });
    var idx = Object.keys(want).filter(function (i) {
      return Object.keys(want[i]).some(function (k) { return get(gd.data[i], k) !== want[i][k]; });
    });
    idx.forEach(function (i) { Object.keys(want[i]).forEach(function (k) { props[k] = 1; }); });
    var upd = {};
    Object.keys(props).forEach(function (k) {           // undefined: that trace keeps its value
      upd[k] = idx.map(function (i) { return want[i][k]; });
    });
    gd.data.forEach(function (t) { delete t.zorder; });
    var lay = (p.ann || st.annNow) ? {annotations: p.ann || st.ann} : null;
    st.annNow = !!p.ann;
    if (lay && idx.length) { window.Plotly.update(gd, upd, lay, idx.map(Number)); }
    else if (lay) { window.Plotly.relayout(gd, lay); }
    else if (idx.length) { window.Plotly.restyle(gd, upd, idx.map(Number)); }
    // on top: the curves are moved in the page; zorder says the same to an export or a later redraw
    var at = {};
    p.lie.forEach(function (t, n) { at[t] = n; });
    st.lie = p.lie;
    p.top.forEach(function (ts, z) { ts.forEach(function (t) { if (gd.data[t]) { gd.data[t].zorder = z + 1; } }); });
    Array.prototype.forEach.call(gd.querySelectorAll('.scatterlayer'), function (box) {
      Array.prototype.map.call(box.querySelectorAll('g.trace.scatter'), function (el) {
        var cd = el.__data__, t = cd && cd[0] && cd[0].trace;
        return {el: el, i: t ? (t.index in at ? at[t.index] : 1e6 + t.index) : -1};
      }).sort(function (a, b) { return a.i - b.i; })
        .forEach(function (x) { x.el.parentNode.appendChild(x.el); });
    });
    return no;
  },
  // Grey out the controls that do nothing in the view drawn (their wrappers: ui.py's _dim).
  dim: function (state) {
    var on = (state && state.on) || {};
    document.querySelectorAll('[id*=\'"type":"dim"\']').forEach(function (el) {
      var o = on[JSON.parse(el.id).key.split(':')[0]] === false ? '0.45' : '';
      if (el.style.opacity !== o) { el.style.opacity = o; }
    });
    return window.dash_clientside.no_update;
  },
  // The cursor readout above the plot, all in the browser (no server call per mouse move): the
  // x under the mouse in 2θ, d and Q (from the axis shown and the wavelength); two clicks measure
  // the difference (single view: plain clicks; every view: clicks with the ruler on, or Alt-clicks),
  // a third starts again; a new plot clears the marks.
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
    // measuring: any click with the ruler on (every view); else a plain click in the single view and
    // an Alt-click in overlay, waterfall and surface (a plain click there selects, as in the pattern list)
    var measure = !window._rpLabel && (window._rpRuler || (info.multi ? window._rpAlt : (!window._rpShift && !window._rpMod)));
    if (trig.indexOf('graph.clickData') >= 0 && px(click) !== null && measure) {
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
    } else if (window._rpRuler) {
      text += (text ? '      |      ' : '') + 'ruler on: click two points to measure';
    } else if (window._rpLabel) {
      text += (text ? '      |      ' : '') + 'label on: click a peak to label it';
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
        window._rpMod = !!(e.ctrlKey || e.metaKey); window._rpShift = !!e.shiftKey; window._rpAlt = !!e.altKey;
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

  // Clicks on the plot in the multi views (the modifiers are noted by drag's mousedown listener), as
  // in the pattern list (rows.js's _rpPick): a click on a curve (overlay, waterfall) or a row (surface)
  // shows that pattern and selects it alone; Shift-click selects the block from the last one clicked,
  // in the order drawn; Ctrl-click (Cmd on a Mac) adds one to the selection, or takes it out. With the
  // ruler on, or Alt held, a click measures instead (cursor; a plain click in the single view).
  // Right-click unticks a pattern (rows.js).
  click: function(click, info) {
    var no = window.dash_clientside.no_update, p = click && click.points && click.points[0];
    if (!p || !info || !info.multi || window._rpAlt || window._rpRuler || window._rpLabel || !window._rpPick) { return no; }
    var mode = window._rpShift ? 'shift' : (window._rpMod ? 'ctrl' : 'plain'), k = null;
    if (info.view === 'surface') {
      if (p.curveNumber >= (info.map_n || 1) || !info.rows || typeof p.y !== 'number') { return no; }
      var best = -1, d = Infinity;
      info.rows_y.forEach(function (y, i) { if (Math.abs(y - p.y) < d) { d = Math.abs(y - p.y); best = i; } });
      k = best >= 0 ? info.rows[best] : null;
    } else {
      k = info.traces && info.traces[p.curveNumber];
    }
    if (k) { window._rpPick('mp_rows', k, mode, info.rows || undefined); }
    return no;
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
      // the clusters' tree (Trends) and the overlays it leads to are worked from their own panel
      var tree = document.querySelector('#nmf_trends input:checked');
      if (active === 'nmf' && tree && tree.value === 'tree') { return window.dash_clientside.no_update; }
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
  // Shown, it opens at the section of the panel showing (its part, id man_<key>: the manual's
  // '<!-- panel: key -->' marks); at the top for Open / import, with no panel showing, or for a
  // panel the manual has no part for. Only when opened: switching panels later leaves it be.
  help: function(_n, _c, style, ps) {
    var show = window.dash_clientside.callback_context.triggered_id === 'rail_help'
               && (style || {}).display === 'none';
    if (show) {
      var key = ps && ps.open && ps.active !== 'files' ? ps.active : null;
      setTimeout(function() {            // after Dash has shown the pane
        var pane = document.getElementById('help_panel');
        var part = key && document.getElementById('man_' + key);
        if (!pane) return;
        if (part) part.scrollIntoView({block: 'start'});
        else pane.scrollTop = 0;
      }, 60);
    }
    return [show ? {} : {display: 'none'}, 'rp-rail-btn' + (show ? ' active' : '')];
  },

  // Light / dark: the icon above the plot and Preset themes' switch set the Theme setting (the hidden
  // 'theme' box: light | dark, saved, and drawn by the figure) and keep each other in step;
  // theme_page follows it with Bootstrap's colour mode on the page.
  theme_sync: function(_n, sw, theme) {
    var trig = window.dash_clientside.callback_context.triggered_id;
    var dark = trig === 'tool_theme' ? theme !== 'dark' : !!sw;
    return [dark ? 'dark' : 'light', dark];
  },
  theme_page: function(theme) {
    document.documentElement.setAttribute('data-bs-theme', theme === 'dark' ? 'dark' : 'light');
    return window.dash_clientside.no_update;
  },

  // The icons above the plot (Page.plot_tools): a click switches the setting its panel control holds.
  tools: function(_a, _b, _c, autoY, show, mode) {
    var trig = window.dash_clientside.callback_context.triggered_id, no = window.dash_clientside.no_update;
    show = show || [];
    return [trig === 'tool_auto_y' ? !(autoY === true || (Array.isArray(autoY) && autoY.length > 0)) : no,
            trig === 'tool_bkg' ? (show.indexOf('bkg') >= 0 ? show.filter(function (v) { return v !== 'bkg'; })
                                                            : show.concat('bkg')) : no,
            trig === 'tool_sub' ? (mode === 'subtract' ? 'include' : 'subtract') : no];
  },
  // ... and follows it, however it was changed: blue when on, faint where it does nothing.
  tools_mark: function(autoY, show, mode, phases, theme, state) {
    var on = (state && state.on) || {}, sub = mode === 'subtract';
    var cls = function (lit, works) { return 'rp-ruler' + (lit ? ' active' : '') + (works === false ? ' rp-off' : ''); };
    return [cls(autoY === true || (Array.isArray(autoY) && autoY.length > 0), on.auto_y),
            cls((show || []).indexOf('bkg') >= 0, on.show !== false && !sub), cls(sub, on.bkg),
            cls(!!phases && phases !== 'none', on.ph_mode), cls(theme === 'dark')];
  },
  // The icons for what is drawn and for many patterns. calc and legend set what the view shown has: Multiple
  // patterns' Show and Names in overlay and waterfall, else Plot options.
  tools_more: function() {
    var a = Array.prototype.slice.call(arguments, 8), no = window.dash_clientside.no_update, out = [no, no, no, no, no, no, no];
    var trig = window.dash_clientside.callback_context.triggered_id.replace('tool_', ''), show = a[1] || [], ph = a[2] || [];
    var view = (a[8] || {}).view, multi = view === 'overlay' || view === 'waterfall';
    var flip = function (v) { return show.indexOf(v) >= 0 ? show.filter(function (x) { return x !== v; }) : show.concat(v); };
    var say = function (t) { var r = document.getElementById('cursor_readout'); if (r) { r.textContent = t; } };
    if (trig === 'obs') {
      if (a[0] !== 'off') { window._rpObs = a[0]; }
      out[0] = a[0] === 'off' ? window._rpObs || 'line' : 'off';
    } else if (trig === 'calc' && multi) { out[3] = a[3] === 'calc' ? 'obs' : 'calc';
    } else if (trig === 'legend' && multi) { out[4] = a[4] === 'off' ? 'auto' : 'off';
    } else if (trig === 'hkl') {                             // ticks, sticks, none (from both together: none)
      out[2] = !ph.length ? ['ticks'] : ph.length === 1 && ph[0] === 'ticks' ? ['sticks'] : [];
      say('hkl: ' + (out[2][0] || 'none'));
    } else if (trig === 'focus') { out[5] = !(a[5] === true || (Array.isArray(a[5]) && a[5].length > 0));
    } else if (trig === 'colour') {
      var o = a[7] || [], i = (o.map(function (x) { return x.value; }).indexOf(a[6]) + 1) % Math.max(o.length, 1);
      if (o.length) { out[6] = o[i].value; say('colour by: ' + o[i].label); }
    } else { out[1] = flip(trig); }
    return out;
  },
  tools_more_mark: function(obs, show, ph, mpShow, names, focus, by, state) {
    var on = (state && state.on) || {}, view = state && state.view, multi = view === 'overlay' || view === 'waterfall';
    var cls = function (lit, works) { return 'rp-ruler' + (lit ? ' active' : '') + (works === false ? ' rp-off' : ''); };
    var has = function (v) { return (show || []).indexOf(v) >= 0; };
    return [cls(obs !== 'off', on.obs), cls(multi ? mpShow === 'calc' : has('calc'), multi || on.show), cls(has('diff'), on.show),
            cls(has('pie'), on.show), cls(multi ? names !== 'off' : has('legend'), multi || on.show),
            cls((ph || []).length > 0, on.ph_show), cls(focus === true || (Array.isArray(focus) && focus.length > 0), on.m_focus),
            cls(!!by && by !== 'auto', on.m_by)];
  },
  // The Phases as icon: the drop-down's next choice, from the current one; the readout line names it.
  phases_next: function(_n, mode, options) {
    var vals = options.map(function (o) { return o.value; }), i = (vals.indexOf(mode) + 1) % vals.length;
    var r = document.getElementById('cursor_readout');
    if (r) { r.textContent = 'phases as: ' + options[i].label; }
    return vals[i];
  },

  // The Model drop-down's hover text: the model note (how many files, from where).
  model_title: function(note) { return typeof note === 'string' ? note : ''; },

  // The top bar's 'Models:' (or 'File:' when one file is open: no Model drop-down).
  nav_label: function(style) { return (style || {}).display === 'none' ? 'File:' : 'Models:'; },

  // Manipulate pattern: the AsLS boxes grey out when the background model is rolling (they do nothing then).
  asls_dim: function(est) { return est === 'rolling' ? 'rp-off' : ''; },

  // Display and style' pull-down headings: a dot on each group with a setting that is not the preset's
  // (or, for those no preset has, the default).
  fold_dots: function() {
    var a = Array.prototype.slice.call(arguments), base = a.pop(), ps = base.presets[a.pop()] || {}, i = 0;
    var same = function (v, w) {
      if (v === null || v === undefined || (Array.isArray(v) && !v.length)) { v = ''; }
      if (typeof w === 'boolean') { return !!v === w; }
      if (typeof w === 'number') { return v !== '' && Math.abs(v - w) < 1e-9; }
      return String(v).toLowerCase() === String(w === null ? '' : w).toLowerCase();
    };
    return base.groups.map(function (g) {
      var all = true;
      g.forEach(function (k) { if (!same(a[i++], k in ps ? ps[k] : base.defaults[k])) { all = false; } });
      return all ? {display: 'none'} : {};
    });
  },

  // Search match step 2: what the matches line says the moment the chemistry changes, with the
  // seconds counting up (a timer here, no server call; it stops when the server's answer, the
  // number found, replaces the line and its .rp-secs).
  searching: function(q) {
    clearInterval(window._rpSearchTimer);
    if (!(q || '').trim()) { return 'set chemistry above then select here'; }
    var t0 = Date.now();
    window._rpSearchTimer = setInterval(function() {
      var s = document.querySelector('#lib_hits_note .rp-secs');
      if (!s) { clearInterval(window._rpSearchTimer); return; }
      s.textContent = Math.round((Date.now() - t0) / 1000) + ' s';
    }, 1000);
    return ['looking for chemistry matches (',
            {type: 'Span', namespace: 'dash_html_components', props: {className: 'rp-secs', children: '0 s'}},
            ')…'];
  },

  // Score+add, Score entries, More rounds: the job box at once. The server's start callback waits
  // for a library search that is still going on (it reads the search's rows), which took 4-6 s.
  // lib_job_tick then takes the box over (or hides it, when the server refuses the run).
  score_box: function(a, b, c) {
    return (a || b || c) ? [{}, 'Scoring: starting…', 0] : [window.dash_clientside.no_update,
      window.dash_clientside.no_update, window.dash_clientside.no_update];
  },

  // Single view: a legend entry clicked on or off. The server keeps it for the next drawings (leg_off).
  legend: function(rd) {
    var gd = document.querySelector('#graph .js-plotly-plot'), out = {on: [], off: []}, seen = {};
    if (!rd || !gd || !gd.data || !window._rpInfo || window._rpInfo.view !== 'single') {
      return window.dash_clientside.no_update;
    }
    gd.data.forEach(function (t) {
      if (t.legendgroup && !(t.legendgroup in seen)) {
        seen[t.legendgroup] = 1;
        out[t.visible === 'legendonly' ? 'off' : 'on'].push(t.legendgroup);
      }
    });
    return out;
  },

  // New (model_clear) empties the Search match chemistry box too.
  clear_text: function() { return ''; },
  // ... and blanks its n ≤ box (a number box: null, not '').
  clear_value: function() { return null; },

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
      var src = req.fig || gd, L = req.fig ? req.fig.layout : gd.layout, st = window._rpStep;
      if (!req.fig && st && st.lie && window._rpInfo && window._rpInfo.base === st.base) {
        // after a step the curves lie in another order than gd.data has them
        var at = {}; st.lie.forEach(function (t, n) { at[t] = n; });
        var ix = gd.data.map(function (_, t) { return t; }).sort(function (a, b) { return (a in at ? at[a] : 1e6 + a) - (b in at ? at[b] : 1e6 + b); });
        src = {data: ix.map(function (t) { return gd.data[t]; }), layout: gd.layout};
      }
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

// The ruler (the icon at the left of the readout line above the plot): while on (window._rpRuler),
// clicks on the plot measure in every view (tplot.cursor) and do not select patterns (tplot.click);
// the plot shows a crosshair. A click on the icon or Esc turns it off; Esc then leaves the pattern
// selection alone (this listener runs first and stops the key). Switching it on starts a new
// measurement.
(function () {
  var set = function (on) {
    window._rpRuler = on;
    window._rpMarks = [];
    var b = document.getElementById('ruler_btn'), a = document.getElementById('plot_area');
    var r = document.getElementById('cursor_readout');
    if (b) { b.classList.toggle('active', on); }
    if (a) { a.classList.toggle('rp-measuring', on); }
    if (r) { r.textContent = on ? 'ruler on: click two points to measure (Esc or the ruler to stop)' : ''; }
  };
  document.addEventListener('click', function (e) {
    if (e.target.closest && e.target.closest('#ruler_btn')) { set(!window._rpRuler); }
  });
  window.addEventListener('keydown', function (e) {
    if (e.key === 'Escape' && window._rpRuler) { set(false); e.stopPropagation(); }
  }, true);
})();

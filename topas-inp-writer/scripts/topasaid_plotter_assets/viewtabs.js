/* The View names (Single ... Trends) for topasaid_plotter.py. Dash serves this folder (assets_folder) and loads
   every .css and .js file in it, in name order. */

// Each name is a link inside its button (ui.py's view_options), so that the browser's own right-click menu,
// Ctrl-click and the middle button open the view in a new tab. A plain click picks the view here instead.
document.addEventListener('click', function (e) {
  var a = e.target.closest && e.target.closest('a.rp-tab-link');
  if (!a || e.ctrlKey || e.metaKey || e.shiftKey) { return; }
  e.preventDefault();
  var box = a.closest('.form-check'), input = box && box.querySelector('input');
  if (input) { input.click(); }
});

// Trends' zoom is kept only in the page (the other views' is a setting the server has): it goes with the link,
// for the new tab to apply once (page.py's VIEW_PAGE).
document.addEventListener('mousedown', function (e) {
  var a = e.target.closest && e.target.closest('a.rp-tab-link');
  if (!a) { return; }
  var href = a.getAttribute('href').split('#')[0], z = {};
  var gd = document.querySelector('#graph .js-plotly-plot'), fl = gd && gd._fullLayout;
  var on = document.querySelector('#view input:checked');
  if (/trends$/.test(href) && on && on.value === 'trends' && fl) {
    Object.keys(fl).filter(function (k) { return /^[xy]axis\d*$/.test(k); }).forEach(function (k) {
      if (fl[k].range && gd.layout[k] && gd.layout[k].autorange === false) { z[k + '.range'] = fl[k].range.slice(); }
    });
  }
  a.setAttribute('href', href + (Object.keys(z).length ? '#' + encodeURIComponent(JSON.stringify(z)) : ''));
}, true);

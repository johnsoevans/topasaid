/* The status area under the side panel, for topasaid_plotter.py. Dash serves this folder
   (assets_folder) and loads every .css and .js file in it, in name order. */

// Each message source keeps its own (hidden) element in .rp-status-src (STATUS_SOURCES: the load
// status, the library's, Peak search's and scoring's, Export's, Write's, Rietveld set up's,
// Trends'), so one job's message never wipes out another's. This script shows the newest one on
// the status line and keeps the messages so far: a click on the line lists them (newest first).
// The rail's status icon (shown while the panel is hidden) turns busy while a job runs. All in
// the page: no callback is added for it.
(function () {
  var hist = [], seen = {}, MAX = 60;
  var stamp = function () {
    var d = new Date(), p = function (n) { return (n < 10 ? '0' : '') + n; };
    return p(d.getHours()) + ':' + p(d.getMinutes()) + ':' + p(d.getSeconds());
  };
  var show = function () {
    var line = document.getElementById('status_line'), list = document.getElementById('status_hist');
    if (!line) { return; }
    var top = hist[0];
    line.textContent = top ? top.text : '';
    line.title = top ? (top.full || top.text) + '\n\n(Click to see all the messages so far.)' : '';
    if (list) {
      list.innerHTML = '';
      hist.forEach(function (h) {
        var row = document.createElement('div');
        var t = document.createElement('span');
        t.className = 'rp-hist-time'; t.textContent = h.time;
        row.appendChild(t);
        row.appendChild(document.createTextNode(h.full || h.text));
        list.appendChild(row);
      });
    }
  };
  var scan = function (src) {
    var changed = false;
    Array.prototype.forEach.call(src.children, function (el) {
      var text = (el.textContent || '').replace(/\s+/g, ' ').trim();
      if (text === (seen[el.id] || '')) { return; }
      seen[el.id] = text;
      if (!text) { return; }
      var inner = el.querySelector('[title]');           // the load status keeps every message in its title
      var full = inner && inner.title ? text + '\n' + inner.title : '';
      hist.unshift({id: el.id, text: text, full: full, time: stamp()});
      if (hist.length > MAX) { hist.pop(); }
      changed = true;
    });
    if (changed) { show(); }
  };
  var busy = function () {
    var job = document.getElementById('job_box'), icon = document.getElementById('rail_status');
    if (!job || !icon) { return; }
    icon.classList.toggle('busy', job.style.display !== 'none');
  };
  var start = function () {
    var area = document.getElementById('status_area');
    var src = area && area.querySelector('.rp-status-src');
    if (!src) { setTimeout(start, 200); return; }
    scan(src);
    new MutationObserver(function () { scan(src); })
      .observe(src, {childList: true, subtree: true, characterData: true, attributes: true});
    var job = document.getElementById('job_box');
    if (job) { new MutationObserver(busy).observe(job, {attributes: true, attributeFilter: ['style']}); busy(); }
    document.getElementById('status_line').addEventListener('click', function () {
      area.classList.toggle('rp-hist-open');
    });
    document.addEventListener('keydown', function (e) {
      if (e.key === 'Escape') { area.classList.remove('rp-hist-open'); }
    });
  };
  start();
})();

/* The arrow keys for topasaid_plotter.py. Dash serves this folder (assets_folder) and loads every
   .css and .js file in it, in name order. */

// Left / right arrow: the next or previous model, pattern or (with Shift) library entry,
// unless the focus is in a text box.
document.addEventListener('keydown', function (e) {
  if (e.key !== 'ArrowLeft' && e.key !== 'ArrowRight') { return; }
  if (e.ctrlKey || e.altKey || e.metaKey) { return; }
  var t = e.target, tag = ((t && t.tagName) || '').toLowerCase();
  var typ = ((t && t.type) || '').toLowerCase();
  if (tag === 'textarea' || tag === 'select' || (t && t.isContentEditable)) { return; }
  if (tag === 'input' && typ !== 'checkbox' && typ !== 'button' && typ !== 'submit') { return; }
  var dir = (e.key === 'ArrowLeft' ? 'prev' : 'next');
  var shown = function (id) { var b = document.getElementById(id); return (b && b.offsetParent !== null) ? b : null; };
  var b = e.shiftKey ? shown('lib_' + dir)
                     : (shown('model_' + dir) || shown('pattern_' + dir) || shown('lib_' + dir));
  if (b) { b.click(); e.preventDefault(); }
});

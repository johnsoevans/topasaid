#!/usr/bin/env python
"""Part of topasaid_plotter.py: writing a figure to a file.

export_figure(fig, path, st) picks the renderer: a headless Chrome/Edge (browser_export: PDF by
print-to-pdf, PNG/JPG/WEBP/SVG by Plotly.toImage inside the page), kaleido when asked for, and a
matplotlib redraw of the Plotly figure as the fallback (mpl_export). write_data_url saves an image
the app's own page rendered; stamp_dpi writes the dpi into PNG/JPG files. find_browser is also
used by the app to open itself in Chrome."""
import math
import os
import re

import numpy as np

from topasaid_plotter_figure import DARK_BG, DARK_INK, DARK_SWAP, DARK_TEXT_ON, LIB_DASH, LIB_DASH_PX, is_dark


# --------------------------------------------------------------------------
# Export
# --------------------------------------------------------------------------
IMG_FORMATS = ("png", "jpg", "jpeg", "webp", "svg")


def find_browser():
    """Chromium-family browser for headless rendering: $BROWSER_PATH, Chrome, Edge, Chromium."""
    import shutil
    env = os.environ.get("BROWSER_PATH")
    if env and os.path.exists(env):
        return env
    cands = []
    roots = [r for r in (os.environ.get("LOCALAPPDATA"), os.environ.get("PROGRAMFILES"),
                         os.environ.get("PROGRAMFILES(X86)")) if r]
    for rel in (r"Google\Chrome\Application\chrome.exe", r"Chromium\Application\chrome.exe",
                r"Microsoft\Edge\Application\msedge.exe"):      # Chrome preferred, Edge last
        cands += [os.path.join(root, rel) for root in roots]
    cands += ["/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
              "/Applications/Chromium.app/Contents/MacOS/Chromium",
              "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge"]
    for c in cands:
        if os.path.exists(c):
            return c
    for n in ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "microsoft-edge",
              "microsoft-edge-stable", "chrome", "msedge"):
        w = shutil.which(n)
        if w:
            return w
    return None


def _figure_page(fig, extra_js=""):
    """A page holding only the figure, its print size the figure's own (for headless Chrome's PDF and
    images)."""
    W, H = fig.layout.width, fig.layout.height
    html = fig.to_html(full_html=True, include_plotlyjs=True, div_id="rpfig",
                       config={"staticPlot": True}, post_script=extra_js or None)
    css = (f"<style>@page {{ size: {W / 96:.4f}in {H / 96:.4f}in; margin: 0 }}"
           " html,body { margin:0; padding:0; overflow:hidden; background:#fff }</style>")
    return html.replace("<head>", "<head>" + css, 1)


def _run_browser(args, html, timeout=180):
    """Run the headless browser on the page html, with a throw-away profile (deleted after, as a
    Chrome profile is tens of MB)."""
    import pathlib
    import subprocess
    import tempfile
    exe = find_browser()
    if not exe:
        raise RuntimeError("no Chrome/Edge/Chromium found (set BROWSER_PATH)")
    with tempfile.TemporaryDirectory(prefix="tplot_", ignore_cleanup_errors=True) as tmp:
        page = os.path.join(tmp, "fig.html")
        with open(page, "w", encoding="utf-8") as fh:
            fh.write(html)
        cmd = [exe, "--headless", "--disable-gpu", "--no-first-run", "--disable-extensions",
               f"--user-data-dir={os.path.join(tmp, 'profile')}", "--virtual-time-budget=15000",
               *args, pathlib.Path(page).as_uri()]
        return subprocess.run(cmd, capture_output=True, timeout=timeout)


def browser_export(fig, path, fmt, scale):
    """Render with a headless Chromium browser: PDF via print-to-pdf (vector);
    PNG/JPG/WEBP/SVG via Plotly.toImage inside the page, read back with --dump-dom."""
    if fmt == "pdf":
        r = _run_browser([f"--print-to-pdf={os.path.abspath(path)}", "--no-pdf-header-footer"],
                         _figure_page(fig))
        if not os.path.exists(path):
            raise RuntimeError(r.stderr.decode(errors="replace")[-300:])
        return
    js = ("Plotly.toImage(document.getElementById('rpfig'), {format: '%s', width: %d, height: %d, "
          "scale: %g}).then(function(u){var p=document.createElement('pre');p.id='rp_out';"
          "p.textContent=u;document.body.appendChild(p);});"
          % ("jpeg" if fmt == "jpg" else fmt, fig.layout.width, fig.layout.height, scale))
    r = _run_browser(["--dump-dom"], _figure_page(fig, js))
    dom = r.stdout.decode("utf-8", errors="replace")
    m = re.search(r'<pre id="rp_out">(data:[^<]+)</pre>', dom)
    if not m:
        raise RuntimeError("browser did not return an image " + r.stderr.decode(errors="replace")[-200:])
    write_data_url(m.group(1), path)


def write_data_url(url, path, dpi=None):
    """Write a data: URL (base64 or percent-encoded, as Plotly.toImage returns) to path."""
    import base64
    import html as htmlmod
    import urllib.parse
    url = htmlmod.unescape(url)
    head, _, data = url.partition(",")
    raw = base64.b64decode(data) if ";base64" in head else urllib.parse.unquote(data).encode("utf-8")
    with open(path, "wb") as fh:
        fh.write(raw)
    stamp_dpi(path, dpi)


def stamp_dpi(path, dpi):
    """Write the dpi into a PNG/JPG so Word/journals see the intended physical size. A JPEG keeps
    its own quantisation tables (quality="keep"), so it is not re-compressed at a lower quality."""
    if not dpi or not path.lower().endswith((".png", ".jpg", ".jpeg")):
        return
    try:
        from PIL import Image
        with Image.open(path) as im:
            im.load()
            kw = dict(quality="keep", subsampling="keep") if im.format == "JPEG" else {}
            im.save(path, dpi=(dpi, dpi), **kw)
    except Exception:                            # noqa: BLE001 - metadata only
        pass


def _patch_choreographer_kill():
    """kaleido 1.x kills its browser with `taskkill /T` and a hard 6 s timeout, which can
    expire on locked-down Windows machines and discard the image; ignore that timeout."""
    try:
        import subprocess
        import choreographer.utils._kill as kmod
        import choreographer.browser_async as bmod
    except ImportError:
        return
    orig = getattr(kmod, "_rp_orig_kill", kmod.kill)

    def kill(process):
        try:
            orig(process)
        except subprocess.TimeoutExpired:
            pass
    kmod._rp_orig_kill = orig
    kmod.kill = kill
    if hasattr(bmod, "kill"):
        bmod.kill = kill


def export_figure(fig, path, st, engine="browser"):
    """engine: browser (headless Chrome/Edge, default) | kaleido | matplotlib.
    Falls back to matplotlib if the chosen engine fails."""
    ext = os.path.splitext(path)[1].lower().lstrip(".")
    if ext not in IMG_FORMATS + ("pdf", "html"):
        raise ValueError(f"unsupported export format .{ext}")
    if ext == "html":
        fig.write_html(path, include_plotlyjs=True)
        return "plotly html"
    dpi = float(st.get("dpi") or 300)
    scale = dpi / 96.0 if ext not in ("svg", "pdf") else 1.0
    if engine == "matplotlib":
        mpl_export(fig, path, st)
        return "matplotlib"
    try:
        if engine == "kaleido":
            _patch_choreographer_kill()
            fig.write_image(path, width=fig.layout.width, height=fig.layout.height, scale=scale)
        else:
            browser_export(fig, path, "jpg" if ext == "jpeg" else ext, scale)
        stamp_dpi(path, dpi)
        return engine
    except Exception as e:                      # noqa: BLE001 - any engine failure -> fallback
        mpl_export(fig, path, st)
        return f"matplotlib fallback ({engine} failed: {str(e).strip().splitlines()[0][:120] if str(e).strip() else type(e).__name__})"


def _mpl_color(c):
    """A figure colour as matplotlib takes it ('rgba(r,g,b,a)' as a tuple)."""
    if c is None:
        return None
    m = re.match(r"rgba\((\d+),(\d+),(\d+),([\d.]+)\)", str(c).replace(" ", ""))
    if m:
        return tuple(int(m.group(i)) / 255 for i in (1, 2, 3)) + (float(m.group(4)),)
    return c


def mpl_export(fig, path, st):
    """Approximate re-draw of the Plotly figure with matplotlib (fallback exporter)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    L = fig.layout
    W, H = L.width / 96.0, L.height / 96.0
    px2pt = 72.0 / 96.0
    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": [st["font_family"], "Arial", "DejaVu Sans"],
                         "font.size": float(st["tick_pt"])})
    dark = is_dark(st)
    edge = DARK_BG if dark else "white"
    # the dark theme: light text and box on dark; light: matplotlib's own (reset, as rcParams outlive
    # this call and a dark export may have come before)
    for keys, val in ((("text.color", "axes.labelcolor", "axes.edgecolor", "xtick.color", "ytick.color"),
                       DARK_INK), (("figure.facecolor", "axes.facecolor", "savefig.facecolor"), DARK_BG)):
        plt.rcParams.update({k: val if dark else matplotlib.rcParamsDefault[k] for k in keys})
    f = plt.figure(figsize=(W, H))
    fpt, tpt = float(st["font_pt"]), float(st["tick_pt"])
    lm = (tpt * 3.0 + fpt * 1.5 + 6) / 72 / W          # margins sized from the fonts (inches -> fraction)
    bm = (tpt * 1.5 + fpt * 1.5 + 6) / 72 / H
    tm = (6 + (fpt * 1.8 if st.get("title") else 0)) / 72 / H
    rm = 6 / 72 / W
    if st.get("legend_pos") == "outside-right":
        rm = 0.25
    axes, first = {}, None
    for key in sorted(k for k in L.to_plotly_json() if k.startswith("yaxis")):
        d0, d1 = getattr(L, key).domain
        ax = f.add_axes([lm, bm + (1 - bm - tm) * d0, 1 - lm - rm, (1 - bm - tm) * (d1 - d0)],
                        sharex=first)
        first = first or ax
        axes["y" + key[5:]] = ax
    prev, handles = {}, []
    for tr in fig.data:
        if tr.type == "pie":
            dom = tr.domain
            pa = f.add_axes([lm + (1 - lm - rm) * dom.x[0], bm + (1 - bm - tm) * dom.y[0],
                             (1 - lm - rm) * (dom.x[1] - dom.x[0]), (1 - bm - tm) * (dom.y[1] - dom.y[0])])
            wedges, texts = pa.pie(tr.values, colors=tr.marker.colors, labels=None, startangle=90,
                                   counterclock=False, wedgeprops=dict(edgecolor=edge, linewidth=1))
            for w, t, c in zip(wedges, tr.text, tr.marker.colors):
                ang = math.radians((w.theta1 + w.theta2) / 2)
                pa.text(0.6 * math.cos(ang), 0.6 * math.sin(ang), t, ha="center", va="center",
                        fontsize=float(st["legend_pt"]) * 0.85,
                        color="#0b0b0b" if c in DARK_TEXT_ON or (dark and c in DARK_SWAP.values()) else "white")
            pa.set_aspect("equal")
            continue
        if tr.type == "bar":                        # the sticks' invisible hover areas
            continue
        n_handles = len(handles)
        if tr.visible == "legendonly" and not tr.showlegend:     # clicked off in the legend
            continue
        ax = axes.get(tr.yaxis or "y", first)
        x = np.array([np.nan if v is None else v for v in tr.x], dtype=float)
        y = np.array([np.nan if v is None else v for v in tr.y], dtype=float)
        lab = (re.sub(r"<sub>(.*?)</sub>", r"$_{\1}$", tr.name)
               if (tr.showlegend is not False and tr.name) else None)
        if tr.fill == "tonexty" and ax in prev:
            ax.fill_between(x, prev[ax], y, color=_mpl_color(tr.fillcolor), linewidth=0)
        prev[ax] = y
        if "lines" in (tr.mode or "") and (tr.line.width or 0) > 0:
            ls = "--" if tr.line.dash == "dash" else "-"
            if tr.line.dash == LIB_DASH:          # px lengths; matplotlib scales dashes by line width
                ls = (0, tuple(LIB_DASH_PX[i] / tr.line.width for i in (0, 1)))
            h, = ax.plot(x, y, color=tr.line.color, lw=tr.line.width * px2pt, ls=ls, label=lab)
            if lab:
                handles.append((tr.legendrank or 1000, h))
        elif "lines" in (tr.mode or "") and lab:          # legend entry with no symbol
            h, = ax.plot([], [], color="none", label=lab)
            handles.append((tr.legendrank or 1000, h))
        elif tr.mode == "markers" and (tr.marker.opacity is None or tr.marker.opacity > 0):
            open_ = "open" in str(tr.marker.symbol or "")
            h, = ax.plot(x, y, ls="", marker="x" if str(tr.marker.symbol).startswith("x") else "o",
                         ms=(tr.marker.size or 4) * px2pt,
                         mfc="none" if open_ else tr.marker.color, mec=tr.marker.color,
                         mew=0.5, label=lab)
            if lab:
                handles.append((tr.legendrank or 1000, h))
        if tr.visible == "legendonly":              # listed greyed, as Plotly does
            for _, h in handles[n_handles:]:
                h.set_alpha(0.4)
    for key, ax in axes.items():
        la = getattr(L, "yaxis" + key[1:])
        xa = getattr(L, "xaxis" + key[1:])
        if la.type == "log":
            ax.set_yscale("log")
            if la.range:
                ax.set_ylim(10 ** la.range[0], 10 ** la.range[1])
        elif la.range:
            ax.set_ylim(*la.range)
        if la.tickvals:
            ax.set_yticks(la.tickvals, la.ticktext)
        if la.showticklabels is False:
            ax.set_yticks([])
        if la.title and la.title.text:
            ax.set_ylabel(la.title.text, fontsize=float(st["font_pt"]))
        if xa.range:
            ax.set_xlim(*xa.range)
        if xa.title and xa.title.text:
            ax.set_xlabel(re.sub("<[^>]+>", "", xa.title.text).replace("−1", "$^{-1}$"),
                          fontsize=float(st["font_pt"]))
        if ax is not list(axes.values())[-1]:
            ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        ax.spines["top"].set_visible(ax is first)
        ax.spines["bottom"].set_visible(ax is list(axes.values())[-1])
    handles = [h for _, h in sorted(handles, key=lambda rh: rh[0])]
    if handles and L.showlegend:
        loc = {"top-left": "upper left", "outside-right": "upper left"}.get(st.get("legend_pos"), "upper right")
        kw = dict(bbox_to_anchor=(1.01, 1)) if st.get("legend_pos") == "outside-right" else {}
        first.legend(handles=handles, loc=loc, fontsize=float(st["legend_pt"]), frameon=False,
                     handlelength=float(st.get("legend_len_pt") or 24.0) / float(st["legend_pt"]), **kw)
    from matplotlib.transforms import blended_transform_factory
    for sh in L.shapes or []:                    # dotted guides: ±3σ lines and the ×N break
        if sh.type != "line":
            continue
        kw = dict(color=sh.line.color, lw=(sh.line.width or 1) * px2pt, ls=":")
        if sh.x0 == sh.x1 and sh.yref == "paper":
            for ax in axes.values():
                ax.axvline(sh.x0, **kw)
        elif sh.yref in axes:
            axes[sh.yref].axhline(sh.y0, **kw)
    for an in L.annotations or []:
        if an.xref == "x" and an.yref == "y":    # peak labels and labels put on the plot
            y = 10 ** an.y if L.yaxis.type == "log" else an.y
            first.annotate(re.sub("<[^>]+>", "", an.text), (an.x, y), textcoords="offset points",
                           xytext=((an.xshift or 0) * px2pt, (an.yshift or 0) * px2pt), rotation=-(an.textangle or 0),
                           ha=an.xanchor or "center", va={"middle": "center"}.get(an.yanchor, an.yanchor or "bottom"),
                           fontsize=an.font.size * px2pt, color=an.font.color)
            continue
        if an.xref == "x":                       # data-x anchored label (×N)
            first.text(an.x, bm + (1 - bm - tm) * an.y, re.sub("<[^>]+>", "", an.text),
                       transform=blended_transform_factory(first.transData, f.transFigure),
                       ha="left" if an.xanchor == "left" else "right", va="top",
                       fontsize=float(st["font_pt"]))
            continue
        f.text(lm + (1 - lm - rm) * an.x, bm + (1 - bm - tm) * an.y - 0.01,
               re.sub("<sub>(.*?)</sub>", r"$_{\1}$", an.text), ha="left", va="top",
               fontsize=float(st["legend_pt"]))
    f.savefig(path, dpi=float(st.get("dpi") or 300))
    plt.close(f)

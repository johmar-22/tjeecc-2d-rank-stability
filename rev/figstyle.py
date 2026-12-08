"""Publication figure style for the JCE revision (r1.3.3).

Conventions follow the figures4papers house style (C. Liu, https://github.com/ChenLiu-1996/figures4papers,
scientific-figure-making/references/api.md and design-theory.md): sans-serif type, top/right spines off,
the blue-green-red-neutral semantic palette, a dedicated legend area when legends crowd the data, and an explicit
finalize step. No code is copied from that repository (it is licensed CC BY-NC 4.0); the conventions are
re-implemented here and adapted to the Journal of Computational Electronics artwork rules (Springer artwork
guidelines for journal 10825):
  * width 84 mm (one column) or 174 mm (full width), height at most 234 mm, drawn at final size;
  * Helvetica or Arial lettering, 8 to 12 pt at final size, little size variation, no shaded or outlined letters;
  * lines at least 0.1 mm (0.3 pt); vector graphics (EPS preferred) with embedded fonts;
  * bitmap line art at least 1200 dpi, combination art at least 600 dpi; RGB;
  * the information must survive black-and-white printing: every series differs in marker, line style or hatch,
    not in colour alone; colour maps are monotone in lightness;
  * no titles or captions inside the figure (captions go in the manuscript); panels labelled a, b, c;
  * files named Fig1.eps, Fig2.eps, ...
r1.3.3 adds, at the request of the authors:
  * legends carry no frame (frameon=False) when they sit below or above the panels or in open space inside a panel.
    Inside a panel, place_legend chooses the position automatically so that the legend's full extent (the area a
    frame would enclose) touches no data mark, line, bar or text; a frame is drawn only if frame=True is passed;
  * a strict overlap gate (check_overlaps): no text, legend, label or panel letter may touch another text, a
    data mark, a line, a bar, an error bar, a spine or the canvas edge; no drawn element (box, line, bar, mark) may
    extend past the canvas, and no data element may lie outside its plotting area (which would mean truncated or
    out-of-range data). finalize_figure refuses to write a figure that fails it. Marks of the same data cloud may overlap one another (a dense scatter cannot avoid it); the gate
    concerns everything a reader has to read.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import matplotlib

MM = 1 / 25.4                                   # inches per mm
WIDTH_MM = {"single": 84.0, "double": 174.0}
MAX_HEIGHT_MM = 234.0
CLEAR_PT = 0.75          # minimum clearance between any two readable elements (pt)
LEGEND_FRAME_PT = 0.5    # legend box border: thin, black, above the 0.3 pt minimum
PNG_DPI = 1200           # bitmap fallback: line-art rule (>= 1200 dpi) covers every figure here

# figures4papers semantic palette (api.md, PALETTE), plus the neutrals of design-theory.md
PALETTE = {
    "blue_main": "#0F4D92", "blue_secondary": "#3775BA",
    "green_1": "#DDF3DE", "green_2": "#AADCA9", "green_3": "#8BCF8B",
    "red_1": "#F6CFCB", "red_2": "#E9A6A1", "red_strong": "#B64342",
    "neutral": "#CFCECE", "grey_mid": "#767676", "grey_dark": "#4D4D4D", "black": "#272727",
    "highlight": "#FFD700", "teal": "#42949E", "violet": "#9A4D8E",
}
# role mapping used across the paper (one meaning per colour)
ROLE = {
    "primary": PALETTE["blue_main"],          # primary configuration: 751 materials, DG, g_eff, feasible rule
    "primary_light": PALETTE["blue_secondary"],
    "contrast": PALETTE["red_strong"],        # submitted rule / infeasible / set-aside materials
    "alternative": PALETTE["teal"],           # sensitivity variants
    "second_alternative": PALETTE["violet"],
    "background": PALETTE["neutral"],         # all other materials
    "reference": PALETTE["grey_dark"],        # literature references, guide lines
}
MARKERS = {"primary": "o", "contrast": "x", "alternative": "s", "second_alternative": "^", "reference": "D"}
LINESTYLES = {"primary": "-", "contrast": "--", "alternative": "-.", "second_alternative": ":", "reference": (0, (1, 1))}


@dataclass(frozen=True)
class FigureStyle:
    font_size: float = 8.0          # JCE: 8 to 12 pt at final size
    label_size: float = 8.0
    tick_size: float = 8.0
    panel_label_size: float = 9.0   # lowercase bold a, b, c
    axes_linewidth: float = 0.8     # >= 0.3 pt required
    line_width: float = 1.2
    marker_size: float = 3.5
    font_family: tuple = ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans", "sans-serif")


def apply_publication_style(style: FigureStyle | None = None):
    """Set rcParams once, before any figure is created (figures4papers: apply_publication_style)."""
    s = style or FigureStyle()
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": list(s.font_family),
        "font.size": s.font_size, "axes.labelsize": s.label_size, "axes.titlesize": s.label_size,
        "xtick.labelsize": s.tick_size, "ytick.labelsize": s.tick_size, "legend.fontsize": s.font_size,
        "legend.title_fontsize": s.font_size,
        # every mathtext alphabet in the sans face, including \mathcal (avoids the 'cursive' font lookup)
        "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
        "mathtext.bf": "sans:bold", "mathtext.sf": "sans", "mathtext.cal": "sans:italic",
        "mathtext.tt": "monospace", "mathtext.fallback": None,
        "axes.spines.right": False, "axes.spines.top": False, "axes.linewidth": s.axes_linewidth,
        "xtick.major.width": s.axes_linewidth, "ytick.major.width": s.axes_linewidth,
        "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "xtick.major.size": 3.0, "ytick.major.size": 3.0, "xtick.minor.size": 1.8, "ytick.minor.size": 1.8,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.labelpad": 3.0, "xtick.major.pad": 2.5, "ytick.major.pad": 2.5,
        "lines.linewidth": s.line_width, "lines.markersize": s.marker_size,
        "hatch.linewidth": 0.5, "patch.linewidth": 0.5, "errorbar.capsize": 1.8,
        # legends without a frame (authors' rule); place_legend(frame=True) restores a thin black box
        "legend.frameon": False, "legend.fancybox": False, "legend.framealpha": 1.0,
        "legend.facecolor": "white", "legend.edgecolor": "black", "legend.shadow": False,
        "legend.handlelength": 1.8, "legend.borderaxespad": 0.5, "legend.borderpad": 0.45,
        "legend.labelspacing": 0.35, "legend.handletextpad": 0.5, "legend.columnspacing": 1.0,
        "axes.prop_cycle": matplotlib.cycler(color=[ROLE["primary"], ROLE["contrast"], ROLE["alternative"],
                                                    ROLE["second_alternative"], ROLE["reference"]]),
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",   # embedded TrueType, editable SVG text
        "savefig.dpi": 600, "figure.dpi": 150, "savefig.facecolor": "white",
        "axes.titlepad": 3.0, "axes.unicode_minus": True,
    })
    return plt


def create_figure(width: str = "single", height_mm: float = 60.0, nrows: int = 1, ncols: int = 1, **kw):
    """Figure at its final printed size: width 'single' (84 mm) or 'double' (174 mm)."""
    import matplotlib.pyplot as plt
    if height_mm > MAX_HEIGHT_MM:
        raise ValueError(f"height {height_mm} mm exceeds the journal maximum {MAX_HEIGHT_MM} mm")
    fig, axes = plt.subplots(nrows, ncols, figsize=(WIDTH_MM[width] * MM, height_mm * MM), **kw)
    return fig, axes


def new_figure(width: str, height_mm: float):
    """Empty figure at final size; place axes with add_axes_mm for full control of the margins."""
    import matplotlib.pyplot as plt
    if height_mm > MAX_HEIGHT_MM:
        raise ValueError(f"height {height_mm} mm exceeds the journal maximum {MAX_HEIGHT_MM} mm")
    return plt.figure(figsize=(WIDTH_MM[width] * MM, height_mm * MM))


def add_axes_mm(fig, left, bottom, width, height, **kw):
    """Axes whose plotting area is given in millimetres from the lower-left corner of the figure."""
    W, H = (d / MM for d in fig.get_size_inches())
    return fig.add_axes([left / W, bottom / H, width / W, height / H], **kw)


def panel_label(ax, letter: str, style: FigureStyle | None = None, x: float = -0.18, y: float = 1.02):
    s = style or FigureStyle()
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=s.panel_label_size, fontweight="bold",
            va="bottom", ha="left")


def panel_labels_mm(fig, axes, letters="abcdefgh", style: FigureStyle | None = None, dx_mm=0.0, dy_mm=1.0):
    """Lowercase bold panel letters at the left edge of each panel's full extent (tick and axis labels included),
    just above the top of its plotting area."""
    s = style or FigureStyle()
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    out = []
    for ax, l in zip(axes, letters):
        tb = ax.get_tightbbox(r)
        x = max(tb.x0 / W + dx_mm * MM * fig.dpi / W, 0.5 * MM * fig.dpi / W)
        y = ax.bbox.y1 / H + dy_mm * MM * fig.dpi / H
        out.append(fig.text(x, y, l, fontsize=s.panel_label_size, fontweight="bold", ha="left", va="bottom"))
    return out


def legend_axis(ax, handles, labels, **kw):
    """figures4papers 'dedicated legend panel': an axis that only holds the legend (no frame)."""
    ax.set_axis_off()
    return ax.legend(handles, labels, loc=kw.pop("loc", "center"), frameon=False, **kw)


# ======================================================================================== overlap geometry
class _Obst:
    """A data obstacle in display coordinates. hits(rect) tells whether a rectangle (x0, y0, x1, y1) expanded by
    pad touches the visible part of the artist."""

    def __init__(self, label, clip):
        self.label, self.clip = label, clip

    def _clipped(self, rect):
        if self.clip is None:
            return rect
        x0, y0 = max(rect[0], self.clip[0]), max(rect[1], self.clip[1])
        x1, y1 = min(rect[2], self.clip[2]), min(rect[3], self.clip[3])
        return None if (x0 > x1 or y0 > y1) else (x0, y0, x1, y1)


class _PathObst(_Obst):
    def __init__(self, label, path, filled, pad, clip):
        super().__init__(label, clip)
        self.path, self.filled, self.pad = path, filled, pad

    def hits(self, rect, pad):
        r = self._clipped((rect[0] - pad - self.pad, rect[1] - pad - self.pad,
                           rect[2] + pad + self.pad, rect[3] + pad + self.pad))
        if r is None:
            return False
        from matplotlib.transforms import Bbox
        return bool(self.path.intersects_bbox(Bbox.from_extents(*r), filled=self.filled))


class _PointObst(_Obst):
    """Marks at points: circles of radius rad, or (if hx, hy are given) axis-aligned rectangles of half extents
    hx, hy (thin marks such as error-bar caps)."""

    def __init__(self, label, xy, rad, clip, hx=None, hy=None):
        super().__init__(label, clip)
        xy = np.asarray(xy, float).reshape(-1, 2)
        rad = np.broadcast_to(np.asarray(rad, float), (len(xy),))
        self.hx, self.hy = hx, hy
        ok = np.isfinite(xy).all(1)
        if clip is not None:   # a clipped mark is visible only if its centre lies inside the axes
            ok &= (xy[:, 0] >= clip[0] - 0.5) & (xy[:, 0] <= clip[2] + 0.5) & \
                  (xy[:, 1] >= clip[1] - 0.5) & (xy[:, 1] <= clip[3] + 0.5)
        self.xy, self.rad = xy[ok], rad[ok]

    def hits(self, rect, pad):
        if not len(self.xy):
            return False
        dx = np.maximum(np.maximum(rect[0] - self.xy[:, 0], 0), self.xy[:, 0] - rect[2])
        dy = np.maximum(np.maximum(rect[1] - self.xy[:, 1], 0), self.xy[:, 1] - rect[3])
        if self.hx is not None:
            return bool(np.any((dx < self.hx + pad) & (dy < self.hy + pad)))
        return bool(np.any(np.hypot(dx, dy) < self.rad + pad))


class _RectObst(_Obst):
    def __init__(self, label, rect, clip=None):
        super().__init__(label, clip)
        self.rect = rect

    def hits(self, rect, pad):
        r = self._clipped(rect)
        if r is None:
            return False
        a = self.rect
        return not (r[2] + pad <= a[0] or a[2] + pad <= r[0] or r[3] + pad <= a[1] or a[3] + pad <= r[1])


def _is_skipped(a):
    gid = a.get_gid() or ""
    return gid.startswith("bg") or gid.startswith("container")


def _marker_factor(marker):
    return 1.0 if marker in ("o", ".", ",", "8", "h", "H", "p") else 1.42


def _finite_runs(xy):
    ok = np.isfinite(xy).all(1)
    runs, cur = [], []
    for i, f in enumerate(ok):
        if f:
            cur.append(xy[i])
        elif cur:
            runs.append(np.array(cur)); cur = []
    if cur:
        runs.append(np.array(cur))
    return runs


def _ax_clip(ax, artist):
    if not artist.get_clip_on():
        return None
    b = ax.bbox
    return (b.x0, b.y0, b.x1, b.y1)


def data_obstacles(fig, include_spines=True):
    """Every visible data mark of every axes as display-space obstacles."""
    from matplotlib.path import Path as MPath
    from matplotlib.collections import PathCollection, LineCollection, PolyCollection, QuadMesh
    from matplotlib.patches import FancyArrowPatch
    px = fig.dpi / 72.0
    obs = []
    for ax in fig.axes:
        if not ax.get_visible():
            continue
        for ln in ax.lines:
            if not ln.get_visible() or _is_skipped(ln):
                continue
            xy = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
            clip = _ax_clip(ax, ln)
            tag = f"line '{ln.get_label()}'"
            if ln.get_linestyle() not in ("None", "", " ", None) and ln.get_linewidth() > 0:
                for run in _finite_runs(xy):
                    if len(run) == 1:
                        obs.append(_PointObst(tag, run, ln.get_linewidth() * px / 2, clip))
                    else:
                        obs.append(_PathObst(tag, MPath(run), False, ln.get_linewidth() * px / 2, clip))
            mk = ln.get_marker()
            if mk not in (None, "None", "", " "):
                every = ln.get_markevery()
                pts = xy if every is None else xy[every]
                ms, mew = ln.get_markersize(), ln.get_markeredgewidth()
                if mk in ("|", "_", 2, 3):        # thin marks (error-bar caps): rectangles, not circles
                    long_, thin = ms / 2 * px, (mew / 2) * px
                    hx, hy = (thin, long_) if mk in ("|", 2, 3) else (long_, thin)
                    obs.append(_PointObst(tag + " markers", pts, 0.0, clip, hx=hx, hy=hy))
                else:
                    r = (ms / 2 * _marker_factor(mk) + mew / 2) * px
                    obs.append(_PointObst(tag + " markers", pts, r, clip))
        for c in ax.collections:
            if not c.get_visible() or _is_skipped(c):
                continue
            clip = _ax_clip(ax, c)
            tag = f"{type(c).__name__} '{c.get_label()}'"
            lws = np.atleast_1d(c.get_linewidths()) if len(np.atleast_1d(c.get_linewidths())) else np.array([0.0])
            if isinstance(c, PathCollection):
                offs = c.get_offset_transform().transform(np.asarray(c.get_offsets(), float))
                sizes = np.atleast_1d(c.get_sizes())
                if not len(sizes):
                    continue
                paths = c.get_paths()
                ext = max(float(np.max(np.hypot(*p.vertices.T))) for p in paths) if paths else 0.5
                rad = (np.sqrt(np.resize(sizes, len(offs))) * ext + np.resize(lws, len(offs)) / 2) * px
                obs.append(_PointObst(tag, offs, rad, clip))
            elif isinstance(c, LineCollection):
                tr = c.get_transform()
                for i, seg in enumerate(c.get_segments()):
                    seg = tr.transform(np.asarray(seg, float))
                    lw = lws[i % len(lws)]
                    for run in _finite_runs(seg):
                        if len(run) > 1 and lw > 0:
                            obs.append(_PathObst(tag, MPath(run), False, lw * px / 2, clip))
            elif isinstance(c, QuadMesh):
                b = c.get_window_extent(fig.canvas.get_renderer())
                obs.append(_RectObst(tag, (b.x0, b.y0, b.x1, b.y1), clip))
            else:   # PolyCollection (fill_between, ...) and other path collections: filled paths
                tr = c.get_transform()
                for p in c.get_paths():
                    obs.append(_PathObst(tag, tr.transform_path(p), True, float(lws.max()) * px / 2, clip))
        for p in ax.patches:
            if not p.get_visible() or _is_skipped(p):
                continue
            clip = _ax_clip(ax, p)
            tag = f"{type(p).__name__} '{p.get_label()}'"
            if isinstance(p, FancyArrowPatch):
                b = p.get_window_extent(fig.canvas.get_renderer())
                obs.append(_RectObst(tag, (b.x0, b.y0, b.x1, b.y1), clip))
                continue
            path = p.get_transform().transform_path(p.get_path())
            fc = p.get_facecolor()
            filled = bool(p.get_fill()) and fc[3] > 0
            ec_vis = p.get_edgecolor()[3] > 0 and p.get_linewidth() > 0
            pad = p.get_linewidth() * px / 2 if ec_vis else 0.0
            if filled or ec_vis or p.get_hatch():
                obs.append(_PathObst(tag, path, filled or bool(p.get_hatch()), pad, clip))
        for im in ax.images:
            if im.get_visible() and not _is_skipped(im):
                b = im.get_window_extent(fig.canvas.get_renderer())
                obs.append(_RectObst("image", (b.x0, b.y0, b.x1, b.y1), _ax_clip(ax, im)))
        if include_spines:
            for name, sp in ax.spines.items():
                if sp.get_visible() and sp.get_linewidth() > 0:
                    path = sp.get_transform().transform_path(sp.get_path())
                    obs.append(_PathObst(f"spine {name}", path, False, sp.get_linewidth() * px / 2, None))
    return obs


def _drawn_tick_labels(ax):
    """Tick labels actually drawn (the axis drops ticks outside the view interval at draw time)."""
    out = []
    for axis in (ax.xaxis, ax.yaxis):
        if not axis.get_visible():
            continue
        for t in axis._update_ticks():
            for lab in (t.label1, t.label2):
                if lab.get_visible() and lab.get_text().strip():
                    out.append(lab)
    return out


def _all_tick_labels(ax):
    s = set()
    for axis in (ax.xaxis, ax.yaxis):
        for t in axis.get_major_ticks() + axis.get_minor_ticks():
            s.add(id(t.label1)); s.add(id(t.label2))
    return s


def text_items(fig):
    """(Text, bbox, owner) for every visible, non-empty text that is drawn. owner is the Legend the text belongs to,
    or None."""
    from matplotlib.text import Text
    from matplotlib.legend import Legend
    r = fig.canvas.get_renderer()
    legends = [l for l in fig.findobj(Legend) if l.get_visible()]
    leg_of = {}
    for l in legends:
        for t in l.get_texts() + [l.get_title()]:
            leg_of[id(t)] = l
    tick_ids = set()
    for ax in fig.axes:
        tick_ids |= _all_tick_labels(ax)
    items = []
    for t in fig.findobj(Text):
        if id(t) in tick_ids or not t.get_visible() or not t.get_text().strip():
            continue
        parent_ax = t.axes
        if parent_ax is not None and not parent_ax.get_visible():
            continue
        b = t.get_window_extent(r)
        items.append((t, (b.x0, b.y0, b.x1, b.y1), leg_of.get(id(t))))
    for ax in fig.axes:
        if ax.get_visible() and ax.axison:
            for t in _drawn_tick_labels(ax):
                b = t.get_window_extent(r)
                items.append((t, (b.x0, b.y0, b.x1, b.y1), None))
    return items


def _rect_overlap(a, b, pad):
    return not (a[2] + pad <= b[0] or b[2] + pad <= a[0] or a[3] + pad <= b[1] or b[3] + pad <= a[1])


def extent_violations(fig, tol_px: float = 1.0):
    """Every drawn element inside the canvas (nothing cut at the figure edge), and, in data axes, every data element
    inside its plotting area (nothing truncated by the axes, no out-of-range data hidden by the limits)."""
    from matplotlib.collections import PathCollection, LineCollection, QuadMesh
    from matplotlib.patches import FancyArrowPatch
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    px = fig.dpi / 72.0
    W, H = fig.bbox.width, fig.bbox.height
    bad = []

    def pts_of(a):
        """(display points (N,2), half extent per point) for an artist, or None"""
        if hasattr(a, "get_xydata") and hasattr(a, "get_marker"):           # Line2D
            xy = a.get_transform().transform(np.asarray(a.get_xydata(), float))
            xy = xy[np.isfinite(xy).all(1)]
            e = a.get_linewidth() / 2 * px if a.get_linestyle() not in ("None", "", " ") else 0.0
            if a.get_marker() not in (None, "None", "", " "):
                e = max(e, (a.get_markersize() / 2 + a.get_markeredgewidth() / 2) * px)
            return xy, e, xy
        if isinstance(a, PathCollection):
            xy = a.get_offset_transform().transform(np.asarray(a.get_offsets(), float))
            xy = xy[np.isfinite(xy).all(1)]
            sz = np.atleast_1d(a.get_sizes())
            e = float(np.sqrt(sz.max()) / 2 * px) if len(sz) else 0.0
            return xy, e, xy
        if isinstance(a, LineCollection):
            segs = [a.get_transform().transform(np.asarray(sg, float)) for sg in a.get_segments()]
            xy = np.vstack(segs) if segs else np.zeros((0, 2))
            xy = xy[np.isfinite(xy).all(1)]
            lw = np.atleast_1d(a.get_linewidths())
            return xy, float(lw.max() / 2 * px) if len(lw) else 0.0, xy
        return None

    for ax in fig.axes:
        if not ax.get_visible():
            continue
        data_axes = ax.axison
        ab = ax.bbox
        arts = [a for a in list(ax.lines) + list(ax.collections) + list(ax.patches) + list(ax.images)
                if a.get_visible()]
        for a in arts:
            name = f"{type(a).__name__} '{a.get_label()}'"
            got = pts_of(a)
            if got is not None:
                xy, e, centres = got
                if not len(xy):
                    continue
                vis = xy if not (data_axes and a.get_clip_on()) else xy[
                    (xy[:, 0] >= ab.x0 - tol_px) & (xy[:, 0] <= ab.x1 + tol_px) &
                    (xy[:, 1] >= ab.y0 - tol_px) & (xy[:, 1] <= ab.y1 + tol_px)]
                if len(vis) and ((vis[:, 0] - e < -tol_px).any() or (vis[:, 0] + e > W + tol_px).any() or
                                 (vis[:, 1] - e < -tol_px).any() or (vis[:, 1] + e > H + tol_px).any()):
                    bad.append(f"{name} is cut at the canvas edge")
                if data_axes and ((centres[:, 0] < ab.x0 - tol_px).any() or (centres[:, 0] > ab.x1 + tol_px).any()
                                  or (centres[:, 1] < ab.y0 - tol_px).any() or (centres[:, 1] > ab.y1 + tol_px).any()):
                    bad.append(f"{name} has data outside its plotting area (truncated or out of range)")
                continue
            b = a.get_window_extent(r)
            lw = a.get_linewidth() / 2 * px if hasattr(a, "get_linewidth") and not isinstance(a, QuadMesh) else 0.0
            lw = float(np.max(lw)) if np.ndim(lw) else lw
            if b.x0 - lw < -tol_px or b.y0 - lw < -tol_px or b.x1 + lw > W + tol_px or b.y1 + lw > H + tol_px:
                bad.append(f"{name} is cut at the canvas edge")
            if data_axes and not isinstance(a, FancyArrowPatch) and (
                    b.x0 < ab.x0 - lw - tol_px or b.x1 > ab.x1 + lw + tol_px or
                    b.y0 < ab.y0 - lw - tol_px or b.y1 > ab.y1 + lw + tol_px):
                bad.append(f"{name} extends outside its plotting area (truncated)")
    return list(dict.fromkeys(bad))


def check_overlaps(fig, clear_pt: float = CLEAR_PT):
    """Strict layout gate. Returns a list of violations (empty = no overlap anywhere):
      text vs text, text vs data mark/line/bar/spine, legend box vs data and vs other text, legend vs legend,
      plotting areas vs each other, text inside a labelled container box, everything inside the canvas."""
    from matplotlib.legend import Legend
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    pad = clear_pt * fig.dpi / 72.0
    obs = data_obstacles(fig)
    items = text_items(fig)
    legends = [l for l in fig.findobj(Legend) if l.get_visible()]
    W, H = fig.bbox.width, fig.bbox.height
    bad = []

    def name(t):
        return repr(t.get_text()[:28])

    # texts against each other
    for i in range(len(items)):
        ti, bi, li = items[i]
        for j in range(i + 1, len(items)):
            tj, bj, lj = items[j]
            if _rect_overlap(bi, bj, pad):
                bad.append(f"text {name(ti)} overlaps text {name(tj)}")
    # texts against data, spines and legend boxes
    lboxes = []
    for l in legends:
        b = l.get_window_extent(r)
        lboxes.append((l, (b.x0, b.y0, b.x1, b.y1)))
    containers = {}
    for ax in fig.axes:
        for p in ax.patches:
            gid = p.get_gid() or ""
            if gid.startswith("container:"):
                b = p.get_window_extent(r)
                containers[gid.split(":", 1)[1]] = (b.x0, b.y0, b.x1, b.y1)
    for t, b, owner in items:
        if owner is not None:
            continue                        # legend texts are inside the legend box, which is checked below
        for o in obs:
            if o.hits(b, pad):
                bad.append(f"text {name(t)} touches {o.label}")
                break
        for l, lb in lboxes:
            if _rect_overlap(b, lb, pad):
                bad.append(f"text {name(t)} overlaps a legend box")
        gid = t.get_gid() or ""
        if gid.startswith("in:"):
            cb = containers.get(gid[3:])
            if cb is None:
                bad.append(f"text {name(t)} names a missing container {gid[3:]}")
            elif not (b[0] >= cb[0] + pad and b[2] <= cb[2] - pad and b[1] >= cb[1] + pad and b[3] <= cb[3] - pad):
                bad.append(f"text {name(t)} is not inside its box {gid[3:]} with {clear_pt} pt clearance")
    # legend boxes against data and each other
    for i, (l, lb) in enumerate(lboxes):
        for o in obs:
            if o.hits(lb, pad):
                bad.append(f"legend box touches {o.label}")
                break
        for l2, lb2 in lboxes[i + 1:]:
            if _rect_overlap(lb, lb2, pad):
                bad.append("two legend boxes overlap")
    # container boxes against each other
    cn = list(containers.items())
    for i in range(len(cn)):
        for j in range(i + 1, len(cn)):
            if _rect_overlap(cn[i][1], cn[j][1], 0):
                bad.append(f"boxes {cn[i][0]} and {cn[j][0]} overlap")
    # plotting areas against each other
    axs = [a for a in fig.axes if a.get_visible() and a.axison]
    for i in range(len(axs)):
        for j in range(i + 1, len(axs)):
            a, b = axs[i].bbox, axs[j].bbox
            if _rect_overlap((a.x0, a.y0, a.x1, a.y1), (b.x0, b.y0, b.x1, b.y1), 0):
                bad.append("two plotting areas overlap")
    # everything on the canvas
    for t, b, _ in items:      # text and legends keep the same clearance from the canvas edge as from each other
        if b[0] < pad or b[1] < pad or b[2] > W - pad or b[3] > H - pad:
            bad.append(f"text {name(t)} extends beyond the canvas or touches its edge")
    for l, lb in lboxes:
        if lb[0] < pad or lb[1] < pad or lb[2] > W - pad or lb[3] > H - pad:
            bad.append("a legend extends beyond the canvas or touches its edge")
    for o in obs:
        if isinstance(o, _PointObst) and len(o.xy):
            ex = o.rad if o.hx is None else o.hx
            ey = o.rad if o.hy is None else o.hy
            if np.any(o.xy[:, 0] - ex < 0) or np.any(o.xy[:, 0] + ex > W) or \
               np.any(o.xy[:, 1] - ey < 0) or np.any(o.xy[:, 1] + ey > H):
                bad.append(f"{o.label} extends beyond the canvas")
    return list(dict.fromkeys(bad))


# ======================================================================================== legend and labels
def _legend_clear(ax, leg, pad, obs, texts):
    r = ax.figure.canvas.get_renderer()
    b = leg.get_window_extent(r)
    lb = (b.x0, b.y0, b.x1, b.y1)
    a = ax.bbox
    inside = lb[0] >= a.x0 + pad and lb[2] <= a.x1 - pad and lb[1] >= a.y0 + pad and lb[3] <= a.y1 - pad
    if not inside:
        return False
    if any(o.hits(lb, pad) for o in obs):
        return False
    return not any(_rect_overlap(lb, tb, pad) for t, tb, owner in texts if owner is not leg)


def place_legend(ax, handles=None, labels=None, prefer=("upper right", "upper left", "lower right", "lower left",
                 "center right", "center left", "upper center", "lower center"), grid: int = 11,
                 headroom_steps: int = 8, headroom_frac: float = 0.07, grow: str = "top", log=None, frame=False,
                 **kw):
    """Legend inside the plotting area at the first position (named corners first, then a grid of anchor points)
    where its full extent (handles, labels and the padding a frame would enclose) touches no data mark, line, bar,
    spine, text or other legend with CLEAR_PT clearance. No frame by default (authors' rule for legends in open
    space); frame=True draws a thin black border with an opaque white fill. If no position is free, the axis is
    extended by headroom_frac of its span on the side 'grow' ('top', 'bottom', 'right') and the search repeated.
    Raises RuntimeError if no free position exists after headroom_steps extensions."""
    fig = ax.figure
    if handles is None:
        handles, labels = ax.get_legend_handles_labels()
    style = dict(frameon=frame, fancybox=False, framealpha=1.0, facecolor="white", edgecolor="black")
    style.update(kw)
    pad = CLEAR_PT * fig.dpi / 72.0
    anchors = [(x, y) for y in np.linspace(1, 0, grid) for x in np.linspace(1, 0, grid)]
    for step in range(headroom_steps + 1):
        fig.canvas.draw()
        old = ax.get_legend()
        if old is not None:
            old.remove()
        fig.canvas.draw()
        obs = [o for o in data_obstacles(fig)]
        texts = text_items(fig)
        cands = [dict(loc=l) for l in prefer]
        for (x, y) in anchors:
            loc = ("upper " if y > 0.5 else "lower ") + ("right" if x > 0.5 else "left")
            cands.append(dict(loc=loc, bbox_to_anchor=(x, y)))
        for c in cands:
            leg = ax.legend(handles, labels, **style, **c)
            leg.get_frame().set_linewidth(LEGEND_FRAME_PT)
            leg.set_zorder(10)
            fig.canvas.draw()
            if _legend_clear(ax, leg, pad, obs, texts):
                if log:
                    log.info(f"    legend at {c}" + (f" after {step} headroom step(s)" if step else ""))
                return leg
            leg.remove()
        if grow == "right":
            lo, hi = ax.get_xlim()
            if ax.get_xscale() == "log":
                ax.set_xlim(lo, hi * (hi / lo) ** headroom_frac)
            else:
                ax.set_xlim(lo, hi + headroom_frac * (hi - lo))
        else:
            lo, hi = ax.get_ylim()
            if ax.get_yscale() == "log":
                f = (hi / lo) ** headroom_frac
                ax.set_ylim(lo, hi * f) if grow == "top" else ax.set_ylim(lo / f, hi)
            else:
                d = headroom_frac * (hi - lo)
                ax.set_ylim(lo, hi + d) if grow == "top" else ax.set_ylim(lo - d, hi)
    raise RuntimeError("place_legend: no overlap-free position inside the plotting area")


def boxed_legend(ax, handles=None, labels=None, **kw):
    """place_legend with a thin black frame and opaque white fill."""
    return place_legend(ax, handles, labels, frame=True, **kw)


def place_labels(ax, items, fontsize=None, offsets_pt=None, log=None, **text_kw):
    """Annotate points without overlap: items = [(x, y, text), ...] in data coordinates. For each label the first
    offset (in points) is kept at which the label touches no data mark, line, spine, other text or legend and stays
    inside the plotting area. Raises RuntimeError if a label cannot be placed."""
    fig = ax.figure
    pad = CLEAR_PT * fig.dpi / 72.0
    if offsets_pt is None:
        rings = (4, 7, 11, 16, 22)
        dirs = [(1, 0), (1, 0.6), (1, -0.6), (-1, 0), (-1, 0.6), (-1, -0.6), (0, 1), (0, -1),
                (0.7, 1), (-0.7, 1), (0.7, -1), (-0.7, -1)]
        offsets_pt = [(d[0] * r, d[1] * r) for r in rings for d in dirs]
    placed = []
    for (x, y, s) in items:
        done = False
        for dx, dy in offsets_pt:
            ha = "left" if dx > 0.5 else ("right" if dx < -0.5 else "center")
            va = "bottom" if dy > 0.5 else ("top" if dy < -0.5 else "center")
            t = ax.annotate(s, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va,
                            fontsize=fontsize, annotation_clip=False, **text_kw)
            fig.canvas.draw()
            r = fig.canvas.get_renderer()
            b = t.get_window_extent(r)
            tb = (b.x0, b.y0, b.x1, b.y1)
            a = ax.bbox
            ok = tb[0] >= a.x0 + pad and tb[2] <= a.x1 - pad and tb[1] >= a.y0 + pad and tb[3] <= a.y1 - pad
            if ok:
                ok = not any(o.hits(tb, pad) for o in data_obstacles(fig))
            if ok:
                others = [it for it in text_items(fig) if it[0] is not t]
                ok = not any(_rect_overlap(tb, ob, pad) for _, ob, _ in others)
            if ok:
                for l in fig.legends + [a_.get_legend() for a_ in fig.axes if a_.get_legend() is not None]:
                    lb = l.get_window_extent(r)
                    if _rect_overlap(tb, (lb.x0, lb.y0, lb.x1, lb.y1), pad):
                        ok = False
            if ok:
                placed.append(t)
                done = True
                break
            t.remove()
        if not done:
            raise RuntimeError(f"place_labels: no free position for label {s!r}")
    return placed


def figure_legend(fig, handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.01), ncol=2, frame=False,
                  **kw):
    """Shared legend outside the plotting areas, without a frame (authors' rule for legends below or above the
    panels). The overlap gate still checks its full extent against every text and data mark."""
    leg = fig.legend(handles, labels, loc=loc, bbox_to_anchor=bbox_to_anchor, ncol=ncol, frameon=frame,
                     fancybox=False, edgecolor="black", facecolor="white", framealpha=1.0, **kw)
    if frame:
        leg.get_frame().set_linewidth(LEGEND_FRAME_PT)
    return leg


# ======================================================================================== artwork rules
def check_artwork(fig, min_pt: float = 8.0, max_pt: float = 12.0, min_line_pt: float = 0.3):
    """Return a list of violations of the JCE artwork rules (empty list = compliant)."""
    from matplotlib.text import Text
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.collections import Collection
    bad = []
    w_mm, h_mm = (d / MM for d in fig.get_size_inches())
    if not any(abs(w_mm - v) < 0.5 for v in WIDTH_MM.values()):
        bad.append(f"width {w_mm:.1f} mm is not 84 or 174 mm")
    if h_mm > MAX_HEIGHT_MM + 0.5:
        bad.append(f"height {h_mm:.1f} mm exceeds {MAX_HEIGHT_MM} mm")
    sizes = set()
    for t in fig.findobj(Text):
        if t.get_text().strip() and t.get_visible():
            sizes.add(round(t.get_fontsize(), 2))
            if not (min_pt - 1e-6 <= t.get_fontsize() <= max_pt + 1e-6):
                bad.append(f"text '{t.get_text()[:30]}' at {t.get_fontsize():.1f} pt")
            if t.get_path_effects():
                bad.append(f"text '{t.get_text()[:30]}' has path effects (shaded or outlined lettering)")
    if sizes and max(sizes) - min(sizes) > 1.5:
        bad.append(f"text sizes vary from {min(sizes)} to {max(sizes)} pt (JCE: minimal variance)")
    for ax in fig.axes:
        if ax.get_title().strip() or ax.get_title("left").strip() or ax.get_title("right").strip():
            bad.append("an axes title is set (JCE: no titles inside illustrations)")
    if getattr(fig, "_suptitle", None) is not None and fig._suptitle.get_text().strip():
        bad.append("a figure title is set (JCE: no titles inside illustrations)")
    for ln in fig.findobj(Line2D):
        if ln.get_visible() and ln.get_linestyle() not in ("None", "", " ") and 0 < ln.get_linewidth() < min_line_pt:
            bad.append(f"line {ln.get_label()[:20]} at {ln.get_linewidth():.2f} pt")
        if ln.get_visible() and ln.get_marker() not in (None, "None", "", " ") and 0 < ln.get_markeredgewidth() < min_line_pt:
            bad.append(f"marker edge of {ln.get_label()[:20]} at {ln.get_markeredgewidth():.2f} pt")
    for p in fig.findobj(Patch):
        if p is fig.patch or not p.get_visible():
            continue
        if p.get_edgecolor()[3] > 0 and 0 < p.get_linewidth() < min_line_pt and p.get_fill() is not None:
            if not (p.axes is not None and p is p.axes.patch):
                bad.append(f"patch edge {type(p).__name__} at {p.get_linewidth():.2f} pt")
        if p.get_hatch() and matplotlib.rcParams["hatch.linewidth"] < min_line_pt:
            bad.append("hatch lines thinner than 0.3 pt")
    for c in fig.findobj(Collection):
        if not c.get_visible():
            continue
        lw = np.atleast_1d(c.get_linewidths())
        ec = np.atleast_2d(c.get_edgecolors()) if len(np.atleast_1d(c.get_edgecolors())) else np.zeros((0, 4))
        if len(ec) and np.any(ec[:, 3] > 0) and np.any((lw > 0) & (lw < min_line_pt)):
            bad.append(f"{type(c).__name__} line width {lw.min():.2f} pt")
    return list(dict.fromkeys(bad))


def finalize_figure(fig, out_stem, formats=("eps", "pdf", "png"), dpi: int = PNG_DPI, strict: bool = True,
                    log=None, qa_dir=None):
    """Artwork rules and overlap gate, then every format (figures4papers: finalize_figure). EPS cannot hold
    transparency: light solid colours stand in for alpha. qa_dir: also write a 150-dpi colour preview and a
    greyscale preview (the black-and-white print test) for visual inspection."""
    issues = check_artwork(fig) + check_overlaps(fig) + extent_violations(fig)
    if issues and strict:
        raise ValueError(f"{Path(out_stem).name}: figure check failed: " + "; ".join(issues[:12]))
    out = Path(out_stem)
    out.parent.mkdir(parents=True, exist_ok=True)
    meta = {"Creator": f"Matplotlib {matplotlib.__version__} (Python), rev/figstyle.py r1.3.3"}
    paths = []
    for f in formats:
        p = out.with_suffix("." + f)
        kw = dict(dpi=dpi, bbox_inches=None)
        if f in ("pdf", "eps"):
            kw["metadata"] = meta
        fig.savefig(p, **kw)
        paths.append(p)
    if qa_dir is not None:
        q = Path(qa_dir); q.mkdir(parents=True, exist_ok=True)
        cp = q / (out.name + "_preview.png")
        fig.savefig(cp, dpi=150, bbox_inches=None)
        try:
            from PIL import Image
            Image.open(cp).convert("L").save(q / (out.name + "_greyscale.png"))
        except Exception:
            pass
    if log:
        log.info(f"  figure -> {out.name} ({', '.join(formats)}; bitmap {dpi} dpi), {len(issues)} issues")
    import matplotlib.pyplot as plt
    plt.close(fig)
    return paths, issues


def cvd_check(colors: dict, min_delta_e: float = 10.0):
    """Pairwise CIE76 colour distance under simulated deuteranopia and protanopia (Machado et al. 2009, severity 1).
    Returns the pairs that become hard to tell apart (delta E < min_delta_e)."""
    M = {"deutan": np.array([[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413],
                             [-0.011820, 0.042940, 0.968881]]),
         "protan": np.array([[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216],
                             [-0.003882, -0.048116, 1.051998]])}

    def lin(c):
        c = np.array([int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)])
        return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)

    def lab(rgb_lin):
        X = np.array([[0.4124, 0.3576, 0.1805], [0.2126, 0.7152, 0.0722], [0.0193, 0.1192, 0.9505]]) @ rgb_lin
        X = X / np.array([0.95047, 1.0, 1.08883])
        f = np.where(X > 0.008856, np.cbrt(X), 7.787 * X + 16 / 116)
        return np.array([116 * f[1] - 16, 500 * (f[0] - f[1]), 200 * (f[1] - f[2])])

    names = list(colors)
    out = []
    for kind, m in M.items():
        L = {n: lab(np.clip(m @ lin(colors[n]), 0, 1)) for n in names}
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                d = float(np.linalg.norm(L[a] - L[b]))
                if d < min_delta_e:
                    out.append((kind, a, b, round(d, 1)))
    return out

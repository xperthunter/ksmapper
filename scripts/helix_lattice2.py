
#!/usr/bin/python3
"""
Helper functions to visualize helix 2:1+1 knob sockets (ID-based)
- Accept residue IDs in helix order (N->C)
- Draw lattice guides + residue ellipses
- Place knob labels inside socket triangles, handling wrap edges correctly
"""
from __future__ import annotations

import math
from typing import Dict, List, Tuple, Optional, Callable

import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

# ======================= Core lattice geometry =======================

def build_lattice(residue_ids: List[int]):
    """
    Build lattice nodes/guides from residue IDs (given in helix order).

    Returns
    -------
    latt  : list[(x, y, resid)]                 # includes wrap helper nodes at x=72
    hrztl : list[(x1, y1, x2, y2)]              # horizontal guides
    vti   : dict[x -> y_start]                  # vertical start anchors (fixed)
    vtl   : dict[x -> y_last]                   # last Y reached per X column
    dgi   : list[str]                           # diagonal seed keys "dx_dy"
    dgln  : dict["dx_dy" -> (x2, y2)]          # diagonal endpoints
    """
    if not residue_ids:
        raise ValueError("residue ids must be a non-empty list in helix order")

    hlen = len(residue_ids)

    latt: List[Tuple[int, int, int]] = []
    hrztl: List[Tuple[int, int, int, int]] = []
    vtl: Dict[int, int] = {}
    vti: Dict[int, int] = {0: 12, 18: 18, 36: 0, 54: 6, 72: 12}
    dgi: List[str] = ["36_0", "54_6"]
    dgln: Dict[str, Tuple[int, int]] = {}

    hyi: Optional[int] = None  # remembers previous wrap-row Y for horizontals

    for i, resid in enumerate(residue_ids):
        nx = ((i + 2) % 4) * 18   # 4-column cycle
        ny = i * 6                # +6 per row

        if nx == 0:
            # wrap helper node at (72, ny)
            latt.append((72, ny, resid))
            vtl[72] = ny
            dgi.append(f"72_{ny}")

            # horizontal linking across wrap rows
            if ny == 12:
                hrztl.append((36, 0, 72, ny))
            else:
                if hyi is not None:
                    hrztl.append((0, hyi, 72, hyi + 24))
            hyi = ny

        # actual node for this residue on this row
        latt.append((nx, ny, resid))
        vtl[nx] = ny

        # diagonal bookkeeping
        nz = nx + ny - 72
        if nz < 0:
            nn = (12 - nz) / 24.0
            dx = int(72 - (nn * 18))
            dy = int(12 - (nn * 6))
        else:
            dx = 72
            dy = int(nz)
        if dy != ny:
            dgln[f"{dx}_{dy}"] = (nx, ny)

    # close last horizontal if we didn't end on a wrap
    if hlen > 0:
        last_nx = ((hlen - 1 + 2) % 4) * 18
        last_ny = (hlen - 1) * 6
        if last_nx != 0 and hyi is not None:
            hrztl.append((0, hyi, last_nx, last_ny))

    return latt, hrztl, vti, vtl, dgi, dgln


# ======================= Utilities =======================

def _canonical_xy(latt: List[Tuple[int, int, int]]) -> Dict[int, Tuple[float, float]]:
    """
    Map each residue ID -> base (x0, y) coordinate.
    - Prefer the non-wrap node when both x=72 and x in {0,18,36,54} exist for the same residue.
    - x0 is the base column modulo 72 to support local unwrapping later.
    """
    best: Dict[int, Tuple[float, float, bool]] = {}
    for x, y, resid in latt:
        x0 = x % 72
        is_wrap = (x == 72)
        if resid not in best:
            best[resid] = (x0, y, is_wrap)
        else:
            bx, by, bwrap = best[resid]
            if bwrap and not is_wrap:
                best[resid] = (x0, y, False)
    # strip is_wrap flag
    return {rid: (xy[0], xy[1]) for rid, xy in best.items()}


def _triangle_centroid(pts: List[Tuple[float, float]]) -> Tuple[float, float]:
    (x1, y1), (x2, y2), (x3, y3) = pts
    return ((x1 + x2 + x3) / 3.0, (y1 + y2 + y3) / 3.0)


def _triangle_incenter(pts: List[Tuple[float, float]]) -> Tuple[float, float]:
    """Incenter = (a*A + b*B + c*C) / (a+b+c), where a=|BC| etc."""
    (x1, y1), (x2, y2), (x3, y3) = pts
    a = math.hypot(x2 - x3, y2 - y3)  # opposite A
    b = math.hypot(x1 - x3, y1 - y3)  # opposite B
    c = math.hypot(x1 - x2, y1 - y2)  # opposite C
    p = a + b + c
    if p < 1e-6:
        return _triangle_centroid(pts)
    return ((a * x1 + b * x2 + c * x3) / p, (a * y1 + b * y2 + c * y3) / p)


def _unwrap_socket_group(sock_ids: List[int], knob_id: int, base_xy: Dict[int, Tuple[float, float]],
                         *, tile: int = 72, center_method: str = "incenter"):
    """
    Unwrap 3 socket vertices on a circular x-axis (period=tile) by cutting at the
    largest gap between their base x0 positions (minimal covering arc). Compute the
    triangle center, then place the knob on the tile (x0±n*tile) closest to center.x.

    Returns
    -------
    (verts_unwrapped, (cx, cy), knob_xy)
      - verts_unwrapped : list[(x,y)] chosen vertices on the best tile arrangement
      - (cx, cy)        : triangle center (incenter or centroid)
      - knob_xy         : (x,y) for knob on nearest tile to center, or None if knob_id missing
    """
    try:
        pts = [(rid, base_xy[rid]) for rid in sock_ids]
    except KeyError:
        return None

    # Sort by base x0
    pts_sorted = sorted(pts, key=lambda kv: kv[1][0])
    xs = [kv[1][0] for kv in pts_sorted]
    ys = [kv[1][1] for kv in pts_sorted]

    # Find largest circular gap
    gaps = []
    for i in range(3):
        x_curr = xs[i]
        x_next = xs[(i + 1) % 3]
        gap = (x_next - x_curr) % tile
        gaps.append(gap)
    max_idx = max(range(3), key=lambda i: gaps[i])

    # Cut after max_idx, unwrap points beyond cut by +tile
    order = [(max_idx + 1) % 3, (max_idx + 2) % 3, max_idx]
    unwrapped = []
    x_cut = xs[max_idx]  # last point before the largest gap
    for j in order:
        x0, y0 = xs[j], ys[j]
        # Bring points on/after the cut to the right to preserve local order
        if j <= max_idx and x0 <= x_cut:
            x = x0 + tile
        else:
            x = x0
        unwrapped.append((x, y0))

    verts = unwrapped  # minimal span by construction

    # Center
    center_fn = _triangle_incenter if center_method.lower().startswith('in') else _triangle_centroid
    cx, cy = center_fn(verts)

    # Knob placement (choose tile closest to center.x)
    knob_xy = None
    if knob_id in base_xy:
        kx0, ky = base_xy[knob_id]
        candidates = [(kx0 - tile, ky), (kx0, ky), (kx0 + tile, ky)]
        kx, ky = min(candidates, key=lambda p: abs(p[0] - cx))
        knob_xy = (kx, ky)

    return verts, (cx, cy), knob_xy


def _translate_to_visible_tile(verts, center, knob_xy, *, tile=72):
    """Translate the whole group by an integer multiple of `tile` so that
    the triangle center lands inside [0, tile). Apply the same translation to
    vertices and (if present) knob_xy. Returns translated (verts, center, knob_xy).
    """
    cx, cy = center
    # Choose k to bring center into [0, tile)
    k = math.floor(cx / tile)
    tx = -k * tile

    def txpt(pt):
        x, y = pt
        return (x + tx, y)

    verts_t = [txpt(v) for v in verts]
    center_t = (cx + tx, cy)
    knob_t = txpt(knob_xy) if knob_xy is not None else None

    # Wrap extremes if numerical edge cases produce tile boundary
    if center_t[0] >= tile:
        shift = -tile
        verts_t = [(x + shift, y) for x, y in verts_t]
        center_t = (center_t[0] + shift, center_t[1])
        if knob_t is not None:
            knob_t = (knob_t[0] + shift, knob_t[1])

    if center_t[0] < 0:
        shift = tile
        verts_t = [(x + shift, y) for x, y in verts_t]
        center_t = (center_t[0] + shift, center_t[1])
        if knob_t is not None:
            knob_t = (knob_t[0] + shift, knob_t[1])

    return verts_t, center_t, knob_t


# ======================= Renderer =======================

def draw_helix_lattice_matplotlib(
    residue_ids: List[int],
    *,
    aa_map: Optional[Dict[int, str]] = None,           # optional: ID -> one-letter AA
    labeler: Optional[Callable[[int], str]] = None,    # if provided, overrides aa_map
    sockets: Optional[List[dict]] = None,              # each: {"socket":[id1,id2,id3], "knob":id, ...}
    out_path: Optional[str] = None,
    figsize=(6, 8),
    ellipse_size=(10, 8),
    font_size=8,
    show: bool = False,
    center_method: str = "incenter",                   # 'incenter' or 'centroid'
    triangle_edge_color: str = "#aaaaaa",              # default edge color if draw_triangle=True
    knob_facecolor: str = "#f7f1ff",                   # default background for knob label
    knob_edgecolor: str = "#6a51a3",                   # default border/label color
):
    # geometry
    latt, hrztl, vti, vtl, dgi, dgln = build_lattice(residue_ids)

    # default labeler
    if labeler is None:
        if aa_map:
            labeler = lambda rid: f"{aa_map.get(rid, '?')}{rid}"
        else:
            labeler = lambda rid: str(rid)

    fig, ax = plt.subplots(figsize=figsize)

    # guides
    for (x1, y1, x2, y2) in hrztl:
        ax.plot([x1, x2], [y1, y2], color='black', linewidth=1.5, solid_capstyle='butt', zorder=1)
    for key in dgi:
        if key in dgln:
            dx_str, dy_str = key.split('_')
            x1, y1 = int(dx_str), int(dy_str)
            x2, y2 = dgln[key]
            ax.plot([x1, x2], [y1, y2], color='black', linewidth=1.2, linestyle=(0, (2, 2)), zorder=1)
    for x in sorted(vtl.keys()):
        start = vti.get(x, None)
        end_y = vtl[x]
        if start is None or start == end_y:
            continue
        ax.plot([x, x], [start, end_y], color='red', linewidth=1.0, linestyle=(0, (1, 1)), zorder=1)

    # residues (draw both actual & helper points; label both by default)
    ew, eh = ellipse_size
    for (x, y, resid) in latt:
        ax.add_patch(Ellipse((x, y), width=ew, height=eh, facecolor='white', edgecolor='black', linewidth=0.8, zorder=2))
        ax.text(x, y, labeler(resid), ha='center', va='center', fontsize=font_size, color='black', zorder=3)

    # sockets/knobs with circular unwrapping + normalization
    if sockets:
        base_xy = _canonical_xy(latt)  # resid -> (x_mod72, y)
        for anno in sockets:
            sock_ids: List[int] = anno["socket"]
            knob_id: int = anno["knob"]
            color = anno.get("color", knob_edgecolor)
            draw_tri = anno.get("draw_triangle", False)
            draw_conn = anno.get("draw_connector", False)
            face = anno.get("facecolor", knob_facecolor)

            unwrapped = _unwrap_socket_group(sock_ids, knob_id, base_xy, tile=72, center_method=center_method)
            if not unwrapped:
                continue
            verts, (cx, cy), knob_xy = unwrapped

            # normalize into visible tile [0,72)
            verts, (cx, cy), knob_xy = _translate_to_visible_tile(verts, (cx, cy), knob_xy, tile=72)

            # optional triangle edges
            if draw_tri:
                xs = [v[0] for v in verts] + [verts[0][0]]
                ys = [v[1] for v in verts] + [verts[0][1]]
                ax.plot(xs, ys, color=color, linewidth=1.2, alpha=0.85, zorder=2)

            # optional connector from knob to center
            if draw_conn and knob_xy is not None:
                kx, ky = knob_xy
                ax.plot([kx, cx], [ky, cy], color=color, linewidth=0.8, linestyle=(0, (1.5, 2)), alpha=0.8, zorder=3)

            # knob ellipse + label at center
            ax.add_patch(Ellipse((cx, cy), width=ew * 0.9, height=eh * 0.9, facecolor=face, edgecolor=color, linewidth=1.0, zorder=4))
            ax.text(cx, cy, labeler(knob_id), ha='center', va='center', fontsize=font_size, color=color, zorder=5)

    # framing
    xs = [x for x, _, _ in latt] + [0, 72]
    ys = [y for _, y, _ in latt] + [0]
    ax.set_aspect('equal', adjustable='box')
    ax.set_xlim(min(xs) - 10, max(xs) + 10)
    ax.set_ylim(min(ys) - 20, max(ys) + 20)
    ax.axis('off')
    fig.tight_layout()

    if out_path:
        fig.savefig(out_path, dpi=200)
    if show:
        plt.show()
    plt.close(fig)
    return out_path


if __name__ == "__main__":
    # Minimal smoke test with fake IDs
    resid_list = list(range(23, 52))  # 23..51
    aa_map = {rid: 'X' for rid in resid_list}
    sockets = [
        {"socket": [27, 31, 35], "knob": 46, "color": "#9467bd", "draw_triangle": True, "draw_connector": True},
        {"socket": [33, 37, 41], "knob": 23, "color": "#2ca02c", "draw_triangle": True, "draw_connector": True},
    ]
    draw_helix_lattice_matplotlib(resid_list, aa_map=aa_map, sockets=sockets, out_path="_helix_unwrap_demo.png")
    print("Wrote _helix_unwrap_demo.png")

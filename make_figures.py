#!/usr/bin/env python3
"""
Regenerate the figures of paper.md into figures/.

    python make_figures.py            # all five (about ten minutes on two cores)
    python make_figures.py 2 4        # only figures 2 and 4
"""
import itertools
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Wedge

import newton_leaves as nl
from newton_leaves import INK, INK2, SURF, fmt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
FW, FH, AX = 17.2, 10.05, 8.3                             # inches: figure width, height, side of a square panel
BOXES = [[0.012, 0.012, AX / FW, AX / FH], [0.505, 0.012, AX / FW, AX / FH]]
CAP_Y = 0.012 + AX / FH + 0.014
HALO = [pe.withStroke(linewidth=2.4, foreground=SURF, alpha=0.9)]


def two_panels(dpi):
    fig = plt.figure(figsize=(FW, FH), dpi=dpi)
    return fig, fig.add_axes(BOXES[0]), fig.add_axes(BOXES[1]), int(round(AX * dpi))


def header(fig, title, subtitle, legends):
    """Title, one-line subtitle, and a colour key for each n in `legends` (one per panel)."""
    fig.text(0.012, 0.972, title, fontsize=15.5, fontweight="bold", color=INK, va="center")
    fig.text(0.012, 0.938, subtitle, fontsize=10.5, color=INK2, va="center")
    for x, n in zip((0.012, 0.505), legends):
        if n is None:
            continue
        names = ["1"] + [rf"e^{{2\pi i\,{k}/{n}}}" for k in range(1, n)]
        handles = [Line2D([], [], marker="s", ls="", ms=10, mfc=nl.palette(n)[k], mec="none",
                          label=f"root {k}: $z = {names[k]}$") for k in range(n)]
        fig.legend(handles=handles, loc="center left", bbox_to_anchor=(x, 0.904), ncol=n, frameon=False,
                   fontsize=9.5, labelcolor=INK2, handletextpad=0.2, columnspacing=1.3, borderaxespad=0)


def captions(fig, left, right):
    fig.text(BOXES[0][0], CAP_Y, left, fontsize=10.5, color=INK, va="bottom")
    fig.text(BOXES[1][0], CAP_Y, right, fontsize=10.5, color=INK, va="bottom")


def save(fig, name, dpi):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, name)
    fig.savefig(path, dpi=dpi, facecolor=SURF)
    plt.close(fig)
    print("wrote", path)


def tag(ax, x, y, s, fs=10, weight="normal", style="normal", rot=0, ha="center", va="center", color=INK, z=11):
    ax.text(x, y, s, fontsize=fs, fontweight=weight, style=style, rotation=rot, ha=ha, va=va, color=color,
            zorder=z, path_effects=HALO, rotation_mode="anchor")


# -----------------------------------------------------------------------------
def figure1(dpi=200):
    """n = 3: every leaf with its address; one orbit; zoom on a junction."""
    n = 3
    fig, ax1, ax2, px = two_panels(dpi)
    R = nl.render(n, 0, 2.3, px, ss=3)
    nl.show(ax1, R)
    nl.wedge_rays(ax1, R)
    placed = nl.label_leaves(ax1, R)
    orb = nl.orbit_arrows(ax1, placed, (2, 2, 2, 1, 0), rads=(-0.25, -0.25, -0.3, -0.12))
    p, hz = nl.junction((0,), n), 0.36
    for lw, col in ((2.6, SURF), (1.0, INK)):             # the zoom window, drawn under the labels
        ax1.add_patch(Rectangle((p.real - hz, p.imag - hz), 2 * hz, 2 * hz, fill=False, lw=lw, ec=col, zorder=4))
    R2 = nl.render(n, p, hz, px, ss=3)
    nl.show(ax2, R2)
    nl.label_leaves(ax2, R2, root_font=24, extra=[(p.real - 0.20, p.imag + 0.21, "1"), (p.real + 0.24, p.imag - 0.10, "0")])
    header(fig, "Newton's method for z³ − 1: every leaf has an address, and one Newton step deletes its first symbol",
           "Address = the wedges the leaf passes through under iteration (wedge s is the sector between roots s and s+1), "
           "then · and the root it ends on.", [n, None])
    captions(fig, f"The whole picture. Arrows follow one orbit:  {orb}",
             "Zoom on the junction where leaf 0·2 ends (box at left): old leaves 0, 1, 0·2 "
             "alternate with new lenses 00·2, 01·0, 02·1.")
    save(fig, "fig1_addresses_n3.png", dpi)


# -----------------------------------------------------------------------------
def figure2(dpi=150):
    """Lemma 2 in a picture: wedge 0 is a one-to-one copy of the slit plane."""
    n = 3
    fig, ax1, ax2, px = two_panels(dpi)
    solid = dict(lw=2.6, color=INK, zorder=4, solid_capstyle="round", path_effects=[pe.withStroke(linewidth=4.6, foreground=SURF)])
    dash = dict(lw=1.5, color=INK, zorder=4, ls=(0, (4, 3)), path_effects=[pe.withStroke(linewidth=3.4, foreground=SURF)])
    # left: wedge 0, everything else faded
    c, half = 0.45 + 0.78j, 1.3
    R = nl.render(n, c, half, px, ss=3)
    nl.show(ax1, R)
    ax1.add_patch(Wedge((0, 0), 9, 120, 360, fc=SURF, ec="none", alpha=0.72, zorder=1))
    nl.label_leaves(ax1, R, only=lambda w: len(w) > 2 and w[0] == 0, max_font=14)
    for k in (0, 1):                                      # the two borders of the wedge: preimages of the cuts 0 and 1
        d = nl.root(k, n)
        ax1.plot([0, 9 * d.real], [0, 9 * d.imag], **solid)
    slit = nl._slit(0, 2, n, 80)
    ax1.plot(slit.real, slit.imag, **solid)               # preimage of cut 2
    for k in range(n):                                    # preimages of the three dashed segments
        sp = nl.branch_many(0, nl._segment(k, n, 80), n)
        ax1.plot(sp.real, sp.imag, **dash)
    q = nl.junction((0,), n)
    for z in (q, 0j):
        ax1.plot(z.real, z.imag, "o", ms=6, mfc=SURF, mec=INK, mew=1.2, zorder=9)
    tag(ax1, -0.10, 1.72, "piece 00\n(maps onto wedge 0)", fs=10.5, style="italic")
    tag(ax1, -0.14, 0.52, "piece 01\n(onto wedge 1)", fs=10.5, style="italic")
    tag(ax1, 0.60, 0.20, "piece 02\n(onto wedge 2)", fs=10.5, style="italic")
    tag(ax1, 1.36, 0.50, "0", fs=22, weight="bold")
    tag(ax1, 1.36, 0.36, "(half of root leaf 0)", fs=9, style="italic")
    tag(ax1, -0.42, 1.30, "1", fs=22, weight="bold")
    tag(ax1, -0.42, 1.16, "(half of root leaf 1)", fs=9, style="italic")
    tag(ax1, 0.215, 0.215, "0\u00b72", fs=13, rot=60)
    tag(ax1, 0.03, -0.09, "origin", fs=9)
    tag(ax1, q.real + 0.19, q.imag + 0.045, "junction 0", fs=9)
    # right: the whole plane, slit along the rays from the roots to infinity
    R2 = nl.render(n, 0, 2.3, px, ss=3)
    nl.show(ax2, R2)
    nl.label_leaves(ax2, R2, max_font=14)
    for k in range(n):
        d = nl.root(k, n)
        ax2.plot([d.real, 9 * d.real], [d.imag, 9 * d.imag], **solid)
        ax2.plot([0, d.real], [0, d.imag], **dash)
    for k, (x, y) in enumerate([(1.55, 1.35), (-1.95, 0.55), (0.45, -1.9)]):
        tag(ax2, x, y, f"wedge {k}", fs=12, style="italic")
    header(fig, "Each wedge is a one-to-one copy of the whole picture",
           "N maps wedge 0 (left) one-to-one onto the plane cut along the rays from roots 0 and 1 to \u221e (right). "
           "Solid curves on the left go to the solid cuts on the right, dashed ones to the dashed segments.", [n, None])
    captions(fig, "Wedge 0 (the rest is faded): the lens 0w is the copy of the leaf w.",
             "The target. The half root leaves 0, 1 and the lens 0\u00b72 on the left cover root leaves 0, 1, 2 here.")
    save(fig, "fig2_wedge_is_a_copy.png", dpi)


# -----------------------------------------------------------------------------
def figure3(dpi=150):
    """The junction tree: lenses are its edges."""
    fig, ax1, ax2, px = two_panels(dpi)
    for ax, n, half, depth, name_len in ((ax1, 3, 2.3, 4, 2), (ax2, 5, 1.75, 2, 1)):
        R = nl.render(n, 0, half, px, ss=3, fade=0.5)
        nl.show(ax, R)
        ribs = [v for v in nl.veins(n, depth, npts=60) if v["kind"] == "midrib"]
        for lev in range(depth, 0, -1):
            lw = {1: 2.4, 2: 1.7, 3: 1.1, 4: 0.7}[lev] * (1.0 if n == 3 else 0.62)
            nl.draw_curves(ax, [v["pts"] for v in ribs if v["level"] == lev], lw=lw,
                           halo=(1.6 if lev < 3 else 0.8) * (1.0 if n == 3 else 0.6), zorder=4 + (depth - lev))
        small = [u for m in range(name_len + 1, depth) for u in itertools.product(range(n), repeat=m)]
        nl.mark_junctions(ax, n, small, labels=False, ms=3.2)
        named = [u for m in range(name_len + 1) for u in itertools.product(range(n), repeat=m)]
        off = {(): (-13, -9)}
        for u in named:
            if u:
                p = nl.junction(u, n)
                a = np.angle(p) if len(u) == 1 else np.angle(p - nl.junction(u[:-1], n))
                off[u] = (15 * np.cos(a + 0.9), 15 * np.sin(a + 0.9))
        nl.mark_junctions(ax, n, named, offsets=off, fs=10.5 if n == 3 else 11)
        for k in range(n):
            r = nl.root(k, n)
            tag(ax, 1.25 * r.real, 1.25 * r.imag, str(k), fs=24, weight="bold", z=6)
    header(fig, "The junctions form an n-ary tree, and every other leaf is a lens along one of its edges",
           "Dots: junctions, named by their wedge itinerary (∅ is the origin). Lines: the midribs of the lenses. "
           "Junction u is joined to its child us by the n − 2 lenses us·k.", [3, 5])
    captions(fig, "z³ − 1, lenses up to four steps from a root leaf: one lens per edge. Newton's map deletes the first letter of every name.",
             "z⁵ − 1, lenses up to two steps from a root leaf: three lenses per edge.")
    save(fig, "fig3_junction_tree.png", dpi)


# -----------------------------------------------------------------------------
def _frac(bits):
    """0.b_1..b_m 1 in binary, as a fraction."""
    m = len(bits)
    return f"{sum(b << (m - i) for i, b in enumerate(bits)) + 1}/{2 ** (m + 1)}"


def figure4(dpi=150):
    """Internal rays: the binary digits of the angle are the next symbols of the itinerary."""
    n = 3
    fig, ax1, ax2, px = two_panels(dpi)
    for ax, word, c, half in ((ax1, (0,), 1.05 + 0j, 2.35), (ax2, (0, 2), 0.21 + 0.36j, 0.47)):
        R = nl.render(n, c, half, px, ss=3, fade=0.45)
        nl.show(ax, R)
        *x, k = word
        cen = nl.centre(word, n)
        for m in range(4, -1, -1):                        # thin unlabelled rays first (sixteenths, thirty-seconds)
            for bits in itertools.product((0, 1), repeat=m):
                ray = nl.internal_ray(word, bits, n, npts=120)
                nl.draw_curves(ax, [ray], lw={0: 2.4, 1: 1.9, 2: 1.4, 3: 0.7, 4: 0.45}[m], halo=1.4 if m < 3 else 0.5,
                               zorder=4 + (4 - m))
                end = ray[-1]
                if m > 2 or abs(end.real - c.real) > 0.97 * half or abs(end.imag - c.imag) > 0.97 * half:
                    continue
                name = "".join(map(str, tuple(x) + tuple((k - b) % n for b in bits))) or "\u2205"
                out = (end - cen) / abs(end - cen)
                ax.plot(end.real, end.imag, "o", ms=5.5, mfc=SURF, mec=INK, mew=1.1, zorder=9)
                ax.annotate(f"{_frac(bits)} \u2192 {name}", (end.real, end.imag), xytext=(30 * out.real, 16 * out.imag),
                            textcoords="offset points", fontsize=11, color=INK, ha="center", va="center", zorder=11,
                            path_effects=HALO)
        if len(word) == 1:                                # angle 0: the straight ray to infinity
            nl.draw_curves(ax, [np.array([cen, cen + 9 * nl.root(k, n)])], lw=2.4, halo=1.4, zorder=8)
            tag(ax, c.real + 0.88 * half, cen.imag + 0.045 * half, "0 \u2192 \u221e", fs=11)
            tag(ax, cen.real + 0.14 * half, cen.imag - 0.05 * half, "root 0", fs=10, style="italic")
        else:
            rib = nl.midrib(word, n, npts=120)
            nl.draw_curves(ax, [rib[:len(rib) // 2 + 1]], lw=2.4, halo=1.4, zorder=8)
            ax.plot(rib[0].real, rib[0].imag, "o", ms=5.5, mfc=SURF, mec=INK, mew=1.1, zorder=9)
            ax.annotate("0 \u2192 \u2205  (the stem)", (rib[0].real, rib[0].imag), xytext=(52, -14), textcoords="offset points",
                        fontsize=11, color=INK, ha="center", va="center", zorder=11, path_effects=HALO)
            tag(ax, cen.real + 0.075 * half, cen.imag - 0.03 * half, "centre", fs=10, style="italic")
        ax.plot(cen.real, cen.imag, "o", ms=4.5, mfc=INK, mec=INK, zorder=9)
    header(fig, "Inside a leaf the itinerary goes on in binary",
           "Internal rays at the angles p/8 (labelled), p/16 and p/32 (thin), in turns, counter-clockwise from the leaf's stem, "
           "and the junctions they land on. In a leaf of colour k, digit 0 is the symbol k and digit 1 is k \u2212 1.", [n, None])
    captions(fig, "Root leaf 0 (digit 0 \u2192 symbol 0, digit 1 \u2192 symbol 2).  Example: 3/8 = .011, so that ray lands on junction 02.",
             "Lens 0\u00b72 (digit 0 \u2192 2, digit 1 \u2192 1), names prefixed by the lens's own 0.  Example: 3/8 = .011 lands on junction 021.")
    save(fig, "fig4_internal_rays.png", dpi)


# -----------------------------------------------------------------------------
def figure5(dpi=200):
    """The same addresses for n = 4 and n = 5."""
    fig, ax1, ax2, px = two_panels(dpi)
    caps = []
    for ax, n, half, word in ((ax1, 4, 1.9, (0, 0, 0, 3)), (ax2, 5, 1.75, (0, 0, 0, 4))):
        R = nl.render(n, 0, half, px, ss=3)
        nl.show(ax, R)
        nl.wedge_rays(ax, R)
        placed = nl.label_leaves(ax, R)
        orb = nl.orbit(word)
        assert all(w in placed for w in orb)
        caps.append(f"z{'⁴' if n == 4 else '⁵'} − 1:  {n - 2} lenses per bundle.  Example orbit:  "
                    + " → ".join(fmt(w) for w in orb))
    header(fig, "The same addresses for n = 4 and n = 5",
           "Every junction sends a bundle of n − 2 lenses to each of its n children; counter-clockwise, "
           "the bundle right after the old leaf of colour s leads to child s.", [4, 5])
    captions(fig, *caps)
    save(fig, "fig5_addresses_n4_n5.png", dpi)


if __name__ == "__main__":
    todo = [int(a) for a in sys.argv[1:]] or [1, 2, 3, 4, 5]
    for i in todo:
        {1: figure1, 2: figure2, 3: figure3, 4: figure4, 5: figure5}[i]()

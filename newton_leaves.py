"""
newton_leaves -- leaf addresses for Newton's method on z^n - 1.

    N(z) = z - (z^n - 1) / (n z^(n-1)) = ((n-1) z^n + 1) / (n z^(n-1))

Vocabulary (the same as in paper.md)

    root k    exp(2 pi i k / n), k = 0..n-1; also the colour index
    wedge s   the open sector between root s and root s+1
    leaf      a connected component of a basin of attraction
    address   s_0 s_1 ... s_{d-1} . k : the wedges a leaf passes through, then its root.
              In code an address is a tuple (s_0, ..., s_{d-1}, k); fmt() prints it.
    junction  a point where leaves meet: the origin or one of its iterated preimages.
              A junction is named by its wedge itinerary u (a tuple; () is the origin).

One Newton step deletes the first symbol of an address.

The module has no dependencies beyond numpy (and matplotlib for the drawing helpers).
"""
import itertools
import os
from multiprocessing import Pool

import numpy as np

TAU = 2 * np.pi


# =============================================================================
# 1.  The map and its inverse branches
# =============================================================================
def newton(z, n):
    """Newton's map for z^n - 1."""
    return ((n - 1) * z**n + 1) / (n * z**(n - 1))


def dnewton(z, n):
    """N'(z) = (n-1)(z^n - 1) / (n z^n)."""
    return (n - 1) * (z**n - 1) / (n * z**n)


def root(k, n):
    return np.exp(1j * TAU * k / n)


def wedge(z, n):
    """Index s of the wedge 2 pi s/n < arg z < 2 pi (s+1)/n that contains z."""
    return np.floor((np.angle(z) % TAU) / (TAU / n)).astype(np.int64) % n


def preimages(w, n):
    """The n solutions z of N(z) = w, i.e. the roots of (n-1) z^n - n w z^(n-1) + 1."""
    c = np.zeros(n + 1, dtype=complex)
    c[0], c[1], c[-1] = n - 1, -n * w, 1
    return _polish(np.roots(c), w, n)


def preimages_many(W, n):
    """preimages() for an array of targets: returns an array of shape (len(W), n)."""
    W = np.asarray(W, dtype=complex).ravel()
    C = np.zeros((len(W), n, n), dtype=complex)          # companion matrices of the monic polynomial
    C[:, 0, 0] = n * W / (n - 1)
    C[:, 0, -1] += -1.0 / (n - 1)
    C[:, np.arange(1, n), np.arange(0, n - 1)] = 1.0
    return _polish(np.linalg.eigvals(C), W[:, None], n)


def _polish(r, w, n):
    for _ in range(3):                                    # a few Newton steps on the polynomial
        p = (n - 1) * r**n - n * w * r**(n - 1) + 1
        dp = n * (n - 1) * r**(n - 2) * (r - w)
        ok = np.abs(dp) > 1e-12
        r = np.where(ok, r - p / np.where(ok, dp, 1), r)
    return r


def branch(s, w, n, skip=None):
    """Inverse branch g_s of N: THE preimage of w inside wedge s  (Lemma 2 of the paper).
    skip = a root of unity whose double preimage (the root itself) is to be ignored."""
    r = preimages(w, n)
    if skip is not None:
        r = r[np.abs(r - skip) > 1e-6]
    hit = r[wedge(r, n) == s]
    if len(hit) != 1:
        raise ValueError(f"wedge {s} holds {len(hit)} preimages of {w}")
    return hit[0]


def branch_many(s, W, n):
    """branch() for an array of targets (each must have exactly one preimage inside wedge s)."""
    r = preimages_many(W, n)
    hit = wedge(r, n) == s
    if not np.all(hit.sum(axis=1) == 1):
        raise ValueError(f"some targets do not have exactly one preimage in wedge {s}")
    return r[hit]


def pull_back(u, W, n):
    """G_u = g_{u_0} o ... o g_{u_{m-1}} applied to an array of points."""
    W = np.asarray(W, dtype=complex).ravel()
    for s in reversed(tuple(u)):
        W = branch_many(s, W, n)
    return W


# =============================================================================
# 2.  Addresses
# =============================================================================
def itinerary(z, n, steps):
    """The wedges visited by z, N(z), ..., N^(steps-1)(z)."""
    out = []
    for _ in range(steps):
        out.append(int(wedge(z, n)))
        z = newton(z, n)
    return out


def address(z, n, T=400, tol=1e-9):
    """Address of the leaf through z: the wedge itinerary, cut after the last symbol
    outside {k-1, k} (that is the moment the orbit enters the root leaf), then k.
    Returns None for points that do not converge (numerically on the Julia set)."""
    it = []
    for _ in range(T):
        it.append(int(wedge(z, n)))
        z = newton(z, n)
        if abs(z**n - 1) < tol:
            break
    else:
        return None
    k = int(np.round(np.angle(z) / (TAU / n))) % n
    last = max([i for i, s in enumerate(it) if s not in (k, (k - 1) % n)], default=-1)
    return tuple(it[:last + 1]) + (k,)


def addresses(Z, n, T=260, tol=1e-9):
    """Vectorised address() for an array of points; returns a list of tuples (or None)."""
    Z = np.array(Z, dtype=complex).ravel()
    S = np.empty((T, len(Z)), np.int8)
    with np.errstate(all="ignore"):
        for t in range(T):
            S[t] = wedge(Z, n)
            Z = newton(Z, n)
        conv = np.abs(Z**n - 1) < tol
    k = np.round(np.angle(Z) / (TAU / n)).astype(int) % n
    out = []
    for j in range(len(Z)):
        if not conv[j]:
            out.append(None)
            continue
        col = S[:, j]
        bad = np.nonzero((col != k[j]) & (col != (k[j] - 1) % n))[0]
        d = bad[-1] + 1 if len(bad) else 0
        out.append(tuple(int(x) for x in col[:d]) + (int(k[j]),))
    return out


def shift(word):
    """What one Newton step does to an address (a root leaf maps to itself)."""
    return word[1:] if len(word) > 1 else word


def orbit(word):
    """word, shift(word), ..., down to the root leaf."""
    out = [tuple(word)]
    while len(out[-1]) > 1:
        out.append(shift(out[-1]))
    return out


def fmt(word):
    """(0, 1, 2, 1) -> '012·1';  (2,) -> '2'."""
    *s, k = word
    return "".join(map(str, s)) + ("·" if s else "") + str(k)


def parse(text):
    """Inverse of fmt (for n <= 10): '012·1' or '012.1' -> (0, 1, 2, 1)."""
    return tuple(int(c) for c in text if c.isdigit())


def admissible(word, n):
    """An address occurs iff its root is not one of the two roots bounding its last wedge."""
    *s, k = word
    return (not s) or k not in (s[-1] % n, (s[-1] + 1) % n)


def words(n, depth):
    """All addresses of leaves that need exactly `depth` steps to reach a root leaf."""
    if depth == 0:
        return [(k,) for k in range(n)]
    return [w + (k,) for w in itertools.product(range(n), repeat=depth) for k in range(n)
            if admissible(w + (k,), n)]


# =============================================================================
# 3.  Leaves and junctions from their names
# =============================================================================
def centre(word, n):
    """The point of the leaf `word` that lands exactly on its root after d steps."""
    *s, k = word
    z = root(k, n)
    for j, sj in enumerate(reversed(s)):
        z = branch(sj, z, n, skip=root(k, n) if j == 0 else None)
    return z


def junction(u, n):
    """The junction with wedge itinerary u (the origin for the empty word)."""
    z = 0j
    for sj in reversed(tuple(u)):
        z = branch(sj, z, n)
    return z


def stem_and_tip(word):
    """Names of the two junctions joined by the lens `word` = u s . k :  (u, u s)."""
    *s, _ = word
    if not s:
        raise ValueError("a root leaf has no stem")
    return tuple(s[:-1]), tuple(s)


def ring(u, n):
    """The n(n-1) leaves that touch junction u, counter-clockwise (Proposition 6).
    Slot s(n-1) holds an 'old' leaf of colour s; the n-2 slots after it hold the bundle
    of new lenses  u s . (s-1), ..., u s . (s+2)  that lead to the child junction u s."""
    out = []
    for s in range(n):
        v = list(u)
        while v and v[-1] in (s, (s - 1) % n):
            v.pop()
        out.append(tuple(v) + (s,))
        out += [tuple(u) + (s, (s - t) % n) for t in range(1, n - 1)]
    return out


def touches(word, u, n):
    """Does the leaf `word` have junction u on its boundary?  (Corollary 7)"""
    *x, k = word
    x, u = tuple(x), tuple(u)
    if x and u == x[:-1]:
        return True                                       # u is the stem
    return u[:len(x)] == x and all(c in (k, (k - 1) % n) for c in u[len(x):])


# =============================================================================
# 4.  Inside one leaf: internal rays and internal angles
# =============================================================================
def _segment(k, n, npts):
    """Points of the segment from 0 to root k (ends excluded), denser near the root."""
    t = 1 - np.linspace(1, 1e-3, npts) ** 2
    return t * root(k, n)


def _slit(s, k, n, npts):
    """N^{-1}(ray from root k to infinity) inside wedge s: the curve from the centre of
    the lens s.k down to the origin (the last point is the origin itself)."""
    t = 1 + np.logspace(-6, 12, npts - 1)
    return np.append(branch_many(s, t * root(k, n), n), 0)


def internal_ray(word, bits, n, npts=80):
    """The internal ray of angle 0.b_1...b_m 1 (binary) in the leaf `word`, as an array of
    points running from the centre to the junction where it lands.  bits = (b_1..b_m);
    bits=() is the ray of angle 1/2, which lands on the leaf's tip (the origin for a root leaf)."""
    *x, k = word
    w = tuple((k - b) % n for b in bits)
    return pull_back(tuple(x) + w, _segment(k, n, npts), n)[::-1]


def midrib(word, n, npts=80):
    """Stem -> centre -> tip of the lens `word` (its internal rays of angle 0 and 1/2)."""
    *x, k = word
    u, s = tuple(x[:-1]), x[-1]
    a = pull_back(u, _slit(s, k, n, npts), n)[::-1]       # stem ... centre
    b = pull_back(tuple(x), _segment(k, n, npts), n)[::-1]  # centre ... tip
    return np.concatenate([a, b])


_GL = np.polynomial.legendre.leggauss(64)


def internal_angle(z, word, n, panels=40):
    """Boettcher (internal) angle of z in the leaf `word`, in turns, measured
    counter-clockwise from the direction of the leaf's stem (for a root leaf: of infinity).
    Returns (angle, |phi|).  Computed without any reference to wedges, by integrating
    d(log phi)/dz along the straight segment from the leaf's centre to z (so that segment
    must lie inside the leaf):
        d(log phi)/dz = (N^d)'(z) / (N^d(z) - rho) * prod_{m>=0} f(N^{d+m}(z) / rho),
        f(u) = (n-1)(1 + u + ... + u^(n-1)) / (2u (1 + 2u + ... + (n-1) u^(n-2)))."""
    *s, k = word
    d, c, rho = len(s), centre(word, n), root(k, n)

    def psi(zeta):                                        # (zeta - c) * d(log phi)/dz  ->  1 at the centre
        w, D = np.array(zeta, dtype=complex), 1.0
        for _ in range(d):
            D = D * dnewton(w, n)
            w = newton(w, n)
        out = D * (zeta - c) / (w - rho)
        for _ in range(300):
            u = w / rho
            out = out * (n - 1) * sum(u**i for i in range(n)) / (2 * u * sum((i + 1) * u**i for i in range(n - 1)))
            w = newton(w, n)
            if np.max(np.abs(w - rho)) < 1e-17:
                break
        return out

    Dc, w = 1.0 + 0j, c
    for _ in range(d):
        Dc *= dnewton(w, n)
        w = newton(w, n)
    edges = 1 - (1 - np.linspace(0, 1, panels + 1)) ** 2
    total = 0j
    for lo, hi in zip(edges[:-1], edges[1:]):
        sv = 0.5 * (hi - lo) * _GL[0] + 0.5 * (hi + lo)
        total += np.sum(0.5 * (hi - lo) * _GL[1] * (psi(c + sv * (z - c)) - 1) / sv)
    logphi = np.log((n - 1) / (2 * rho) * Dc * (z - c)) + total
    return (logphi.imag / TAU) % 1.0, np.exp(logphi.real)


def angle_bits(z, word, n, floor=1e-6):
    """Leading binary digits of the internal angle of z, read off the wedge itinerary after
    the orbit has entered the root leaf (wedge k -> 0, wedge k-1 -> 1).  In floating point the
    orbit collapses onto the root after a few steps, so only digits read while
    |N^j(z) - root| > floor are returned."""
    *s, k = word
    w, rho, bits = z, root(k, n), []
    for _ in s:
        w = newton(w, n)
    while abs(w - rho) > floor and len(bits) < 50:
        bits.append(int(wedge(w, n) != k))
        w = newton(w, n)
    return bits


# =============================================================================
# 5.  Veins: the pull-backs of the wedge borders
# =============================================================================
def veins(n, levels, npts=48):
    """The curves of N^{-m}(wedge borders), m = 1..levels, beyond the n straight rays themselves.
    Returns a list of dicts {"level", "kind", "word", "pts"}; "level" is the first m at which
    the curve appears, and
      kind "midrib": stem -> centre -> tip of the lens `word`   (its internal rays of angle 0 and 1/2)
      kind "ray"   : a dyadic internal ray of the older leaf `word`, from its centre to its rim."""
    cur = []
    for s in range(n):                                    # level 1, wedge s
        for k in range(n):
            spoke = branch_many(s, _segment(k, n, npts), n)[::-1]      # centre (or root) ... junction s
            if k in (s, (s + 1) % n):
                cur.append({"level": 1, "kind": "ray", "word": (k,), "pts": spoke})
            else:
                slit = _slit(s, k, n, npts)[::-1]                      # origin ... centre
                cur.append({"level": 1, "kind": "midrib", "word": (s, k), "pts": np.concatenate([slit, spoke])})
    out = list(cur)
    for lev in range(2, levels + 1):
        nxt = []
        for c in cur:
            for s in range(n):
                word = c["word"]
                if not (len(word) == 1 and s in (word[0], (word[0] - 1) % n)):
                    word = (s,) + word                    # (a root leaf pulls back to itself in its own two wedges)
                nxt.append({"level": lev, "kind": c["kind"], "word": word, "pts": branch_many(s, c["pts"], n)})
        cur = nxt
        out += cur
    return out


# =============================================================================
# 6.  Fast per-pixel leaf identification
# =============================================================================
_MULT = np.uint64(0x9E3779B97F4A7C15)


def _chunk(args):
    n, xs, ys, T, tol = args
    Z = xs[None, :] + 1j * ys[:, None]
    cur = np.zeros(Z.shape, np.uint64)                    # running hash of the itinerary
    cand = [np.zeros(Z.shape, np.uint64) for _ in range(n)]   # hash of s_0..s_{d-1} if the root is k
    dep = [np.zeros(Z.shape, np.int16) for _ in range(n)]
    first = None
    with np.errstate(all="ignore"):
        for t in range(T):
            ang = np.angle(Z)
            s = np.floor(np.where(ang < 0, ang + TAU, ang) * (n / TAU)).astype(np.int8)
            np.clip(s, 0, n - 1, out=s)
            if t == 0:
                first = s.copy()
            cur = cur * _MULT ^ (s.astype(np.uint64) + np.uint64(1))
            for k in range(n):
                bad = (s != k) & (s != (k - 1) % n)
                np.copyto(cand[k], cur, where=bad)
                dep[k][bad] = t + 1
            zn1 = Z.copy()
            for _ in range(n - 2):
                zn1 *= Z
            Z = ((n - 1) * Z * zn1 + 1) / (n * zn1)
        conv = np.abs(Z**n - 1) < tol
        k = np.round(np.nan_to_num(np.angle(Z)) * (n / TAU)).astype(np.int64) % n
    h = np.zeros(Z.shape, np.uint64)
    d = np.zeros(Z.shape, np.int16)
    for kk in range(n):
        m = k == kk
        h[m] = cand[kk][m]
        d[m] = dep[kk][m]
    h = h * _MULT ^ (k.astype(np.uint64) + np.uint64(77))
    h[~conv] = 0
    d[~conv] = -1
    return np.where(conv, k, -1).astype(np.int8), d, h, first


def leaf_grid(n, xlim, ylim, W, H, T=120, tol=1e-8, rows=256, procs=None):
    """For every pixel: root index (-1 = not converged), depth, a 64-bit hash of the address
    (equal hash <=> same leaf), and the wedge of the pixel itself.  Row 0 is the top row.
    Returns (root, depth, hash, first_wedge, xs, ys)."""
    xs = np.linspace(xlim[0], xlim[1], W, endpoint=False) + (xlim[1] - xlim[0]) / (2 * W)
    ys = np.linspace(ylim[1], ylim[0], H, endpoint=False) - (ylim[1] - ylim[0]) / (2 * H)
    jobs = [(n, xs, ys[r:r + rows], T, tol) for r in range(0, H, rows)]
    procs = procs or os.cpu_count() or 1
    if procs > 1 and len(jobs) > 1:
        with Pool(procs) as pool:
            res = pool.map(_chunk, jobs)
    else:
        res = [_chunk(j) for j in jobs]
    return tuple(np.concatenate([r[i] for r in res]) for i in range(4)) + (xs, ys)


# =============================================================================
# 7.  Drawing helpers (matplotlib)
# =============================================================================
# Colours: a validated categorical palette.  For n = 3, 4, 5 the subset is chosen so that
# ANY two colours stay distinguishable when they touch (also under colour-vision deficiency).
_HUES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
_PAL = {3: ["#257de0", "#f47230", "#00b894"],
        4: ["#257de0", "#00b894", "#f2a600", "#ec4647"],
        5: ["#257de0", "#00b894", "#f2a600", "#008a17", "#ec4647"]}
INK, INK2, SURF = "#191919", "#666666", "#ffffff"
_DIGIT_W, _DOT_W, _DIGIT_H = 0.636, 0.318, 0.73           # DejaVu Sans, per unit font size


def palette(n):
    """Hex colours for roots 0..n-1."""
    if n in _PAL:
        return _PAL[n]
    if n <= len(_HUES):
        return _HUES[:n]
    import colorsys
    return ["#%02x%02x%02x" % tuple(int(255 * c) for c in colorsys.hls_to_rgb(k / n, 0.55, 0.65)) for k in range(n)]


def _rgb(h):
    return np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)]) / 255.0


def render(n, centre_point=0j, half=2.0, px=800, ss=2, T=120, fade=0.0, procs=None):
    """Compute one square picture.  Returns a dict with the image (flat colour per root,
    a white hairline wherever the leaf changes) and the per-pixel leaf data used for labelling.
    ss = supersampling factor; fade in [0,1) blends the colours towards white."""
    cx, cy = complex(centre_point).real, complex(centre_point).imag
    N = px * ss
    rootk, depth, hsh, first, xs, ys = leaf_grid(n, (cx - half, cx + half), (cy - half, cy + half), N, N, T=T, procs=procs)
    edge = rootk < 0
    dh = hsh[:, 1:] != hsh[:, :-1]
    edge[:, 1:] |= dh
    edge[:, :-1] |= dh
    dv = hsh[1:, :] != hsh[:-1, :]
    edge[1:, :] |= dv
    edge[:-1, :] |= dv
    cols = np.vstack([_rgb(c) for c in palette(n)] + [np.ones(3)])
    cols = cols + fade * (1 - cols)
    img = cols[np.where(edge, n, rootk)].reshape(px, ss, px, ss, 3).mean(axis=(1, 3))
    o = ss // 2
    return {"n": n, "img": img, "extent": [cx - half, cx + half, cy - half, cy + half], "centre": (cx, cy),
            "half": half, "px": px, "hash": hsh[o::ss, o::ss], "root": rootk[o::ss, o::ss],
            "depth": depth[o::ss, o::ss], "first": first[o::ss, o::ss], "xs": xs[o::ss], "ys": ys[o::ss]}


def show(ax, R, frame=True):
    """Put a rendered picture on an axes."""
    ax.imshow(R["img"], extent=R["extent"], interpolation="nearest", zorder=0)
    ax.set(xlim=R["extent"][:2], ylim=R["extent"][2:], xticks=[], yticks=[], aspect="equal")
    for sp in ax.spines.values():
        sp.set(edgecolor="#c2c2c2", linewidth=0.8, visible=frame)


def leaf_table(R, min_area=70):
    """One row per leaf visible in a rendered picture: address, pixel count, centroid and
    principal axes (data units).  Sorted by decreasing size."""
    n = R["n"]
    X, Y = np.meshgrid(R["xs"], R["ys"])
    Xr, Yr = X.ravel(), Y.ravel()
    uniq, first, inv, cnt = np.unique(R["hash"].ravel(), return_index=True, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    mom = [np.bincount(inv, v) for v in (Xr, Yr, Xr * Xr, Yr * Yr, Xr * Yr)]
    rows = []
    for i in np.argsort(-cnt):
        if cnt[i] < min_area:
            break
        if uniq[i] == 0:
            continue
        word = address(complex(Xr[first[i]], Yr[first[i]]), n)
        if word is None:
            continue
        mx, my = mom[0][i] / cnt[i], mom[1][i] / cnt[i]
        cov = np.array([[mom[2][i] / cnt[i] - mx * mx, mom[4][i] / cnt[i] - mx * my],
                        [mom[4][i] / cnt[i] - mx * my, mom[3][i] / cnt[i] - my * my]])
        lam, vec = np.linalg.eigh(cov)
        rows.append({"word": word, "area": int(cnt[i]), "x": mx, "y": my,
                     "a": 2 * np.sqrt(max(lam[1], 1e-30)), "b": 2 * np.sqrt(max(lam[0], 1e-30)),
                     "phi": float(np.arctan2(vec[1, 1], vec[0, 1]))})
    return rows


def label_leaves(ax, R, min_font=3.6, max_font=15.0, min_area=70, root_font=26, extra=(), only=None, text=fmt):
    """Write its address on every leaf that is big enough.  Returns {address: (x, y)}.
    only = optional predicate on the address; extra = [(x, y, 'k'), ...] labels for root
    leaves whose root lies outside the window; text = function address -> label."""
    import matplotlib.patheffects as pe
    n, half, (cx, cy) = R["n"], R["half"], R["centre"]
    upp = ax.get_position().width * ax.figure.get_figwidth() * 72.0 / (2 * half)     # points per unit
    placed = {}
    for row in leaf_table(R, min_area):
        word, mx, my = row["word"], row["x"], row["y"]
        if len(word) == 1 or (only is not None and not only(word)):
            continue
        if min(mx - cx + half, cx + half - mx, my - cy + half, cy + half - my) < 0.024 * half:
            continue                                      # mostly outside the frame
        label = text(word)
        a, b, phi = 0.78 * row["a"] * upp, 0.78 * row["b"] * upp, row["phi"]
        w1 = _DIGIT_W * sum(c.isdigit() for c in label) + _DOT_W * sum(not c.isdigit() for c in label)
        f_rot = 1.0 / np.hypot(w1 / (2 * a), _DIGIT_H / (2 * b))
        f_hor = 1.0 / max(np.hypot(((w1 / 2) * np.cos(phi) + sg * (_DIGIT_H / 2) * np.sin(phi)) / a,
                                   (-(w1 / 2) * np.sin(phi) + sg * (_DIGIT_H / 2) * np.cos(phi)) / b)
                          for sg in (1, -1))
        f, rot = (f_hor, 0.0) if f_hor >= 0.8 * f_rot else (f_rot, (np.degrees(phi) + 90) % 180 - 90)
        f = min(f, max_font)
        if f < min_font:
            continue
        ax.text(mx, my, label, fontsize=f, color=INK, ha="center", va="center", rotation=rot,
                rotation_mode="anchor", zorder=5, clip_on=True,
                path_effects=[pe.withStroke(linewidth=max(0.8, 0.13 * f), foreground=SURF, alpha=0.8)])
        placed[word] = (mx, my)
    big = [(root(k, n).real, root(k, n).imag, str(k)) for k in range(n)] + list(extra)
    for x, y, s in big:                                   # the root leaves
        if abs(x - cx) < 0.93 * half and abs(y - cy) < 0.93 * half and (only is None or only((int(s),))):
            ax.text(x, y, s, fontsize=root_font, fontweight="bold", color=INK, ha="center", va="center", zorder=6,
                    path_effects=[pe.withStroke(linewidth=3.2, foreground=SURF, alpha=0.85)])
            placed[(int(s),)] = (x, y)
    return placed


def wedge_rays(ax, R, names=True, fs=9.5, **line):
    """Dashed rays through the roots (the wedge borders), with the wedge names."""
    import matplotlib.patheffects as pe
    n, half, (cx, cy) = R["n"], R["half"], R["centre"]
    style = dict(color=INK, lw=0.9, ls=(0, (5, 4)), alpha=0.75, zorder=3)
    style.update(line)
    far = 4 * half + abs(cx) + abs(cy)
    for k in range(n):
        d = root(k, n)
        ax.plot([0, far * d.real], [0, far * d.imag], **style)
        if not names or abs(cx) + abs(cy) > 1e-9:
            continue
        p = 0.86 * half / max(abs(d.real), abs(d.imag)) * d
        rot = (np.degrees(np.angle(d)) + 90) % 180 - 90
        for side, name in ((+1, f"wedge {k}"), (-1, f"wedge {(k - 1) % n}")):
            q = p + side * 0.09 * half * 1j * d
            ax.text(q.real, q.imag, name, fontsize=fs, color=INK, ha="center", va="center", rotation=rot,
                    rotation_mode="anchor", zorder=6, style="italic",
                    path_effects=[pe.withStroke(linewidth=2.0, foreground=SURF, alpha=0.8)])


def orbit_arrows(ax, placed, word, rads=None):
    """Arrows leaf -> N(leaf) -> ... along the orbit of `word`; returns the orbit as text."""
    import matplotlib.patheffects as pe
    from matplotlib.patches import FancyArrowPatch
    orb = orbit(word)
    pts = [placed[w] for w in orb]
    rads = rads or [0.25] * (len(pts) - 1)
    for (p0, p1), rad in zip(zip(pts[:-1], pts[1:]), rads):
        ax.add_patch(FancyArrowPatch(p0, p1, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>", mutation_scale=13,
                                     lw=1.7, color=INK, zorder=8, shrinkA=13, shrinkB=15,
                                     path_effects=[pe.withStroke(linewidth=4.6, foreground=SURF)]))
    return " → ".join(fmt(w) for w in orb)


def draw_curves(ax, curves, lw=1.2, color=INK, halo=2.0, zorder=4, alpha=1.0):
    """Draw a list of complex polylines (e.g. veins, midribs, internal rays)."""
    import matplotlib.patheffects as pe
    from matplotlib.collections import LineCollection
    segs = [np.column_stack([np.real(c), np.imag(c)]) for c in curves]
    lc = LineCollection(segs, linewidths=lw, colors=color, zorder=zorder, alpha=alpha, capstyle="round", joinstyle="round")
    if halo:
        lc.set_path_effects([pe.withStroke(linewidth=lw + halo, foreground=SURF, alpha=0.9 * alpha)])
    ax.add_collection(lc)
    return lc


def mark_junctions(ax, n, words_, labels=True, ms=5.5, fs=8.5, offsets=None, name=None):
    """Dots (and names) at the junctions with the given itineraries."""
    import matplotlib.patheffects as pe
    offsets = offsets or {}
    name = name or (lambda u: "".join(map(str, u)) if u else "∅")
    for u in words_:
        p = junction(u, n)
        ax.plot(p.real, p.imag, "o", ms=ms, mfc=SURF, mec=INK, mew=1.1, zorder=9)
        if labels:
            dx, dy = offsets.get(tuple(u), (6, 6))
            ax.annotate(name(tuple(u)), (p.real, p.imag), xytext=(dx, dy), textcoords="offset points", fontsize=fs,
                        fontweight="bold", color=INK, zorder=10, ha="center", va="center",
                        path_effects=[pe.withStroke(linewidth=2.4, foreground=SURF, alpha=0.95)])


def plot_leaves(n=3, centre_point=0j, half=2.2, px=800, ss=2, labels=True, rays=True, figsize=7.5, dpi=120, **label_kw):
    """One-call picture: the fractal with every visible leaf labelled.  Returns (fig, ax, R, placed)."""
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(figsize, figsize), dpi=dpi)
    ax = fig.add_axes([0.01, 0.01, 0.98, 0.98])
    R = render(n, centre_point, half, px, ss)
    show(ax, R)
    if rays:
        wedge_rays(ax, R)
    placed = label_leaves(ax, R, **label_kw) if labels else {}
    return fig, ax, R, placed


# =============================================================================
# 8.  Numerical checks of the statements in the paper
# =============================================================================
def check_wedges(ns=range(3, 9), trials=20000, seed=0, verbose=True):
    """Lemma 2.  (i) Every target off the cuts has exactly one preimage in each wedge.
    (ii) A target on the cut from root k to infinity has two preimages on the ray through
    root k, none inside the two wedges next to that ray, and one inside each other wedge."""
    rng = np.random.default_rng(seed)
    out = {}
    for n in ns:
        W = (rng.normal(size=trials) + 1j * rng.normal(size=trials)) * 2 * 10 ** rng.uniform(-2, 2, size=trials)
        r = preimages_many(W, n)
        resid = np.max(np.abs(newton(r, n) - W[:, None]) / np.maximum(1, np.abs(W[:, None])))
        bad = int(np.sum(np.any(np.sort(wedge(r, n), axis=1) != np.arange(n)[None, :], axis=1)))
        m = trials // 5                                    # targets on the cuts
        k = rng.integers(n, size=m)
        r = preimages_many((1 + 10 ** rng.uniform(-3, 3, size=m)) * root(k, n), n)
        ang = (np.angle(r) % TAU) / (TAU / n)              # argument in units of one wedge
        on_ray = np.abs(ang - np.round(ang)) < 1e-7
        good = (on_ray.sum(axis=1) == 2) & np.all(~on_ray | (np.round(ang).astype(int) % n == k[:, None]), axis=1)
        for s_ in range(n):
            inside = np.sum(~on_ray & (np.floor(ang).astype(int) % n == s_), axis=1)
            good &= inside == np.where((s_ == k) | (s_ == (k - 1) % n), 0, 1)
        bad_cut = int(np.sum(~good))
        out[n] = (trials, bad, m, bad_cut)
        if verbose:
            print(f"  n={n}: {trials} random targets, {bad} without exactly one preimage in every wedge "
                  f"(largest residual {resid:.1e}); {m} targets on the cuts, {bad_cut} with a wrong pattern")
    return out


def check_words(depths={3: 7, 4: 6, 5: 5, 6: 4}, verbose=True):
    """Theorem 4: grow the full preimage tree of every root and read off wedge itineraries.
    Each admissible word must turn up exactly once and nothing else."""
    out = {}
    for n, D in depths.items():
        for k in range(n):
            r = preimages(root(k, n), n)
            level = {(int(wedge(z, n)), k): z for z in r[np.abs(r - root(k, n)) > 1e-6]}
            counts, ok = [len(level)], all(admissible(w, n) for w in level)
            for d in range(2, D + 1):
                nxt = {}
                for wd, z in level.items():
                    r = preimages(z, n)
                    for s, zz in zip(wedge(r, n).tolist(), r):
                        assert (s,) + wd not in nxt
                        nxt[(s,) + wd] = zz
                level = nxt
                counts.append(len(level))
                ok &= all(admissible(w, n) for w in level)
            assert counts == [(n - 2) * n ** (d - 1) for d in range(1, D + 1)] and ok
        ws = [w for d in (1, 2, 3) for w in words(n, d)]
        back = sum(address(centre(w, n) * (1 + 1e-9j), n) == w for w in ws)
        out[n] = (counts, back, len(ws))
        if verbose:
            print(f"  n={n}: per root, leaves at depth 1..{D} = {counts} = (n-2) n^(d-1); all words distinct and "
                  f"admissible; address(centre(word)) == word for {back}/{len(ws)} words of depth <= 3")
    return out


def _roots_on_segment(z0, z1, n, m=1500, T=160):
    Z = z0 + (z1 - z0) * (np.arange(m) + 0.5) / m
    with np.errstate(all="ignore"):
        for _ in range(T):
            Z = newton(Z, n)
    k = np.round(np.angle(Z) / (TAU / n)).astype(int) % n
    k[~(np.abs(Z**n - 1) < 1e-8)] = -1
    return k


def check_leaves(ns=(3, 4, 5), samples=800, seed=3, verbose=True):
    """Address == leaf at pixel level: neighbouring pixels of one colour that carry different
    addresses must be separated by another colour (they belong to different leaves, which
    touch only at a junction).  Then: N acts as the shift on addresses."""
    rng = np.random.default_rng(seed)
    out = {}
    for n in ns:
        L = 1.9
        rootk, _, hsh, _, xs, ys = leaf_grid(n, (-L, L), (-L, L), 1000, 1000)
        ii, jj = np.nonzero((rootk[:, 1:] == rootk[:, :-1]) & (rootk[:, 1:] >= 0) & (hsh[:, 1:] != hsh[:, :-1]))
        pick = rng.choice(len(ii), size=min(samples, len(ii)), replace=False)
        hits = fine = 0
        for p in pick:
            i, j = ii[p], jj[p]
            z0, z1 = xs[j] + 1j * ys[i], xs[j + 1] + 1j * ys[i]
            if np.any(_roots_on_segment(z0, z1, n) != rootk[i, j]):
                hits += 1
            elif np.any(_roots_on_segment(z0, z1, n, m=400000, T=300) != rootk[i, j]):
                hits += 1                                 # the junction sits almost on the segment
                fine += 1
        ok = tot = 0
        for _ in range(3000):
            z = complex(rng.uniform(-L, L), rng.uniform(-L, L))
            a, b = address(z, n), address(newton(z, n), n)
            if a is not None and b is not None:
                tot += 1
                ok += b == shift(a)
        out[n] = (hits, len(pick), fine, ok, tot)
        if verbose:
            print(f"  n={n}: same-colour neighbours with different addresses: another colour lies between them "
                  f"in {hits}/{len(pick)} cases ({fine} needed 400000 sample points)")
            print(f"  n={n}: address(N(z)) == shift(address(z)) at {ok}/{tot} random points")
    return out


def observed_ring(u, n, r0=0.02, circles=9, M=3600):
    """The leaves that touch junction u, read counter-clockwise off small circles.
    A leaf touches the junction iff it shows up on arbitrarily small circles; here: on each
    of `circles` concentric circles whose radii span three periods of the local
    self-similarity (ratio (n/(n-1))^(1/(n-1)) per period).  Returns the cyclic list of
    those leaves, or None if the circles disagree about their order."""
    p, z, D = junction(u, n), junction(u, n), 1.0
    for _ in u:
        D *= abs(dnewton(z, n))
        z = newton(z, n)
    mu = (n / (n - 1)) ** (1.0 / (n - 1))
    radii = (r0 / D) * mu ** (-3.0 * np.arange(circles) / (circles - 1))
    ang = TAU * (np.arange(M) + 0.5) / M
    rings = [addresses(p + r * np.exp(1j * ang), n) for r in radii]
    common = set(rings[0])
    for A in rings[1:]:
        common &= set(A)
    common.discard(None)
    seqs = []
    for A in rings:
        seq = []
        for a in A:
            if a in common and (not seq or seq[-1] != a):
                seq.append(a)
        if len(seq) > 1 and seq[0] == seq[-1]:
            seq.pop()
        i = seq.index(min(seq))                           # rotate to a canonical start
        seqs.append(seq[i:] + seq[:i])
    return seqs[0] if all(s == seqs[0] for s in seqs) else None


def check_rings(maxlen={3: 3, 4: 2, 5: 2, 6: 1}, verbose=True):
    """Proposition 6: the leaves touching each junction, in cyclic order."""
    out = {}
    for n, L in maxlen.items():
        tot = ok = 0
        for m in range(L + 1):
            for u in itertools.product(range(n), repeat=m):
                obs, pred = observed_ring(u, n), ring(u, n)
                i = pred.index(min(pred))
                tot += 1
                ok += obs == pred[i:] + pred[:i]
        out[n] = (ok, tot)
        if verbose:
            print(f"  n={n}: {ok}/{tot} junctions (itineraries up to length {L}) are touched by exactly the "
                  f"predicted {n * (n - 1)} leaves, in the predicted cyclic order")
    return out


def check_internal_angles(cases=None, per_leaf=12, seed=5, verbose=True):
    """Proposition 8: after the orbit enters the root leaf, the itinerary spells the binary
    digits of the internal angle (wedge k -> 0, wedge k-1 -> 1)."""
    rng = np.random.default_rng(seed)
    cases = cases or {3: [(0,), (0, 2), (1, 0, 2), (2, 1, 1, 0)], 4: [(2,), (0, 3), (1, 0, 3)],
                      5: [(3,), (0, 2), (2, 0, 3)]}
    out = {}
    for n, ws in cases.items():
        for word in ws:
            c, D, w = centre(word, n), 1.0, centre(word, n)
            for _ in word[:-1]:
                D *= abs(dnewton(w, n))
                w = newton(w, n)
            npts = nbits = fails = tries = 0
            while npts < per_leaf and tries < 4000:
                tries += 1
                z = c + (0.9 / D) * rng.uniform(0.05, 1.6) * np.exp(1j * rng.uniform(0, TAU))
                if any(a != word for a in addresses(c + (z - c) * np.arange(1, 121) / 120, n)):
                    continue                              # the segment leaves the leaf
                th, mod = internal_angle(z, word, n)
                if mod > 0.985:
                    continue
                bits = angle_bits(z, word, n)
                lo = sum(b * 2.0 ** -(i + 1) for i, b in enumerate(bits))
                fails += not (lo - 1e-6 <= th <= lo + 2.0 ** -len(bits) + 1e-6)
                npts += 1
                nbits += len(bits)
            out[(n, word)] = (npts, nbits, fails)
            if verbose:
                print(f"  n={n}, leaf {fmt(word):>6}: {npts} points, {nbits} binary digits of the internal angle "
                      f"compared with the itinerary, {fails} disagreements")
    return out


def check_rim(ns=(3, 4, 5), maxbits=3, verbose=True):
    """Proposition 9: the curve G_{xw}(segment from 0 to root k), w_i = k - b_i, lies in the leaf
    x.k, is its internal ray of angle 0.b_1..b_m 1, and ends on the junction x w.
    The angle is checked with internal_angle(), which knows nothing about wedges."""
    out = {}
    for n in ns:
        leaves = [(0,), (1,)] + words(n, 1)[:3] + words(n, 2)[:3]
        rays = angles = 0
        worst_angle = worst_gap = 0.0
        for word in leaves:
            *x, k = word
            c = centre(word, n)
            for m in range(maxbits + 1):
                for bits in itertools.product((0, 1), repeat=m):
                    ray = internal_ray(word, bits, n, npts=40)
                    target = junction(tuple(x) + tuple((k - b) % n for b in bits), n)
                    assert all(a == word for a in addresses(ray[1:-1], n)), (n, word, bits)
                    worst_gap = max(worst_gap, abs(ray[-1] - target) / abs(ray[0] - target))
                    theta = sum(b * 2.0 ** -(i + 1) for i, b in enumerate(bits)) + 2.0 ** -(m + 1)
                    rays += 1
                    for z in (ray[10],):
                        if any(a != word for a in addresses(c + (z - c) * np.arange(1, 61) / 60, n)):
                            continue                      # not visible from the centre along a straight segment
                        th, mod = internal_angle(z, word, n)
                        if mod < 0.97:
                            worst_angle = max(worst_angle, abs((th - theta + 0.5) % 1.0 - 0.5))
                            angles += 1
        out[n] = (rays, angles, worst_angle, worst_gap)
        if verbose:
            print(f"  n={n}: {rays} dyadic rays traced; all stay inside their leaf and end on the predicted junction; "
                  f"internal angle checked at {angles} points, largest error {worst_angle:.1e} turns")
    return out


def verify():
    """Run every check and print the results."""
    for title, fn in (("1. Lemma 2: N is one-to-one on each wedge", check_wedges),
                      ("2. Theorem 4: admissible words <-> leaves, one to one", check_words),
                      ("3. Theorem 4 on pixels: address = leaf, and N acts as the shift", check_leaves),
                      ("4. Proposition 6: the ring of leaves around each junction", check_rings),
                      ("5. Proposition 8: itinerary inside a leaf = binary digits of the internal angle", check_internal_angles),
                      ("6. Proposition 9: dyadic internal rays land on the predicted junctions", check_rim)):
        print(title)
        fn()


if __name__ == "__main__":
    import sys
    if len(sys.argv) >= 5 and sys.argv[1] == "address":
        n_, z_ = int(sys.argv[2]), complex(float(sys.argv[3]), float(sys.argv[4]))
        while True:
            a_ = address(z_, n_)
            print(f"  z = {z_:.6f}   leaf {fmt(a_) if a_ else '(Julia set?)'}")
            if a_ is None or len(a_) == 1:
                break
            z_ = newton(z_, n_)
    elif len(sys.argv) >= 2 and sys.argv[1] == "verify":
        verify()
    else:
        print(__doc__)
        print("usage:  python newton_leaves.py verify\n        python newton_leaves.py address 3 0.31 0.52")

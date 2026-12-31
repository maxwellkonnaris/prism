"""Draw the three animations in the prism README.

    Rscript docs/readme/readme_example.R docs/readme     # runs prism, writes example_*.csv
    python docs/readme/make_readme_gifs.py docs/readme   # draws from those files

Needs numpy, matplotlib and pillow, and uses the Inter font if installed. Every number on
screen comes from the CSV files or is computed from them below. Writes three GIFs and,
for readers who prefer reduced motion, a still image of each.
"""
import csv, hashlib, itertools, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image

plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "mathtext.fontset": "cm"})
HERE = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parent)
A, B, C = 0, 1, 2


def table(name):
    with open(HERE / f"example_{name}.csv") as f: return list(csv.DictReader(f))


# ------------------------------------------------ the worked example, as run by prism
DATA = table("data")
Y = np.array([[float(r[k]) for r in DATA] for k in "ABC"])
LT = np.array([float(r["log_total"]) for r in DATA])
P = (Y + .5) / (Y + .5).sum(0)
L = np.log(P)
S = np.cov(L)                                   # covariance of the log shares
SD = np.sqrt(np.diag(S))
RINV = np.linalg.inv(np.corrcoef(L))
TRUE = float(table("truth")[0]["true_cov"])
RES = {(r["input"], r["feature_i"] + r["feature_j"]): r for r in table("results")}
def ci(k, pair="AC"): return tuple(np.inf if RES[k, pair][e] == "Inf" else float(RES[k, pair][e]) for e in ("ci_lower", "ci_upper"))
CI = {k: ci(k) for k in ("nothing", "sigma", "both", "measured")}
DRAWS = np.array([[float(r[k]) for k in ("rel", "lower", "upper")] for r in table("draws")])
FIRST = table("first_draw")
PICKED = np.array([int(r["picked"]) for r in FIRST])
P1 = np.array([[float(r[f"share.{k}"]) for r in FIRST] for k in "ABC"])
S1 = np.cov(np.log(P1))
LO, HI, T = .75, 1.25, .20                      # the limits used in the README


def reach(i, j, t):
    """Largest sd_i rho_i + sd_j rho_j with |rho_d| <= t for all d, jointly feasible.

    Exact: at the maximum some correlations sit at +-t and the rest at the best point
    of the ellipsoid rho' R^-1 rho <= 1, so try every such combination.
    """
    a = np.zeros(3); a[i], a[j] = SD[i], SD[j]
    best = (0., np.zeros(3))
    for pattern in itertools.product((-t, None, t), repeat=3):
        U = [d for d in range(3) if pattern[d] is None]; K = [d for d in range(3) if d not in U]
        x = np.array([0. if v is None else v for v in pattern])
        if U:
            Q = np.linalg.inv(RINV[np.ix_(U, U)])
            x[U] = -Q @ RINV[np.ix_(U, K)] @ x[K]
        slack = 1 - x @ RINV @ x
        if slack < -1e-10: continue
        if U and a[U].any(): x[U] += np.sqrt(max(slack, 0) / (a[U] @ Q @ a[U])) * Q @ a[U]
        if np.abs(x).max() <= t + 1e-10 and a @ x > best[0]: best = (a @ x, x)
    return best


def upper(s, g, rel=None): return (S[A, C] if rel is None else rel) + g * s + s ** 2
def lower(s, g, rel=None): return (S[A, C] if rel is None else rel) - g * s + s ** 2


FULL = reach(A, C, 1.)[0]                       # largest sd_A rho_A + sd_C rho_C over all feasible rho
G = reach(A, C, T)[0]                           # the same with every |rho| <= T
REL = S[A, C]
COUNTS = np.cov(L + LT)[A, C]                   # covariance of the log cells in these 100 samples
SIG_HAT = LT.std(ddof=1)
RHO_HAT = [np.corrcoef(L[d], LT)[0, 1] for d in range(3)]
assert abs(REL + SIG_HAT * (SD[A] * RHO_HAT[A] + SD[C] * RHO_HAT[C]) + SIG_HAT ** 2 - COUNTS) < 1e-9

# ------------------------------------------------------------------- drawing
BG, INK, SOFT, LINE = "#102E41", "#FFFFFF", "#BFD0DA", "#5B7A8B"
MINT, GOLD, NEG, POS, ZERO = "#6EE7CF", "#FFD479", "#FF9080", "#74C3FF", "#D5DEE6"
STEP_MS = 60                        # one animation frame


def num(x, d=3, plus=True):
    s = f"{abs(x):.{d}f}"
    if float(s) == 0: return s
    return ("\u2212" if x < 0 else "+" if plus else "") + s


def ease(u): return u * u * (3 - 2 * u)
def key(t, *pts):
    """Eased value at time t through (time, value) points."""
    if t <= pts[0][0]: return pts[0][1]
    for (t0, v0), (t1, v1) in zip(pts, pts[1:]):
        if t < t1: return v0 + (v1 - v0) * ease((t - t0) / (t1 - t0))
    return pts[-1][1]




def width(ax, s, size, weight, cache={}):
    k = (s, size, weight)
    if k not in cache:
        m = ax.text(0, 0, s, fontsize=size * .72, weight=weight)
        cache[k] = m.get_window_extent(ax.figure.canvas.get_renderer()).width; m.remove()
    return cache[k]


class Page:
    def __init__(self, parts, part=0):
        self.parts, self.part = parts, part
        self.fig = plt.figure(figsize=(12, 7.5), dpi=100, facecolor=BG)
        self.ax = self.fig.add_axes([0, 0, 1, 1]); self.new()
    def new(self):
        self.ax.clear(); self.ax.set(xlim=(0, 1200), ylim=(0, 750)); self.ax.axis("off")
    def line(self, x, y, c=LINE, w=2, a=1., ls="-", z=2, **k):
        if a > 0: self.ax.plot(x, y, color=c, lw=w, alpha=a, ls=ls, zorder=z, **k)
    def dot(self, x, y, c, s=10, a=1., m="o", edge=BG, z=6, ew=1.5):
        if a > 0: self.ax.plot([x], [y], m, color=c, ms=s, alpha=a, mec=edge, mew=ew, zorder=z)
    def rect(self, x, y, w, h, c, a=1., z=2):
        if a > 0 and w > 0 and h > 0: self.ax.add_patch(Rectangle((x, y), w, h, fc=c, alpha=a, zorder=z, lw=0))
    def pieces(self, x, y, parts, size=22, ha="left", w="normal", a=1., z=5):
        """Coloured pieces of text or $math$ on one baseline. Returns (left, right) of each piece."""
        xs, at = [], 0.
        for s, c in parts:
            gap = lambda t: .27 * size * (len(t) if t.strip() == "" else 1 if t[:1] == " " or t[-1:] == " " else 0)
            lead = .27 * size * (len(s) - len(s.lstrip(" "))) if s.strip() else .27 * size * len(s)
            trail = .27 * size * (len(s) - len(s.rstrip(" "))) if s.strip() else 0
            wd = width(self.ax, s.strip(), size, w) if s.strip() else 0
            xs.append((at + lead, at + lead + wd)); at += lead + wd + trail
        x -= {"left": 0, "center": at / 2, "right": at}[ha]
        for (s, c), (l, r) in zip(parts, xs):
            if s.strip() and a > 0:
                self.ax.text(x + l, y - .36 * size, s.strip(), fontsize=size * .72, color=c, weight=w, alpha=a, va="baseline", zorder=z)
        return [(x + l, x + r) for l, r in xs]
    def text(self, x, y, s, size=22, c=INK, ha="left", w="normal", a=1., z=5):
        """Text that may contain $math$."""
        return self.pieces(x, y, [(f"${q}$" if i % 2 else q, c) for i, q in enumerate(s.split("$")) if q], size, ha, w, a, z)
    def code(self, x, y, s, size=23, c=INK, a=1., ha="left"):
        """One line of R."""
        if a > 0: self.ax.text(x, y - .36 * size, s, fontsize=size * .72, color=c, alpha=a, ha=ha, va="baseline", family="DejaVu Sans Mono", zorder=6)
    def caption(self, t, beats):
        """beats: (start second, title, one plain sentence)."""
        i = max(k for k, b in enumerate(beats) if t >= b[0] - 1e-9)
        f = lambda n: 1. if i == 0 or beats[i][n] == beats[i - 1][n] else min(1., .2 + (t - beats[i][0]) / .35)
        n = len(self.parts); step = 1095 / n; wide = step - 15
        for k, name in enumerate(self.parts):
            x, on = 60 + step * k, k == self.part
            self.rect(x, 735, wide, 4, INK if on else LINE, 1 if k <= self.part else .5)
            self.text(x + wide / 2, 714, f"{k + 1}. {name}", 21, INK if on else LINE if k > self.part else SOFT, "center", "semibold" if on else "normal")
        self.text(600, 660, beats[i][1], 36, ha="center", w="bold", a=f(1))
        self.text(600, 612, beats[i][2], 24, SOFT, "center", a=f(2))
    def image(self):
        self.fig.canvas.draw()
        return Image.fromarray(np.asarray(self.fig.canvas.buffer_rgba())[..., :3].copy())


def on(t, s, d=.45): return key(t, (s, 0), (s + d, 1))

# symbols: sigma, rho and Sigma^rel are prism's sigma_L/sigma_U, rho_L/rho_U and Sigma_rel
ST, SA, SC, RA, RC, SG = r"\sigma", "s_A", "s_C", r"\rho_A", r"\rho_C", r"\Sigma_{AC}"
SR, TOT = r"\Sigma_{AC}^{\mathrm{rel}}", r"\mathrm{total}"
def W(d): return rf"W_{d}"
def WC(d): return rf"P_{d}"
def m(s, c=INK): return (f"${s}$", c)

GREENS = {A: MINT, B: "#3C5B6D", C: "#2FA08F"}
SHOW = 6                                        # samples drawn as bars


def share_bars(p, x0, y0, step, bw, h, a=1.):
    for n in range(SHOW):
        y = y0
        for d in (C, B, A):
            p.rect(x0 + n * step, y, bw, h * P[d, n], GREENS[d], a); y += h * P[d, n]
        p.text(x0 + n * step + bw / 2, y0 - 20, str(n + 1), 21, SOFT, "center", a=a)
    x = x0 + (SHOW - 1) * step + bw + 12; y = y0
    for d, s, c in ((C, "C", "#4FC4B1"), (B, "B", SOFT), (A, "A", MINT)): p.text(x, y + h * P[d, SHOW - 1] / 2, s, 24, c, w="bold", a=a); y += h * P[d, SHOW - 1]


V0, V1 = -.8, 2.4                               # covariance axis


def numberline(p, y, lo, hi, a=1., x0=250, x1=950, labels=True, d=2, truth=False, size=27, tick=True):
    """An interval for the covariance, coral below zero and blue above."""
    f = lambda v: x0 + (min(v, V1) - V0) / (V1 - V0) * (x1 - x0)
    p.line([x0, x1], [y, y], LINE, 3, a)
    for l, h, c in ((lo, min(hi, 0), NEG), (max(lo, 0), hi, POS)):
        if h > l: p.line([f(l), f(h)], [y, y], c, 12, a, z=4, solid_capstyle="butt")
    p.line([f(0)] * 2, [y - 24, y + 24], INK, 3, a, z=5)
    if tick: p.text(f(0), y - 40, "0", 24, INK, "center", "bold", a)
    if labels:
        for v, side in ((lo, -1), (hi, 1)):
            c = NEG if v < 0 else POS
            if v > V1: p.dot(f(v) + 6, y, POS, 22, a, ">", z=6, edge="none"); p.text(f(v), y + 38, "no upper limit", 23, POS, "center", "bold", a); continue
            x = f(v); lx = min(x, f(0) - 42) if v < 0 else max(x, f(0) + 42) if side < 0 else x
            p.dot(x, y, c, 15, a); p.text(lx, y + 38, num(v, d), size, c, "center", "bold", a)
    if truth: p.dot(f(TRUE), y, INK, 17, a, "D", z=8)
    return f


# =============================================================== GIF 1: why you need prism
WHY = ["The question", "The missing total", "The model", "What is known"]


def why_question(p, t):
    p.caption(t, [(0, "Do species A and C rise and fall together?", "We want the covariance of their log cell counts across samples."),
                  (7, "Sequencing measures shares, not cells", "It tells us what fraction of each sample is A, B or C. The total number of cells is lost.")])
    if t < 7:
        q = p.pieces(600, 430, [m(SG), m(r"\;=\;\mathrm{Cov}(\,\log\,"), m(W("A")), m(r",\;\log\,"), m(W("C")), m(r"\,)")], 64, "center")
        for k, s in ((2, "cells of A\nin a sample"), (4, "cells of C\nin a sample")):
            for r, u in enumerate(s.split("\n")): p.text(sum(q[k]) / 2, 352 - 28 * r, u, 23, SOFT, "center", a=on(t, .8))
        a = on(t, 2.2)
        p.pieces(330, 190, [m(rf"{SG}>0", POS)], 40, "center", a=a); p.text(330, 140, "more A goes with more C", 24, POS, "center", a=a)
        a = on(t, 3.4)
        p.pieces(870, 190, [m(rf"{SG}<0", NEG)], 40, "center", a=a); p.text(870, 140, "more A goes with less C", 24, NEG, "center", a=a)
    else:
        p.text(60, 420, "Shares", 26, MINT, w="bold"); p.text(60, 388, "measured", 23, SOFT)
        share_bars(p, 290, 290, 130, 88, 270)
        p.text(60, 270, "Sample", 21, SOFT)
        a = on(t, 8.3); p.text(60, 165, "Total cells", 26, GOLD, w="bold", a=a); p.text(60, 133, "not measured", 23, SOFT, a=a)
        for n in range(SHOW): p.text(334 + 130 * n, 150, "?", 50, GOLD, "center", "bold", a=a)


def why_flip(p, t):
    p.caption(t, [(0, "In the shares, A and C move in opposite directions", f"Each dot is one of 100 samples. The log shares have covariance {num(REL, 2)}."),
                  (7, "Now put the missing totals back", "Each log cell count is the log share plus the log total, so each dot slides along the diagonal."),
                  (14, "In the cells, A and C rise and fall together", f"The covariance of the log cell counts is {num(COUNTS, 2)}. The shares gave the wrong sign.")])
    v = key(t, (8, 0), (13.2, 1)); u = v * (LT - LT.mean())
    a, c = L[A] - L[A].mean() + u, L[C] - L[C].mean() + u
    X, Y0, H, k = 90, 90, 455, 66; WW = 560
    fx, fy = lambda q: X + WW / 2 + q * k, lambda q: Y0 + H / 2 + q * k
    p.line([X, X, X + WW], [Y0 + H, Y0, Y0])
    word = "share" if v == 0 else "cells"
    p.text(X + WW, Y0 - 26, f"log {word} of A" if v == 0 else "log cells of A", 22, SOFT, "right")
    p.ax.text(X - 24, Y0 + H, f"log {word} of C", fontsize=22 * .72, color=SOFT, ha="center", va="top", rotation=90)
    cov = np.cov(a, c)[0, 1]; col = NEG if cov < 0 else POS
    if v > 0:
        for i in range(100): p.line(fx(np.array([a[i] - u[i], a[i]])), fy(np.array([c[i] - u[i], c[i]])), GOLD, 1.3, .45, z=3)
    p.ax.scatter(fx(a), fy(c), s=52, color=MINT, edgecolor=BG, lw=1, zorder=6)
    # the long direction of the cloud
    w_, V_ = np.linalg.eigh(np.cov(a, c)); d = V_[:, 1] * np.sqrt(w_[1]) * 2.1
    p.line(fx(np.array([-d[0], d[0]])), fy(np.array([-d[1], d[1]])), col, 4, z=7)
    p.text(930, 440, f"Covariance of the log {'shares' if v == 0 else 'cells'}", 24, SOFT, "center")
    p.text(930, 375, num(cov, 2), 66, col, "center", "bold")
    p.text(930, 305, "more A, less C" if cov < 0 else "more A, more C", 26, col, "center")
    p.text(930, 190, "This study is simulated,", 22, SOFT, "center"); p.text(930, 160, "so we know the real totals.", 22, SOFT, "center")


def why_statement(p, t):
    p.caption(t, [(0, "This is the problem prism solves", "The shares never changed. The missing total decided the sign.")])
    q = p.pieces(600, 480, [m(rf"{SR}<0", MINT), ("       ", INK), m(r"\Rightarrow", GOLD), ("       ", INK), m(rf"{SG}<0")], 58, "center")
    mid = sum(q[2]) / 2; p.line([mid - 14, mid + 14], [452, 504], NEG, 4.5, z=7)
    p.text(sum(q[0]) / 2, 400, "covariance of the log shares", 23, MINT, "center"); p.text(mid, 400, "does not mean", 23, GOLD, "center"); p.text(sum(q[4]) / 2, 400, "covariance of the log cells", 23, INK, "center")
    for k, one in enumerate(("Which covariances fit these shares?", "Which are left once we say something about the total?")):
        a = on(t, 2 + 1.8 * k); y = 275 - 110 * k
        p.rect(170, y - 42, 860, 84, INK, .07 * a); p.rect(170, y - 42, 5, 84, GOLD, a); p.text(600, y, one, 27, INK, "center", "semibold", a)


def full_equation(p, y, a=1., size=40, brackets=False, glow=()):
    parts = [("S", m(SG)), ("", m(r"\;=\;")), ("rel", m(SR, MINT)), ("", m(r"\;+\;")), ("st", m(ST, GOLD)), ("", m(r"\,(\,")), ("sA", m(SA, MINT)), ("rA", m(rf"\,{RA}", GOLD)), ("", m(r"\;+\;")),
             ("sC", m(SC, MINT)), ("rC", m(rf"\,{RC}", GOLD)), ("", m(r"\,)")), ("", m(r"\;+\;")), ("st2", m(rf"{ST}^2", GOLD))]
    q = p.pieces(600, y, [x for _, x in parts], size, "center", a=a)
    for (n, (_, c)), (l, r) in zip(parts, q):
        if n and n in glow: p.line([l + 2, r - 2], [y - .85 * size] * 2, c, 4, a)
    if brackets:
        for i, j, one, two, c in ((2, 2, "shares with", "each other", MINT), (4, 11, "shares with", "the total", GOLD), (13, 13, "the total", "with itself", GOLD)):
            l, r = q[i][0] - 4, q[j][1] + 4; p.line([l, l, r, r], [y - 40, y - 52, y - 52, y - 40], c, 2.5, a); p.text((l + r) / 2, y - 78, one, 23, c, "center", a=a); p.text((l + r) / 2, y - 106, two, 23, c, "center", a=a)


def why_model(p, t):
    p.caption(t, [(0, "Each cell count is a share times a total", "In any one sample, A and C are multiplied by the same total."),
                  (6, "Logs turn the product into a sum", "Each log count is a log share plus the log total."),
                  (11.5, "Put both sums into the covariance", "The log total now appears on both sides."),
                  (17.5, "Multiplying out gives three parts", "Only the first part comes from the shares alone.")])
    dim = lambda s, e: on(t, s) * (1 - .55 * on(t, e))
    a = dim(0, 11.5)
    q = p.pieces(330, 535, [m(W("A")), m(r"\,=\,"), m(WC("A"), MINT), m(r"\,\times\,"), m(TOT, GOLD)], 40, "center", a=a)
    p.pieces(870, 535, [m(W("C")), m(r"\,=\,"), m(WC("C"), MINT), m(r"\,\times\,"), m(TOT, GOLD)], 40, "center", a=a)
    b = on(t, .8) * (1 - on(t, 5.6, .4))
    for k, s, c in ((0, "cells", SOFT), (2, "share", MINT)): p.text(sum(q[k]) / 2, 480, s, 24, c, "center", a=b)
    a = dim(6, 17.5)
    for x, d in ((330, "A"), (870, "C")): p.pieces(x, 452, [m(rf"\log\,{W(d)}"), m(r"\,=\,"), m(rf"\log\,{WC(d)}", MINT), m(r"\,+\,"), m(rf"\log\,{TOT}", GOLD)], 35, "center", a=a)
    a = dim(11.5, 17.5)
    p.pieces(600, 362, [m(SG), m(r"\,=\,\mathrm{Cov}(\,"), m(rf"\log\,{WC('A')}", MINT), m(r"\,+\,"), m(rf"\log\,{TOT}", GOLD), m(r"\,,\;"), m(rf"\log\,{WC('C')}", MINT), m(r"\,+\,"), m(rf"\log\,{TOT}", GOLD), m(r"\,)")], 37, "center", a=a)
    full_equation(p, 235, on(t, 17.5), 46, brackets=True)


ROWS = [(SR, "covariance of the log shares of A and C", num(REL)), (rf"{SA},\;{SC}", "SDs of the log shares of A and C", f"{SD[A]:.3f}, {SD[C]:.3f}"),
        (ST, "SD of the log total: how much the totals vary", "?"), (rf"{RA},\;{RC}", "correlations of each log share with the log total", "?")]


def why_known(p, t):
    p.caption(t, [(0, "The shares give us the mint values", "They describe the measured log shares, so the data identify them."),
                  (6.5, "The gold values depend on the missing total", "Different totals change them without changing a single share."),
                  (13, "Collecting more samples does not help", "It sharpens the mint values. It never reveals the gold ones.")])
    full_equation(p, 545, size=40, glow=("rel", "sA", "sC") if t < 6.5 else ("st", "rA", "rC", "st2"))
    p.text(75, 465, "Symbol", 21, SOFT); p.text(235, 465, "What it is", 21, SOFT); p.text(885, 465, "Value", 21, SOFT, "center"); p.text(1130, 465, "From the shares?", 21, SOFT, "right")
    for k, (s, what, v) in enumerate(ROWS):
        a = on(t, (.6, 2, 7, 8.6)[k]); y = 405 - 88 * k; c = MINT if k < 2 else GOLD
        p.rect(50, y - 38, 1100, 76, c, .10 * a); p.rect(50, y - 38, 5, 76, c, a)
        p.pieces(75, y, [m(s, c)], 36, a=a); p.text(235, y, what, 24, INK, a=a); p.text(885, y, v, 28, c, "center", "bold", a); p.text(1130, y, "Identified" if k < 2 else "Not identified", 24, c, "right", "semibold", a)


def why_job(p, t):
    p.caption(t, [(0, "What prism does", "It tries every total that fits the shares and what you tell it, and reports the covariances left.")])
    full_equation(p, 520, .55, 34)
    q = p.pieces(600, 440, [m(SG), m(r"\;\approx\;"), m(num(REL).replace("\u2212", "-"), MINT), m(r"\;+\;"), m(ST, GOLD), m(r"\,(\,"), m(f"{SD[A]:.3f}", MINT), m(rf"\,{RA}", GOLD), m(r"\;+\;"), m(f"{SD[C]:.3f}", MINT), m(rf"\,{RC}", GOLD), m(r"\,)"), m(r"\;+\;"), m(rf"{ST}^2", GOLD)], 42, "center", a=on(t, .6))
    for x, one, two, c, s in ((210, "Your counts", "give the mint values", MINT, 2), (600, "What you say about totals", "limits the gold values", GOLD, 3.4), (990, "prism", "gives the range that is left", INK, 4.8)):
        a = on(t, s); p.rect(x - 175, 190, 350, 130, c, .10 * a); p.rect(x - 175, 316, 350, 4, c, a); p.text(x, 272, one, 25, c, "center", "bold", a); p.text(x, 230, two, 22, SOFT, "center", a=a)
    for x in (405, 795): p.text(x, 255, "+" if x == 405 else "=", 34, INK, "center", "bold", on(t, 3.4 if x == 405 else 4.8))
    p.text(600, 110, "Next: what you can tell prism, and how it changes the answer.", 24, SOFT, "center", a=on(t, 6))


# ======================================================== GIF 2: what you can tell prism
TELL = ["Nothing", r"Limits on $\sigma$", r"Limits on $\sigma$ and $\rho$", "Measured totals", "Side by side"]
RAC = S[A, C] / SD[A] / SD[C]
TH = np.linspace(0, 2 * np.pi, 400)
EX, EY = np.cos(TH), RAC * np.cos(TH) + np.sqrt(1 - RAC ** 2) * np.sin(TH)      # feasible pairs lie inside this ellipse
TIP = (SD[A] + RAC * SD[C]) / FULL, (RAC * SD[A] + SD[C]) / FULL                 # correlations giving the largest contribution
NX, NY = np.meshgrid(np.linspace(-1.05, 1.05, 420), np.linspace(-1.05, 1.05, 420))
INSIDE = NX ** 2 - 2 * RAC * NX * NY + NY ** 2 - (1 - RAC ** 2)


def within_all(t):
    """INSIDE, but the third correlation must lie within +-t as well (its best value is used)."""
    b = np.clip(-(RINV[B, A] * NX + RINV[B, C] * NY) / RINV[B, B], -t, t)
    q = RINV[A, A] * NX ** 2 + RINV[B, B] * b ** 2 + RINV[C, C] * NY ** 2 + 2 * (RINV[A, B] * NX * b + RINV[A, C] * NX * NY + RINV[B, C] * b * NY)
    return q - 1



def ellipse(p, cx, cy, R, t=1., a=1., gold=.45):
    """Feasible (rho_A, rho_C). Gold: the pairs allowed when every correlation lies within +-t."""
    X, Y_ = cx + NX * R, cy + NY * R
    p.line([cx - R - 14, cx + R + 14], [cy, cy], LINE, 2, a); p.line([cx, cx], [cy - R - 14, cy + R + 14], LINE, 2, a)
    p.pieces(cx + R + 20, cy, [m(RA, SOFT)], 32, a=a); p.pieces(cx, cy + R + 32, [m(RC, SOFT)], 32, "center", a=a)
    for v in (-1, 1): p.text(cx + v * R, cy - 20, num(v, 0), 20, SOFT, "center", a=a); p.text(cx - 10, cy + v * R, num(v, 0), 20, SOFT, "right", a=a)
    if gold and a and t > .004:
        f = np.maximum(within_all(t), 3 * (np.maximum(abs(NX), abs(NY)) - t))
        p.ax.contourf(X, Y_, f, [-99, 0], colors=[GOLD], alpha=gold * a, zorder=3); p.ax.contour(X, Y_, f, [0], colors=[GOLD], linewidths=3, alpha=a, zorder=5)
    p.line(cx + EX * R, cy + EY * R, SOFT, 2.5, a, z=4)


class Chart:
    """Covariance against sigma: every feasible value lies between the two curves."""
    def __init__(s, p, x0=480, x1=1075, y0=205, y1=455, sm=1.6, rel=REL): s.p, s.X0, s.X1, s.Y0, s.Y1, s.SM, s.rel = p, x0, x1, y0, y1, sm, rel
    def x(s, v): return s.X0 + np.asarray(v) / s.SM * (s.X1 - s.X0)
    def y(s, v): return s.Y0 + (np.clip(v, V0, V1) - V0) / (V1 - V0) * (s.Y1 - s.Y0)
    def axes(s, a=1.):
        p = s.p
        p.line([s.X0, s.X0], [s.Y0, s.Y1], LINE, 2, a); p.line([s.X0, s.X1], [s.y(0)] * 2, INK, 2, .9 * a, (0, (4, 4)), z=4); p.line([s.X0, s.X1], [s.Y0] * 2, LINE, 2, a)
        for v in (0, 1, 2): p.text(s.X0 - 12, s.y(v), num(v, 0), 21, INK if v == 0 else SOFT, "right", "bold" if v == 0 else "normal", a)
        p.pieces(s.X0 - 16, s.Y1 + 4, [m(SG, SOFT)], 30, "right", a=a)
        for v in (0, .5, 1, 1.5): p.line([s.x(v)] * 2, [s.Y0 - 7, s.Y0], LINE, 2, a); p.text(s.x(v), s.Y0 - 23, f"{v:.1f}" if v else "0", 20, SOFT, "center", a=a)
        p.pieces(s.X1 + 14, s.Y0, [m(ST, SOFT)], 34, a=a)
    def band(s, g, a, b, c=MINT, alpha=.16, edge=True, ls="-", ea=1., z=2):
        v = np.linspace(a, b, 400)
        if alpha: s.p.ax.fill_between(s.x(v), s.y(lower(v, g, s.rel)), s.y(upper(v, g, s.rel)), color=c, alpha=alpha, lw=0, zorder=z)
        if edge:
            for f in (upper, lower): u = v[f(v, g, s.rel) <= V1]; s.p.line(s.x(u), s.y(f(u, g, s.rel)), MINT, 3, ea, ls, z=z + 1)
    def ends(s, g, lo, hi, a=1.):
        for v in {lo, hi}: s.p.line([s.x(v)] * 2, [s.y(lower(v, g, s.rel)), s.y(upper(v, g, s.rel))], GOLD, 4, a, z=5)
    def bar(s, lo, hi, a=1.):
        s.p.line(s.x([lo, hi]), [s.Y0] * 2, GOLD, 8, a, z=6, solid_capstyle="butt")
        for v in (lo, hi): s.p.dot(s.x(v), s.Y0, GOLD, 13, a)
    def names(s, g, a=1.):
        e = (-FULL + np.sqrt(FULL ** 2 - 4 * (s.rel - V1))) / 2
        s.p.text(s.x(e) - 40, s.y(V1 - .2), "largest", 22, MINT, "right", a=a); s.p.text(s.x(s.SM) + 8, s.y(lower(s.SM, g, s.rel)), "smallest", 22, MINT, a=a)


CALLS = {"nothing": "prism(counts)", "sigma": f"prism(counts, sigma_L = {LO}, sigma_U = {HI})",
         "both": f"prism(counts, sigma_L = {LO}, sigma_U = {HI}, rho_L = -{T}, rho_U = {T})", "measured": "prism(counts, scale = log_total)"}


def call(p, k, a=1.):
    p.rect(60, 535, 1080, 46, "#071C29", a); p.code(84, 558, CALLS[k], 23, INK, a)


def verdict(k): lo, hi = CI[k]; return ("Positive", POS) if lo > 0 else ("Negative", NEG) if hi < 0 else ("Not settled", ZERO)


def answer(p, k, a=1.):
    p.text(60, 108, "95% interval", 24, INK, w="semibold", a=a); p.text(60, 78, "from prism", 22, SOFT, a=a)
    numberline(p, 92, *CI[k], a, 250, 900)
    s, c = verdict(k); p.text(985, 108, "Sign of A and C", 21, SOFT, a=a); p.text(985, 76, s, 27, c, w="bold", a=a)


def panels(p, k, g, lo, hi, tt, free, rho, sig, ans=1., tc=1., names=1.):
    p.pieces(215, 497, [m(RA, GOLD), (" and ", SOFT), m(RC, GOLD), (":  ", SOFT), (rho, GOLD)], 23, "center", "semibold")
    p.pieces(790, 497, [m(ST, GOLD), (":  ", SOFT), (sig, GOLD)], 23, "center", "semibold")
    ellipse(p, 215, 318, 118, tt)
    c = Chart(p); c.axes()
    if tt < 1: c.band(FULL, 0, 1.6, alpha=0, ls=(0, (2, 3)), ea=.4, z=1)
    c.band(g, 0, 1.6); c.band(g, lo, hi, GOLD, .5, edge=False, z=3)
    if not free: c.ends(g, lo, hi)
    c.bar(lo, hi); c.names(g, names); call(p, k, tc); answer(p, k, ans)


def tell_nothing(p, t):
    p.caption(t, [(0, "Start by telling prism nothing about the total", "One line of code. prism needs only a table of counts."),
                  (5, "The shares alone limit the correlations", r"Only pairs of $\rho_A$ and $\rho_C$ inside the ellipse fit the shares of A and C."),
                  (11, r"For each $\sigma$, the covariance has a range", "The two dots on the ellipse give its largest and smallest value."),
                  (19, "With no limits, almost anything is possible", "The interval has a lower end but no upper limit. Zero is inside, so the sign is not settled.")])
    if t < 5:
        p.rect(60, 535, 1080, 46, "#071C29"); p.code(84, 558, CALLS["nothing"], 23)
        x = (330, 460, 590, 720, 850, 980); cols = (0, 1, 2, 3, 4)
        for c, xx in zip(cols, x[:5]): p.text(xx, 440, f"Sample {c + 1}", 22, SOFT, "center")
        p.text(x[5], 440, "\u2026 100", 22, SOFT, "center")
        for r, d in enumerate("ABC"):
            y = 375 - 72 * r; p.rect(110, y - 30, 980, 60, MINT, .09); p.text(135, y, f"Species {d}", 24, MINT, w="bold")
            for c, xx in zip(cols, x[:5]): p.text(xx, y, f"{Y[r, c]:,.0f}", 25, INK, "center")
            p.text(x[5], y, "\u2026", 25, SOFT, "center")
        p.text(600, 140, "Species in rows, samples in columns, whole-number counts.", 24, SOFT, "center"); return
    if t < 19:
        call(p, "nothing")
        ellipse(p, 215, 318, 118, a=1)
        if t < 11:
            for k, s in enumerate(("Why an ellipse?", "The shares of A and C tend to move in opposite", "directions, so a total cannot rise in step with", "both. Pairs outside the ellipse are impossible.")): p.text(480, 400 - 42 * k, s, 26, INK if k == 0 else SOFT, w="bold" if k == 0 else "normal", a=on(t, 5.8))
            return
        for q in (1, -1): p.dot(215 + q * TIP[0] * 118, 318 + q * TIP[1] * 118, INK, 14, z=8)
        c = Chart(p); c.axes(on(t, 11)); s = key(t, (12, .001), (17, 1.6)); c.band(FULL, 0, s)
        p.line([c.x(s)] * 2, [c.y(lower(s, FULL)), c.y(upper(s, FULL))], GOLD, 5, z=5)
        for v in (upper(s, FULL), lower(s, FULL)):
            if v <= V1: p.dot(c.x(s), c.y(v), INK, 12, z=8)
        p.pieces(790, 497, [m(ST, GOLD), (f" = {s:.2f}", GOLD)], 27, "center", "bold", on(t, 11)); c.names(FULL, on(t, 17))
        p.text(600, 100, "Everything between the two curves is possible too.", 24, SOFT, "center", a=on(t, 17)); return
    panels(p, "nothing", FULL, 0, 1.6, 1., True, "any that fit", "any value", on(t, 20))


def tell_sigma(p, t):
    p.caption(t, [(0, r"Tell prism how much the totals vary", rf"Suppose earlier studies suggest that $\sigma$ lies between {LO} and {HI}."),
                  (7, "Now the interval has two ends", f"It runs from {num(CI['sigma'][0], 2)} to {num(CI['sigma'][1], 2)}. Zero is still inside, so the sign is still not settled.")])
    lo, hi = key(t, (1.8, 0), (5, LO)), key(t, (1.8, 1.6), (5, HI))
    panels(p, "sigma", FULL, lo, hi, 1., t < 1.8, "any that fit", f"{LO} to {HI}" if t >= 5 else "any value" if t < 1.8 else "\u2026", on(t, 7.2), on(t, .4))


def tell_both(p, t):
    p.caption(t, [(0, r"Also tell it how shares move with the total", rf"Suppose no species' share is strongly tied to the total: every $\rho$ lies within $\pm${T}."),
                  (7, "The sign is settled", f"The whole interval is above zero, so A and C rise and fall together."),
                  (13, "Why is the interval a little wider than the gold?", "The gold area uses the shares as estimated. The interval also allows for sampling error.")])
    tt = key(t, (1.8, 1), (5, T)); g = FULL if tt >= 1 else reach(A, C, tt)[0]
    panels(p, "both", g, LO, HI, tt, False, "any that fit" if tt >= 1 else f"within \u00b1{tt:.2f}", f"{LO} to {HI}", on(t, 7.2), on(t, .4))


def tell_measured(p, t):
    p.caption(t, [(0, "Best of all, measure the totals", "Flow cytometry, qPCR or spike-ins can give one total per sample. Pass in their logs."),
                  (6.5, "Then the range becomes a point", rf"The data now estimate $\sigma$, $\rho_A$ and $\rho_C$, so the gold area shrinks to one value."),
                  (12.5, "What is left is sampling error", f"The interval runs from {num(CI['measured'][0], 2)} to {num(CI['measured'][1], 2)}. It would keep shrinking with more samples.")])
    a = on(t, 7); call(p, "measured", on(t, .4))
    if t < 6.5:
        k = 12; w = np.exp(LT[:k]) / 1e9; b = on(t, 1)
        for n in range(k): h = 230 * w[n] / w.max(); p.rect(170 + 74 * n, 170, 50, max(h, 2), GOLD, b); p.text(195 + 74 * n, 170 + h + 17, f"{w[n]:.0f}", 21, GOLD, "center", "semibold", b); p.text(195 + 74 * n, 150, str(n + 1), 20, SOFT, "center", a=b)
        p.line([160, 1050], [170, 170], LINE, 2, b); p.text(600, 105, "Total cells in the first 12 samples, billions", 23, SOFT, "center", a=b); return
    p.pieces(215, 497, [m(RA, GOLD), (f" = {num(RHO_HAT[A], 2)},  ", GOLD), m(RC, GOLD), (f" = {num(RHO_HAT[C], 2)}", GOLD)], 23, "center", "semibold", a)
    p.pieces(790, 497, [m(ST, GOLD), (f" = {SIG_HAT:.2f}", GOLD)], 25, "center", "semibold", a)
    ellipse(p, 215, 318, 118, gold=0); p.dot(215 + RHO_HAT[A] * 118, 318 + RHO_HAT[C] * 118, GOLD, 17, a)
    c = Chart(p); c.axes(); c.band(FULL, 0, 1.6, alpha=.08, ea=.45)
    p.line([c.x(SIG_HAT)] * 2, [c.Y0, c.y(COUNTS)], GOLD, 2.5, a, (0, (3, 3))); p.dot(c.x(SIG_HAT), c.y(COUNTS), GOLD, 19, a); p.dot(c.x(SIG_HAT), c.Y0, GOLD, 13, a)
    p.text(c.x(SIG_HAT) - 18, c.y(COUNTS) + 14, num(COUNTS, 2), 27, GOLD, "right", "bold", a)
    answer(p, "measured", on(t, 12.5))


def tell_table(p, t):
    p.caption(t, [(0, "The more you tell prism, the shorter the interval", "The counts are the same in every row. Only the information about the total changes."),
                  (8, "The true covariance is inside every interval", f"We simulated the study, so we know the population value: {num(TRUE, 2)}, marked with a diamond.")])
    x0, x1 = 600, 880
    p.text(60, 540, "What you tell prism", 22, SOFT); p.text((x0 + x1) / 2, 540, "95% interval, A and C", 22, SOFT, "center"); p.text(1140, 540, "Sign", 22, SOFT, "right")
    rows = (("nothing", "Nothing", "counts only"), ("sigma", r"Limits on $\sigma$", f"{LO} to {HI}"), ("both", r"Limits on $\sigma$ and $\rho$", f"{LO} to {HI}, within \u00b1{T}"), ("measured", "Measured totals", "scale = log_total"))
    for k, (key_, one, two) in enumerate(rows):
        y = 460 - 104 * k; a = on(t, .3 + 1.2 * k); l, u = CI[key_]; s, c = verdict(key_)
        p.rect(40, y - 45, 1120, 90, c if l > 0 else INK, (.15 if l > 0 else .05) * a)
        p.text(60, y + 15, one, 26, INK, w="semibold", a=a); p.text(60, y - 18, two, 21, SOFT, a=a)
        p.text(586, y, num(l, 2), 25, NEG if l < 0 else POS, "right", "bold", a)
        f = numberline(p, y, l, u, a, x0, x1, labels=False, tick=False)
        if np.isinf(u): p.dot(x1 + 5, y, POS, 20, a, ">", edge="none"); p.text(x1 + 22, y, "no limit", 21, POS, w="bold", a=a)
        else: p.text(x1 + 15, y, num(u, 2), 25, POS, w="bold", a=a)
        p.dot(f(TRUE), y, INK, 16, on(t, 8.3), "D", z=8)
        p.text(1140, y, s, 24, c, "right", "bold", a)


# ============================================================ GIF 3: how prism works
HOW = ["Resample", "Shares", "The range", "Repeat", "Read the result"]


def how_resample(p, t):
    times = np.bincount(PICKED, minlength=101)[1:]
    p.caption(t, [(0, "Another 100 samples would give other numbers", "To see how much the answer could move, prism redraws the study many times."),
                  (5.5, "Draw 100 samples, putting each one back", "Some samples are picked twice or more, and some are left out."),
                  (13.5, "Everything about a sample stays together", "If you measured totals, each total travels with its own counts.")])
    upto = int(round(key(t, (6.2, 0), (12, 100)))) if t >= 6.2 else 0
    now = np.bincount(PICKED[:upto], minlength=101)[1:]
    done = t >= 13
    for i in range(100):
        x, y = 175 + 58 * (i % 10), 500 - 42 * (i // 10); n = now[i]
        shade = .28 if n == 0 and upto else .55 if n == 0 else 1
        p.rect(x, y, 50, 34, MINT if n or not upto else LINE, (.34 + .22 * min(n, 3)) if n else shade)
        if n: p.text(x + 25, y + 17, f"\u00d7{n}" if n > 1 else "1", 20, BG if n > 1 else INK, "center", "bold", z=6)
    p.text(460, 82, "One square per sample", 22, SOFT, "center")
    a = on(t, 5.8)
    p.text(960, 440, f"{upto}", 70, INK, "center", "bold", a); p.text(960, 380, "samples drawn", 24, SOFT, "center", a=a)
    a = on(t, 12.2)
    p.text(960, 270, f"{(times == 0).sum()} left out", 27, SOFT, "center", "semibold", a); p.text(960, 230, f"{(times == 1).sum()} picked once", 27, INK, "center", "semibold", a); p.text(960, 190, f"{(times > 1).sum()} picked more than once", 27, MINT, "center", "semibold", a)


def how_shares(p, t):
    p.caption(t, [(0, "Counts only estimate the shares", "Sequencing reads a small part of each sample, so the true shares are a little uncertain."),
                  (6.5, "So prism draws the shares too", "It uses a Dirichlet distribution built from the counts. Here are the first four samples drawn."),
                  (14, "Then it measures the log shares", "These are the mint values from the model, for this one redraw.")])
    if t < 14:
        a = on(t, 6.8)
        p.pieces(600, 520, [m(r"(P_A,\,P_B,\,P_C)", MINT), m(r"\;\sim\;\mathrm{Dirichlet}("), ("counts", INK), m(r"\;+\;0.5\,)")], 38, "center", a=a)
        p.text(390, 440, "Reads", 24, SOFT, "center"); p.text(870, 440, "Shares in this redraw", 24, MINT, "center", a=a)
        X = (260, 390, 520)
        for d, x in zip("ABC", X): p.text(x, 400, d, 22, SOFT, "center", "bold"); p.text(x + 480, 400, d, 22, MINT, "center", "bold", a)
        for r in range(4):
            y = 345 - 66 * r; p.rect(100, y - 28, 1000, 56, MINT, .07); p.text(125, y, str(PICKED[r]), 23, SOFT)
            for k, (d, x) in enumerate(zip("ABC", X)):
                p.text(x, y, f"{int(FIRST[r]['reads.' + d]):,}", 26, INK, "center"); p.text(x + 480, y, f"{P1[k, r]:.3f}", 26, MINT, "center", "semibold", on(t, 7.4 + .7 * r))
            p.text(630, y, "\u2192", 28, SOFT, "center", a=on(t, 7.2 + .7 * r))
        p.text(125, 400, "Sample", 22, SOFT); p.text(600, 80, "With fewer reads, the shares would move more from redraw to redraw.", 23, SOFT, "center", a=on(t, 10.4)); return
    s1 = np.sqrt(np.diag(S1)); full_equation(p, 500, size=44, glow=("rel", "sA", "sC"))
    for x, s, v, u in ((250, SR, num(S1[A, C]), "covariance of log shares"), (600, SA, f"{s1[A]:.3f}", "SD of the log share of A"), (950, SC, f"{s1[C]:.3f}", "SD of the log share of C")):
        a = on(t, 14.8 + (x - 250) / 350 * .9); p.pieces(x, 340, [m(s, MINT)], 44, "center", a=a); p.text(x, 260, v, 46, MINT, "center", "bold", a); p.text(x, 200, u, 23, SOFT, "center", a=a)


def how_range(p, t):
    lo, hi = DRAWS[0, 1:]; g = G1
    p.caption(t, [(0, "Find the smallest and largest covariance", rf"Search every $\sigma$ from {LO} to {HI} and every feasible $\rho$ within $\pm${T}."),
                  (8, "One redraw gives one range", f"With these shares, the covariance can be anything from {num(lo, 2)} to {num(hi, 2)}.")])
    c = Chart(p, 200, 960, 170, 505, rel=S1[A, C]); c.axes(); c.band(g, 0, 1.6)
    s = key(t, (1.2, LO), (6.4, HI)); a = on(t, .8)
    c.band(g, LO, max(s, LO + 1e-3), GOLD, .5 * a, edge=False, z=3); c.bar(LO, HI, a); c.names(g)
    p.line([c.x(s)] * 2, [c.y(lower(s, g, c.rel)), c.y(upper(s, g, c.rel))], GOLD, 4, a, z=5)
    b = on(t, 8)
    for v, x in ((lo, LO), (hi, HI)):
        p.dot(c.x(x), c.y(v), INK, 15, b, z=8); p.line([c.x(x), 1020], [c.y(v)] * 2, POS, 2, b, (0, (3, 3)), z=4);
    p.line([1040] * 2, [c.y(lo), c.y(hi)], POS, 12, b, solid_capstyle="butt")
    p.text(1062, c.y(lo), num(lo, 2), 28, POS, w="bold", a=b); p.text(1062, c.y(hi), num(hi, 2), 28, POS, w="bold", a=b)
    p.text(600, 80, "prism solves this exactly, for every pair of species.", 24, SOFT, "center", a=on(t, 9.6))


def how_repeat(p, t):
    l, u = CI["both"]
    p.caption(t, [(0, "Do it again, and again", "Every redraw gives a slightly different range."),
                  (10, "Take the outer ends", "Cut off the lowest 2.5% of the lower ends and the highest 2.5% of the upper ends."),
                  (16.5, "That is the 95% interval", f"For A and C, it runs from {num(l, 2)} to {num(u, 2)}.")])
    n = int(round(np.exp(key(t, (.6, 0), (3.5, np.log(12)), (9, np.log(2000)))))); X0, X1 = 120, 1080
    f = lambda v: X0 + (np.asarray(v) + .15) / 2.1 * (X1 - X0)
    show = min(n, 60); y0, y1 = 300, 545
    for i in range(show):
        y = y1 - (i + .5) * (y1 - y0) / (60 if n > 12 else 60); p.line(f(DRAWS[i, 1:]), [y, y], POS if DRAWS[i, 1] > 0 else NEG, 2.6, .75, z=3)
    p.line([f(0)] * 2, [130, 555], INK, 2, .9, (0, (4, 4)), z=4); p.text(f(0), 100, "0", 24, INK, "center", "bold")
    p.text(1140, 572, f"{n:,} redraw{'s' if n > 1 else ''}", 26, INK, "right", "bold")
    if n > 60: p.text(60, 572, "first 60 shown as lines", 21, SOFT)
    base = 150
    bins = np.linspace(-.15, 1.95, 106)
    for col in (1, 2):
        h, _ = np.histogram(DRAWS[:n, col], bins); q = l if col == 1 else u; ref = np.histogram(DRAWS[:, col], bins)[0].max()
        for k, v in enumerate(h):
            if v:
                mid = (bins[k] + bins[k + 1]) / 2; out = t >= 10.6 and (mid < q if col == 1 else mid > q)
                p.rect(f(bins[k]) + .5, base, f(bins[k + 1]) - f(bins[k]) - 1, 118 * v / ref, LINE if out else MINT, .9)
    p.line([X0, X1], [base, base], LINE, 2)
    b = 1 - on(t, 10.2)
    p.text(f(np.median(DRAWS[:, 1])), 122, "lower ends", 22, MINT, "center", a=b); p.text(f(np.median(DRAWS[:, 2])), 122, "upper ends", 22, MINT, "center", a=b)
    a = on(t, 11)
    for q in (l, u): p.line([f(q)] * 2, [130, 290], GOLD, 3.5, a, z=6)
    a = on(t, 16.8); p.line(f([l, u]), [base - 42] * 2, POS, 13, a, z=6, solid_capstyle="butt")
    p.text(f(l) + 14, 72, num(l, 2), 30, POS, "center", "bold", a); p.text(f(u), 72, num(u, 2), 30, POS, "center", "bold", a); p.text((f(l) + f(u)) / 2, 72, "95% interval", 24, INK, "center", "semibold", a)


def how_read(p, t):
    p.caption(t, [(0, "Every pair of species gets one row", "One call runs everything, and one line shows the table."),
                  (6, "First look at covers_zero", "FALSE means the whole interval is on one side of zero, so the sign is settled."),
                  (12, "Then check how often the redraws agree", "The fraction of redraws whose whole range was above zero, then the q-value."),
                  (18.5, "What you can now say", "A and C rise and fall together, for every total within the limits you gave.")])
    p.rect(60, 505, 1080, 76, "#071C29"); p.code(84, 561, "fit <- " + CALLS["both"], 21); p.code(84, 526, "fit$pairwise", 21)
    cols = ((95, "pair", 0, "left"), (300, "ci_lower", 0, "center"), (460, "ci_upper", 0, "center"), (650, "covers_zero", 6, "center"), (880, "positive", 12, "center"), (1070, "q_value", 12, "center"))
    live = 0 if t < 6 else 6 if t < 12 else 12 if t < 18.5 else -1
    for x, name, s, ha in cols: p.code(x, 455, name, 21, GOLD if s == live and s else SOFT, on(t, s if s else .3), ha)
    for r, pair in enumerate(("AB", "AC", "BC")):
        y = 390 - 78 * r; R = RES["both", pair]; a = on(t, .5 + .5 * r); hl = pair == "AC" and t >= 18.5
        p.rect(60, y - 34, 1080, 68, POS if hl else INK, .22 if hl else .06 * a)
        p.text(95, y, f"{pair[0]} and {pair[1]}", 26, INK, w="bold", a=a)
        p.text(300, y, num(float(R["ci_lower"]), 2), 27, POS, "center", "bold", a); p.text(460, y, num(float(R["ci_upper"]), 2), 27, POS, "center", "bold", a)
        p.text(650, y, R["covers_zero"], 26, INK, "center", "semibold", on(t, 6.3)); p.text(880, y, f"{100 * float(R['bootstrap_positive_frequency']):.2f}%".replace("100.00", "100"), 26, INK, "center", "semibold", on(t, 12.3)); p.text(1070, y, f"{float(R['q_value']):.4f}", 26, INK, "center", "semibold", on(t, 12.3))
    p.text(600, 140, "The conclusion is as good as the limits. If they are wrong, it can be wrong too.", 24, GOLD, "center", "semibold", on(t, 20))
    p.text(600, 95, "The column shown as positive is bootstrap_positive_frequency.", 21, SOFT, "center", a=on(t, 12.6) * (1 - on(t, 18.5)))


def reach_for(S_, t):
    """reach() for another covariance matrix of the log shares."""
    global SD, RINV
    keep = SD, RINV; d = np.sqrt(np.diag(S_)); SD, RINV = d, np.linalg.inv(S_ / np.outer(d, d)); out = reach(A, C, t)[0]; SD, RINV = keep
    return out


G1 = reach_for(S1, T)
# the first redraw, recomputed here, has to agree with what prism returned
assert abs(lower(np.clip(G1 / 2, LO, HI), G1, S1[A, C]) - DRAWS[0, 1]) < 1e-5 and abs(upper(HI, G1, S1[A, C]) - DRAWS[0, 2]) < 1e-5

# file name: parts, scenes (function, part, seconds), scene whose last frame is the still
GIFS = {"1_why_prism": (WHY, [(why_question, 0, 14), (why_flip, 1, 20), (why_statement, 1, 8.5), (why_model, 2, 26), (why_known, 3, 18), (why_job, 3, 11)], 1),
        "2_what_to_tell_prism": (TELL, [(tell_nothing, 0, 26), (tell_sigma, 1, 13.5), (tell_both, 2, 19), (tell_measured, 3, 19), (tell_table, 4, 17)], 4),
        "3_how_prism_works": (HOW, [(how_resample, 0, 18), (how_shares, 1, 20), (how_range, 2, 14), (how_repeat, 3, 22), (how_read, 4, 27)], 3)}


def render(job):
    """Distinct frames of one scene and how long each stays on screen."""
    name, k = job; parts, story, _ = GIFS[name]; draw, part, end = story[k]; p = Page(parts, part); frames, ms, last = [], [], None
    for n in range(int(round(end * 1000 / STEP_MS))):
        p.new(); draw(p, n * STEP_MS / 1000); im = p.image(); h = hashlib.md5(im.tobytes()).digest()
        if h == last: ms[-1] += STEP_MS
        else: frames.append(im); ms.append(STEP_MS); last = h
    plt.close(p.fig)
    return frames, ms


def palette(frames):
    pick = [f.resize((600, 375)) for f in frames[:: max(1, len(frames) // 60)]]
    sheet = Image.new("RGB", (600, 375 * len(pick)))
    for i, f in enumerate(pick): sheet.paste(f, (0, 375 * i))
    pal = sheet.quantize(160, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    # keep the colours that carry meaning exact, with steps towards the background for smooth edges
    rgb = lambda h: np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)])
    fixed = [rgb(BG) + (rgb(c) - rgb(BG)) * k / 4 for c in (POS, NEG, MINT, GOLD, INK, SOFT, ZERO) for k in (1, 2, 3, 4)] + [rgb(BG)]
    pal.putpalette(pal.getpalette()[:480] + [int(round(v)) for c in fixed for v in c])
    return pal


if __name__ == "__main__":
    only = sys.argv[2:] or list(GIFS)
    for name in only:
        parts_, story, still = GIFS[name]
        with Pool() as pool: parts = pool.map(render, [(name, k) for k in range(len(story))], chunksize=1)
        frames = [f for fs, _ in parts for f in fs]; ms = [d for _, ds in parts for d in ds]
        parts[still][0][-1].save(HERE / f"{name}_still.png", optimize=True)
        pal = palette(frames); q = [f.quantize(palette=pal, dither=Image.Dither.NONE) for f in frames]
        q[0].save(HERE / f"{name}.gif", save_all=True, append_images=q[1:], duration=ms, loop=0, optimize=False, disposal=1)
        print(f"{name}: {len(frames)} distinct frames, {sum(ms) / 1000:.0f} s, {(HERE / f'{name}.gif').stat().st_size / 1e6:.2f} MB")

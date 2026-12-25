# Draws figures/plane.png, figures/parameters.png, figures/matching.png and intro/figures/strip.png.
# Floating-point illustration only, no part of the proof. Inputs: code/expected/check_strip.log and
# code/check_strip_mpmath.py. Needs matplotlib, numpy, scipy, mpmath and the Latin Modern fonts.
import os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "code"))
from mpmath import mp, mpf
import check_strip_mpmath as cs
for f in ("lmroman10-regular.otf", "lmroman10-bold.otf", "lmroman10-italic.otf"):
    p = os.path.join("/usr/share/texmf/fonts/opentype/public/lm", f)
    if os.path.exists(p): font_manager.fontManager.addfont(p)
plt.rcParams.update({"font.family": ["Latin Modern Roman", "serif"], "mathtext.fontset": "cm", "font.size": 10,
                     "axes.linewidth": 0.8, "savefig.dpi": 300, "axes.unicode_minus": True})
BLUE, RED, GREY = "#1f4e79", "#a02020", "#555555"
mp.dps = 30

def modes():
    out = {1: [], -1: []}
    for line in open(os.path.join(ROOT, "code", "expected", "check_strip.log")):
        m = re.match(r"a=(\S+) c=(\S+) l=(\d+) s=([+-]1) omega/kappa_- = \((\S+) ([+-]) (\S+)j\)", line)
        if m: out[int(m[4])].append((float(m[5]), float(m[6]+m[7])))
    return {s: np.array(v[:len(v)//3]) for s, v in out.items()}          # first sample point

def plane(path, simple):
    M = modes(); fig, ax = plt.subplots(figsize=(6.2, 3.2)); X = 78
    ax.add_patch(Rectangle((-X, -.6), 2*X, .6, color=BLUE, alpha=.22, lw=0))
    ax.axhline(0, color="k", lw=.8); ax.axhline(-.5, color=RED, lw=1.1, ls="--")
    for s, mk, col, lab in ((1, "x", BLUE, r"family $q_1$"), (-1, "+", RED, r"family $q_2$")):
        z = M[s]; z = np.vstack([z, z*[-1, 1]])
        ax.plot(z[:, 0], z[:, 1], mk, color="k" if simple else col, ms=5.5, mew=1.2, label=None if simple else lab)
    ax.text(0, -.27, "no mode here (proved)" if simple else r"certified: no mode for any $\ell\geq2$", ha="center", va="center")
    ax.text(X-1, -.72, "dashed: one half" if simple else r"dashed: $\mathrm{Im}\,\omega=-\frac{1}{2}\kappa_-$", ha="right", va="top", color=RED)
    ax.set_xlim(-X, X); ax.set_ylim(-3, .2)
    if simple: ax.set_xlabel("pitch"); ax.set_ylabel("fading rate (downwards)")
    else:
        ax.set_xlabel(r"$\mathrm{Re}\,\omega/\kappa_-$"); ax.set_ylabel(r"$\mathrm{Im}\,\omega/\kappa_-$"); ax.legend(loc="lower right", bbox_to_anchor=(1, .3), frameon=False)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)

def qm(a, c):
    S = 1+a+c; e = a+c+a*c; L = 1/(S*S-e); M = L*(e*S-a*c)/2
    return np.sqrt(L*a*c*S)/M, 3*L*M*M

def parameters(path):
    fig, ax = plt.subplots(figsize=(6.2, 3.5)); c = 1+np.logspace(-4, 4, 800); a = np.linspace(1e-6, 1, 400)
    e = qm(1.0, c); n = qm(a, 1.0)
    x = np.concatenate([[0], n[0], e[0], [0]]); y = np.concatenate([[1/9], n[1], e[1], [0]])
    ax.fill(x, y, color=GREY, alpha=.13, lw=0)
    ax.plot(e[0], e[1], color="k", lw=1); ax.plot(n[0], n[1], color="k", lw=1, ls="--")
    A = qm(.95, 2.); B = qm(.3, 9.5)
    ax.plot(*A, "s", color=BLUE, ms=6); ax.annotate(r"box $A$: no mode, $\beta_0=3/5$", A, xytext=(-42, 14), textcoords="offset points", ha="right", va="center", color=BLUE, arrowprops=dict(arrowstyle="-", color=BLUE, lw=.7))
    ax.plot(*B, "o", color=RED, ms=6); ax.annotate(r"boxes $B\supset C$: modes, $\beta<0.08$", B, xytext=(-14, 10), textcoords="offset points", ha="right", va="center", color=RED)
    ax.text(.13, .05, "three horizons"); ax.text(.42, .143, r"$r_+=r_c$", ha="center"); ax.annotate(r"$r_-=r_+$", qm(1., 5.), xytext=(8, -4), textcoords="offset points")
    ax.set_xlim(0, 1.2); ax.set_ylim(0, .235); ax.set_xlabel(r"$Q/M$"); ax.set_ylabel(r"$\Lambda M^2$")
    fig.tight_layout(); fig.savefig(path); plt.close(fig)

def matching(path):
    fig, ax = plt.subplots(figsize=(6.2, 3.1)); b = np.linspace(.0705, .0785, 17)
    for s, col, ls in ((1, BLUE, "-"), (-1, RED, "--")):
        P = cs.setup(mpf("0.3"), mpf("9.5"), 2, s); y = []
        for t in b: y.append(float(cs.W(P, -1j*mpf(t)*P["km"]).real))
        y = np.array(y); ax.plot(b, y/abs(y).max(), ls, color=col, label=r"$q_%d$" % (1 if s == 1 else 2))
    ax.axhline(0, color="k", lw=.8); ax.set_xlabel(r"$\beta$, with $\omega=-i\beta\kappa_-$"); ax.set_ylabel("Wronskian (scaled)"); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)

plane(os.path.join(HERE, "plane.png"), False)
plane(os.path.join(ROOT, "intro", "figures", "strip.png"), True)
parameters(os.path.join(HERE, "parameters.png"))
matching(os.path.join(HERE, "matching.png"))

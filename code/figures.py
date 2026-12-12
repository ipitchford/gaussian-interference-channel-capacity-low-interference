"""Figures for the revised manuscript (deterministic, no randomness).

Run: uv run --no-project --python 3.12 --with matplotlib --with numpy python3 -I figures.py OUTDIR
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1] if len(sys.argv) > 1 else "."
plt.rcParams.update({"font.size": 9, "font.family": "serif", "pdf.fonttype": 42,
                     "svg.hashsalt": "gic", "path.simplify": False})


def C(t):
    return 0.5 * np.log2(1 + t)


def curve(a, b, p, Q, n=2001):
    T = np.linspace(0, Q, n)
    r1 = C(p / (1 + a * T))
    r2 = C(T / (1 + b * p)) + C(a * (Q - T) / (1 + p + a * T))
    return r1, r2


fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.1))
# Panel (a): two-sided channel on the last row of Theorem 1
a = b = 1 / 750
p = Q = 150.0
r1, r2 = curve(a, b, p, Q)
s2, s1 = curve(b, a, Q, p)  # exchanged curve: coordinates reversed
ax = axes[0]
tin = (C(p / (1 + a * Q)), C(Q / (1 + b * p)))
ax.plot(r1, r2, color="#1f4e79", lw=1.6, label="Gaussian superposition curve (2)")
ax.plot(s1, s2, color="#c55a11", lw=1.6, label="exchanged curve")
ax.plot([C(p), tin[0]], [C(a * Q / (1 + p)), tin[1]], ls=":", color="0.4", lw=1,
        label="time sharing: corner to TIN point")
ax.plot([tin[0], C(b * p / (1 + Q))], [tin[1], C(Q)], ls=":", color="0.4", lw=1)
ax.plot([C(p), C(p)], [0, C(Q) + 0.002], color="0.75", lw=0.8)
ax.plot([0, C(p) + 0.002], [C(Q), C(Q)], color="0.75", lw=0.8)
ax.plot(*tin, "o", color="k", ms=3.5)
ax.set_xlim(0, 3.9)
ax.set_ylim(0, 3.9)
ax.set_xlabel("$R_1$ (bits per real use)")
ax.set_ylabel("$R_2$ (bits per real use)")
ax.set_title("(a) two-sided: $p=Q=150$, $aQ=bp=1/5$", fontsize=8.5)
ax.legend(fontsize=6.3, loc="lower left", frameon=False)
ins = ax.inset_axes([0.2, 0.36, 0.6, 0.42])
chord_r1 = C(p) + (tin[0] - C(p)) * (r2 - r2[0]) / (tin[1] - r2[0])
ins.plot(r2, 1000 * (r1 - chord_r1), color="#1f4e79", lw=1.4)
ins.set_xlabel("$R_2$ along curve (2)", fontsize=6)
ins.set_ylabel("gain over chord\n(millibits in $R_1$)", fontsize=6)
ins.tick_params(labelsize=5.5)
ins.set_title("boundary minus time sharing", fontsize=6.5)


# Panel (b): Z channel example of Theorem 2
a, b, p, Q = 0.2, 0.0, 800.0, 100.0
r1, r2 = curve(a, b, p, Q)
ax = axes[1]
ax.plot(r1, r2, color="#1f4e79", lw=1.6, label="capacity boundary (Theorem 2)")
ax.plot([r1[0], r1[-1]], [r2[0], r2[-1]], ls=":", color="0.4", lw=1, label="time sharing of the two corners")
ax.plot([C(p), C(p)], [0, r2[0]], color="#1f4e79", lw=1.6)
ax.plot([0, r1[-1]], [C(Q), C(Q)], color="#1f4e79", lw=1.6)
ax.plot([r1[0]], [r2[0]], "o", color="k", ms=3.5)
ax.plot([r1[-1]], [r2[-1]], "o", color="k", ms=3.5)
w0 = 1 + (1 - a) * (1 + p) / (a * p)
xs = np.array([r1[0] - 0.35, r1[0]])
ax.plot(xs, r2[0] + w0 * (r1[0] - xs), color="#c55a11", lw=1, ls="--",
        label="exact corner slope $-w(0)$ (Cor. 3)")
ax.annotate("Costa corner", (r1[0], r2[0]), xytext=(r1[0] - 0.95, r2[0] + 1.0), fontsize=7,
            arrowprops=dict(arrowstyle="-", lw=0.6))
ax.annotate("all-private point", (r1[-1], r2[-1]), xytext=(r1[-1] + 0.15, r2[-1] + 0.12), fontsize=7,
            arrowprops=dict(arrowstyle="-", lw=0.6))
ax.set_xlim(2.4, 5.0)
ax.set_ylim(0, 3.6)
ax.set_xlabel("$R_1$ (bits per real use)")
ax.set_ylabel("$R_2$ (bits per real use)")
ax.set_title("(b) Z channel: $a=1/5$, $p=800$, $Q=100$", fontsize=8.5)
ax.legend(fontsize=6.3, loc="lower left", frameon=False)
fig.tight_layout()
fig.savefig(f"{out}/fig_regions.pdf", metadata={"CreationDate": None, "ModDate": None})

# Figure 2: power thresholds for the symmetric sum face
g = np.logspace(np.log10(1 / 2000), np.log10(1 / 23), 400)
qs = (1 - g) / (g * (1 + g))
P0 = (1 - g ** 3) / (g ** 3 * (1 + g))
nec = qs + ((1 + g) * (1 - 5 * g) ** 2 - 2 * g * (1 - 5 * g)) / g ** 3
fig, ax = plt.subplots(figsize=(4.6, 3.0))
ax.loglog(g, P0 * g ** 3, color="#1f4e79", lw=1.6, label="sufficient: $P\\geq P_0$ (Theorem 4)")
ax.loglog(g, nec * g ** 3, color="#c55a11", lw=1.6, label="necessary bound (9) (Theorem 5)")
ax.fill_between(g, nec * g ** 3, P0 * g ** 3, color="0.88", label="undecided powers")
ax.set_xscale("log")
ax.set_yscale("linear")
ax.set_ylim(0.0, 1.1)
ax.axhline(1, color="0.5", lw=0.6, ls=":")
ax.set_xlabel("cross gain $g$")
ax.set_ylabel("threshold power $\\times g^3$")
ax.set_title("Power at which the symmetric sum bound (8) is first met", fontsize=8.5)
ax.legend(fontsize=7, loc="lower left", frameon=False)
fig.tight_layout()
fig.savefig(f"{out}/fig_threshold.pdf", metadata={"CreationDate": None, "ModDate": None})
print("figures written")

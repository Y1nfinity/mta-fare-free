"""Reproduce every number and figure in the Nugget 2 write-up.

Run from anywhere:  python model/reproduce.py   (or: cd model && python reproduce.py)
Writes results/numbers.txt, results/numbers.json and figures/*.pdf (and .png).
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)              # outputs always land in model/results and model/figures
sys.path.insert(0, HERE)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from model import Route

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
out, lines = {}, []
say = lambda s="": (print(s), lines.append(s))

# ---------- Table 1: the calibration at three values of lambda ----------
say("Table 1. Break-even boarding saving and related quantities")
say(f"{'lambda':>7} {'p*':>7} {'eta':>6} {'exact':>8} {'eta/2':>8} {'Prop1':>8} "
    f"{'Q_Opt':>7} {'need':>6} {'L':>8} {'kappa slack':>12}")
rows = []
for lam in [0.0, 0.10, 0.25]:
    r = Route(lam=lam)
    ps = r.p_star(); dP = r.dbar_P
    opt, zero = r.parts(ps, dP), r.parts(0.0, dP)
    eta = r.Omega * ps
    exact = r.breakeven_share()
    # Proposition 1 to first order, lambda term included, terms at Zero
    prop1 = eta / 2 + lam * ps * zero["rebound"] / (2 * zero["m"])
    L = r.S(ps, dP) - r.S(0.0, dP)
    # exact time-cost slack from Proposition 3
    slack = (eta - np.log(1 + (1 + lam) * eta)) / r.Omega
    QF = r.Q_eq(0.0, dP * (1 - exact))
    row = dict(lam=lam, p_star=ps, eta=eta, exact=exact, eta_half=eta / 2, prop1=prop1,
               Q_opt=opt["Q"], Q_zero=zero["Q"], Q_fast_breakeven=QF,
               ratio_at_breakeven=QF / opt["Q"], ratio_needed=1 + (1 + lam) * eta,
               L=L, kappa_slack=slack, kappa_opt=opt["kappa"])
    rows.append(row)
    say(f"{lam:7.2f} {ps:7.3f} {eta:6.3f} {exact:8.2%} {eta/2:8.2%} {prop1:8.2%} "
        f"{opt['Q']:7.2f} {1+(1+lam)*eta:6.3f} {L:8.3f} {slack:12.4f}")
out["table1"] = rows

# ---------- Quantities at Zero and Opt (lambda = 0) ----------
r = Route(); ps = r.p_star(); dP = r.dbar_P
zero, opt = r.parts(0.0, dP), r.parts(ps, dP)
exact = r.breakeven_share(); Delta = exact * dP
g = zero["Q"] * zero["Z_dbar"] / zero["rebound"]
T_first = g * Delta
T_exact = r.S(0.0, dP - Delta) - r.S(0.0, dP)
L_exact = r.S(ps, dP) - r.S(0.0, dP)
Sp_zero = zero["Q"] * 0 + abs(zero["D_p"]) * zero["m"]          # lambda = 0
L_triangle = 0.5 * ps * Sp_zero
say()
say("At lambda = 0:")
say(f"  p* = {ps:.3f};  m at Opt = {opt['m']:.3f} (Mohring: equals p*);  m at Zero = {zero['m']:.3f}")
say(f"  Q at Opt = {opt['Q']:.2f}, at Zero = {zero['Q']:.2f} riders/min;  rebound at Opt = {opt['rebound']:.3f}, at Zero = {zero['rebound']:.3f}")
say(f"  share of time boarding x: Opt {opt['x']:.3f}, Zero {zero['x']:.3f};  time cost per trip at Opt kappa = ${opt['kappa']:.2f}")
say(f"  value of one second of boarding per rider: Opt ${opt['Z_dbar']/60:.3f}, Zero ${zero['Z_dbar']/60:.3f}")
say(f"  Lemma 3 check at the exact break-even: g*Delta = {T_first:.3f} vs exact T = {T_exact:.3f} $/min")
say(f"  Lemma 4 check: triangle L = {L_triangle:.3f} vs exact L = {L_exact:.3f} $/min")
out["lambda0"] = dict(p_star=ps, m_opt=opt["m"], m_zero=zero["m"], Q_opt=opt["Q"], Q_zero=zero["Q"],
                      rebound_opt=opt["rebound"], rebound_zero=zero["rebound"], x_opt=opt["x"],
                      x_zero=zero["x"], kappa_opt=opt["kappa"], T_first=T_first, T_exact=T_exact,
                      L_triangle=L_triangle, L_exact=L_exact)

# ---------- eta/2 accuracy across demand sensitivities (lambda = 0) ----------
acc = []
for Om in np.linspace(0.04, 0.45, 18):
    rr = Route(Omega=Om)
    e = rr.Omega * rr.p_star()
    acc.append((e, rr.breakeven_share(), e / 2))
out["eta_accuracy"] = acc
say()
say("eta/2 vs exact (lambda = 0), selected points:")
for e, ex, half in acc[::4]:
    say(f"  eta = {e:.3f}: exact {ex:.2%}, eta/2 {half:.2%}, eta/2 overstates by {half/ex-1:+.1%}")

# ---------- Figures ----------
BLUE, ORANGE, PURPLE, INK, MUTED = "#2A6FDB", "#E07A1F", "#7B3FA0", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "font.family": "serif"})

def save(fig, name):
    fig.tight_layout()
    fig.savefig(f"figures/{name}.pdf"); fig.savefig(f"figures/{name}.png", dpi=200)
    plt.close(fig)

# Figure 1: welfare vs fare with ordinary boarding, and the jump at zero
r = Route(); ps = r.p_star(); dP = r.dbar_P; S0 = r.S(ps, dP)
P = np.linspace(0, 3.0, 121)
Sv = [r.S(p, dP) - S0 for p in P]
fig, ax = plt.subplots(figsize=(6.2, 3.6))
ax.plot(P, Sv, color=BLUE, lw=2)
ax.axhline(0, color=MUTED, lw=0.6, ls=":")
pts = [(0.05, "Fast (5%)"), (0.15, "Fast (15%)")]
for k, (d, lab) in enumerate(pts):
    y = r.S(0.0, dP * (1 - d)) - S0
    ax.plot([0], [y], "o", ms=8, color=ORANGE, mec="white", mew=2, zorder=5, alpha=1 if k else 0.55)
    ax.annotate(lab, (0, y), xytext=(10, 0), textcoords="offset points", va="center", color=INK, fontsize=9)
ax.plot([ps], [0], "o", ms=8, color=INK, mec="white", mew=2, zorder=5)
ax.annotate(f"Opt: $p^*$ = \\${ps:.2f}", (ps, 0), xytext=(0, 9), textcoords="offset points", ha="center", fontsize=9)
yz = r.S(0.0, dP) - S0
y15 = r.S(0.0, dP * 0.85) - S0
ax.annotate("Zero", (0, yz), xytext=(10, -4), textcoords="offset points", fontsize=9, color=INK)
# brackets: L = S(Opt) - S(Zero); T = S(Fast) - S(Zero) for the 15% case
ax.annotate("", xy=(0.6, yz), xytext=(0.6, 0), arrowprops=dict(arrowstyle="<->", color=MUTED, lw=1))
ax.annotate("$L$", (0.6, yz / 2), xytext=(5, 0), textcoords="offset points", va="center", fontsize=10, color=INK)
ax.plot([0, 0.6], [yz, yz], color=MUTED, lw=0.6, ls=":")
ax.annotate("", xy=(-0.04, y15), xytext=(-0.04, yz), arrowprops=dict(arrowstyle="<->", color=ORANGE, lw=1))
ax.annotate("$T$", (-0.04, (y15 + yz) / 2), xytext=(-12, 0), textcoords="offset points", va="center", fontsize=10, color=INK)
ax.set_xlabel("fare $p$ (\\$)")
ax.set_ylabel("welfare relative to Opt (\\$/min)")
ax.set_xlim(-0.2, 3.0)
save(fig, "fig1_welfare_jump")

# Figure 2: break-even saving vs lambda: exact, Proposition 1 (with lambda), eta/2
lams = np.linspace(0, 0.30, 13)
ex, p1, eh = [], [], []
for lam in lams:
    rr = Route(lam=lam); ps = rr.p_star(); z0 = rr.parts(0.0, rr.dbar_P); e = rr.Omega * ps
    ex.append(100 * rr.breakeven_share()); eh.append(100 * e / 2)
    p1.append(100 * (e / 2 + lam * ps * z0["rebound"] / (2 * z0["m"])))
out["fig2"] = dict(lam=list(lams), exact=ex, prop1=p1, eta_half=eh)
fig, ax = plt.subplots(figsize=(6.2, 3.6))
ax.plot(lams, ex, color=BLUE, lw=2)
ax.plot(lams, p1, color=PURPLE, lw=2, ls="--")
ax.plot(lams, eh, color=ORANGE, lw=2, ls=":")
for y, lab, c in [(ex[-1], "exact (Prop. 3)", BLUE), (p1[-1], "first order (Prop. 1)", PURPLE),
                  (eh[-1], r"$\eta/2$ (Prop. 2)", ORANGE)]:
    ax.annotate(lab, (lams[-1], y), xytext=(6, 0), textcoords="offset points", va="center", fontsize=9, color=INK)
ax.set_xlabel(r"excess cost of public funds $\lambda$")
ax.set_ylabel(r"break-even $\Delta^*/\bar\delta_P$ (%)")
ax.set_xlim(0, 0.42); ax.set_ylim(0, None)
save(fig, "fig2_threshold_lambda")

# Figure 3: eta/2 vs exact as demand sensitivity varies (lambda = 0)
e_, x_, h_ = zip(*acc)
fig, ax = plt.subplots(figsize=(6.2, 3.4))
ax.plot(e_, [100 * v for v in x_], color=BLUE, lw=2)
ax.plot(e_, [100 * v for v in h_], color=ORANGE, lw=2, ls=":")
ax.annotate("exact", (e_[-1], 100 * x_[-1]), xytext=(6, -2), textcoords="offset points", fontsize=9)
ax.annotate(r"$\eta/2$", (e_[-1], 100 * h_[-1]), xytext=(6, 2), textcoords="offset points", fontsize=9)
ax.set_xlabel(r"$\eta = \Omega p^*$")
ax.set_ylabel(r"break-even $\Delta^*/\bar\delta_P$ (%)")
ax.set_xlim(0, max(e_) * 1.15)
save(fig, "fig3_eta_accuracy")

with open("results/numbers.txt", "w") as f:
    f.write("\n".join(lines) + "\n")
with open("results/numbers.json", "w") as f:
    json.dump(out, f, indent=1, default=float)
print("\nWrote results/ and figures/.")

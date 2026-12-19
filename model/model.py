"""Fast vs. Free: the bus-route model behind Nugget 2 (break-even condition).

Lehe & Pandey (2025) bus route with a fare-dependent boarding time:
paid boarding takes dbar_P per rider, free boarding takes dbar_P - Delta.

Units: minutes, miles, dollars.  Ridership Q is riders per minute; welfare S is
dollars per minute of service.  Demand is exponential, f(z) = alpha * exp(-Omega z),
so consumer surplus is exactly Q / Omega.  The fleet B is held fixed; because the
fleet cost c*B is the same in every regime, it is dropped from S.
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

# Illustrative calibration (our assumptions, not NYC data)
DEFAULTS = dict(
    ubar=6.0,        # free-flow pace, min/mile
    R=6.0,           # route cycle length, miles
    B=10.0,          # buses
    ell=1.5,         # average trip length, miles
    beta=0.5,        # value of waiting time, $/min
    gamma=0.3,       # value of riding time, $/min
    Omega=0.15,      # cost sensitivity of demand, 1/$
    Q_ref=25.0,      # riders/min at the reference fare ...
    p_ref=2.90,      # ... of $2.90 (used only to set the demand scale alpha)
    dbar_P=4 / 60,   # paid boarding time, min per rider (4 seconds)
    lam=0.0,         # excess cost of public funds
)


class Route:
    def __init__(self, **kw):
        prm = {**DEFAULTS, **kw}
        self.__dict__.update(prm)
        # time-cost coefficient A = beta R / 2B + gamma ell  ($ per (min/mile))
        self.A = self.beta * self.R / (2 * self.B) + self.gamma * self.ell
        # demand scale: Q_ref riders/min at p_ref with paid boarding
        self.alpha = self.Q_ref * np.exp(self.Omega * self.z(self.p_ref, self.Q_ref, self.dbar_P))

    # (A1) bus pace and (A2) generalized cost
    def mu(self, Q, dbar):
        return self.ubar / (1 - (Q / self.B) * dbar)

    def z(self, p, Q, dbar):
        return p + self.A * self.mu(Q, dbar)

    # Lemma 0: the unique equilibrium Q = f(Z(p, B, Q; dbar))
    def Q_eq(self, p, dbar):
        Qmax = self.B / dbar * (1 - 1e-12)
        resid = lambda Q: Q - self.alpha * np.exp(-self.Omega * self.z(p, Q, dbar))
        return brentq(resid, 0.0, Qmax, xtol=1e-12)

    # (A4) welfare, $/min (fleet cost omitted: identical across regimes)
    def S(self, p, dbar):
        Q = self.Q_eq(p, dbar)
        return Q / self.Omega + (1 + self.lam) * p * Q

    # Lemma 2: the optimal paid fare
    def p_star(self):
        res = minimize_scalar(lambda p: -self.S(p, self.dbar_P), bounds=(0.0, 30.0),
                              method="bounded", options={"xatol": 1e-10})
        return res.x

    # derivatives used in Lemmas 0-4, at fare p and boarding time dbar
    def parts(self, p, dbar):
        Q = self.Q_eq(p, dbar)
        q, mu = Q / self.B, self.mu(Q, dbar)
        Z_dbar = self.A * q * mu**2 / self.ubar            # $/rider per min of boarding
        Z_Q = self.A * dbar * mu**2 / (self.B * self.ubar)   # $/trip per (rider/min)
        f_z = -self.Omega * Q                               # (riders/min) per $
        rebound = 1 - f_z * Z_Q
        return dict(Q=Q, q=q, mu=mu, x=q * dbar, Z_dbar=Z_dbar, Z_Q=Z_Q, f_z=f_z,
                    rebound=rebound, D_p=f_z / rebound, m=Q * Z_Q, kappa=self.A * mu)

    # Proposition 3 solved numerically: break-even Delta (as a share of dbar_P)
    def breakeven_share(self):
        ps = self.p_star()
        S_opt = self.S(ps, self.dbar_P)
        gap = lambda D: self.S(0.0, self.dbar_P - D) - S_opt
        if gap(0.0) >= 0:
            return 0.0
        return brentq(gap, 0.0, self.dbar_P * 0.999, xtol=1e-14) / self.dbar_P

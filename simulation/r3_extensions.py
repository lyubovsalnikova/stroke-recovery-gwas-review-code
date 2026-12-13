# -*- coding: utf-8 -*-
"""Extensions of the reference simulation added in peer review.

  D. Unequal variances. If true follow-up is T1 = beta T0 + e (beta, the slope of true follow-up on true baseline,
     equals rho_T only when the two variances are equal), the change-score leak is b0 (1 - beta) and the ANCOVA leak
     beta b0 (1 - lam). beta is latent; from data, beta = beta_obs / lam, where beta_obs is the observed slope of
     follow-up on baseline NIHSS, so the ANCOVA leak is beta_obs b0 (1 - lam) / lam. The ANCOVA leak exceeds the
     change-score leak when beta > 1 / (2 - lam).
  E. Case-only selection combined with baseline adjustment (the editor's scenarios). Liability L = a G + W, case
     if L > t(K); true baseline T0 = b0 G + d W + e0; true follow-up T1 = rho_T T0 + c W + e1 (c, a direct effect
     of the other causes on outcome); observed baseline with reliability lam. G has no effect on recovery, so every
     nonzero slope of T1 on G among cases is bias. Three analyses: unadjusted, adjusted for the observed baseline,
     adjusted for the true baseline.
  F. The induced severity association of module C in units of its standard error at published sample sizes
     (z = |slope| sqrt(n) / sd(T0), sd(T0) = sqrt(1 + d^2)), and the number of cases at which it alone would reach
     p = 5e-8. a = 0.122 is a polygenic score explaining 1.5% of liability variance (Section 5.3); a^2 / (1 + a^2) is the share of liability variance.

Outputs: ../results/tables/D_beta_generalization.csv, E_case_only_adjustment.csv, F_collider_z_by_n.csv
"""
import os

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import binom, norm

HERE = os.path.dirname(os.path.abspath(__file__))
TAB = os.path.join(HERE, "..", "results", "tables")
os.makedirs(TAB, exist_ok=True)
rng = np.random.default_rng(20261206)
N = 3_000_000
maf = 0.3


def ols(y, X):
    X = np.column_stack([np.ones(len(y))] + list(X))
    return np.linalg.lstsq(X, y, rcond=None)[0][1:]


def genotype(n):
    g = rng.binomial(2, maf, n)
    return (g - g.mean()) / g.std()


# ------------------------------------------------------------------ D. unequal variances
rows = []
b0, lam = 0.10, 0.8
for beta in (0.6, 0.85, 1.0, 1.2):
    G = genotype(N)
    T0 = b0 * G + rng.standard_normal(N)
    T1 = beta * T0 + 0.6 * rng.standard_normal(N)          # var(T1) differs from var(T0) unless beta^2 + 0.36 = 1
    se = np.sqrt((1 - lam) / lam)
    N0, N1 = T0 + se * rng.standard_normal(N), T1 + se * rng.standard_normal(N)
    beta_obs = ols(N1, [N0])[0]
    rows.append(dict(beta=beta, sd_T0=round(T0.std(), 3), sd_T1=round(T1.std(), 3), reliability=lam, b0=b0,
                     change_sim=ols(N0 - N1, [G])[0], change_closed=b0 * (1 - beta),
                     ancova_sim=ols(N1, [G, N0])[0], ancova_closed=beta * b0 * (1 - lam),
                     beta_obs=beta_obs, ancova_from_beta_obs=beta_obs * b0 * (1 - lam) / lam,
                     ancova_exceeds_change=beta > 1 / (2 - lam)))
D = pd.DataFrame(rows).round(4)
D.to_csv(os.path.join(TAB, "D_beta_generalization.csv"), index=False)
errD = max(abs(D.change_sim - D.change_closed).max(), abs(D.ancova_sim - D.ancova_closed).max())
print("D: max |simulation - closed form| = %.4f\n" % errD, D.to_string(index=False))
assert errD < 0.005

# ------------------------------------------------------------------ E. selection plus adjustment
a, K, rho_T, d = 0.2, 0.05, 0.7, 0.3
GV = np.arange(3); PG = binom.pmf(GV, 2, maf); GS = (GV - 2 * maf) / np.sqrt(2 * maf * (1 - maf))
thr = brentq(lambda t: (PG * norm.sf(t - a * GS)).sum() - K, -10, 10)
rows = []
for label, b0, c in (("A: no severity effect of G; other causes reach outcome only through baseline", 0.0, 0.0),
                     ("B: G raises baseline severity (b0 = 0.2)", 0.2, 0.0),
                     ("C: no severity effect; other causes also act directly on outcome (c = 0.3)", 0.0, 0.3),
                     ("D: b0 = 0.2 and c = 0.3", 0.2, 0.3),
                     ("E: b0 = 0.2 and c = 0.6", 0.2, 0.6)):
    est = {"unadjusted": [], "noisy_baseline": [], "true_baseline": []}
    for rep in range(2):
        G = genotype(N)
        W = rng.standard_normal(N)
        case = a * G + W > thr
        G, W = G[case], W[case]
        n = len(G)
        T0 = b0 * G + d * W + rng.standard_normal(n)
        T1 = rho_T * T0 + c * W + np.sqrt(1 - rho_T ** 2) * rng.standard_normal(n)
        N0 = T0 + np.sqrt(T0.var() * (1 - lam) / lam) * rng.standard_normal(n)
        sdy = T1.std()
        est["unadjusted"].append(ols(T1, [G])[0] / sdy)
        est["noisy_baseline"].append(ols(T1, [G, N0])[0] / sdy)
        est["true_baseline"].append(ols(T1, [G, T0])[0] / sdy)
    rows.append(dict(scenario=label, b0=b0, c=c, n_cases_per_rep=n,
                     **{k: round(float(np.mean(v)), 3) for k, v in est.items()}))
E = pd.DataFrame(rows)
E.to_csv(os.path.join(TAB, "E_case_only_adjustment.csv"), index=False)
print("\nE: bias in SD of outcome per SD of genotype (true recovery effect zero)\n", E.to_string(index=False))


# ------------------------------------------------------------------ F. induced effect in standard-error units
def induced_closed(a, K, d=0.3):
    t = brentq(lambda t: (PG * norm.sf(t - a * GS)).sum() - K, -10, 10)
    w = PG * norm.sf(t - a * GS); w = w / w.sum()
    y = d * norm.pdf(t - a * GS) / norm.sf(t - a * GS)
    gm, ym = (w * GS).sum(), (w * y).sum()
    return (w * (GS - gm) * (y - ym)).sum() / (w * (GS - gm) ** 2).sum()


SIZES = [("PATJ discovery", 1225), ("PATJ joint", 2482), ("GENISIS", 5876), ("GISCOME", 6165),
         ("STROMICS", 6255), ("hypothetical", 20000), ("hypothetical", 100000)]
zcrit = norm.isf(5e-8 / 2)
rows = []
for a_, lab in ((0.02, "typical locus"), (0.122, "polygenic score, 1.5% of liability"), (0.2, "exceptional locus"),
                (0.4, "polygenic score, 14% of liability")):
    eff = induced_closed(a_, 0.05) / np.sqrt(1 + 0.3 ** 2)       # in SD of baseline severity
    r = dict(case=lab, a=a_, induced_sd_severity=round(eff, 4))
    for name, n in SIZES:
        r[f"z_{name}_{n}"] = round(abs(eff) * np.sqrt(n), 2)
    r["cases_for_p_5e-8"] = int(round((zcrit / eff) ** 2, -3))
    rows.append(r)
F = pd.DataFrame(rows)
F.to_csv(os.path.join(TAB, "F_collider_z_by_n.csv"), index=False)
print("\nF:\n", F.T.to_string())

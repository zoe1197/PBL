import numpy as np
import pandas as pd
from scipy.stats import chi2

def hardy_weinberg(p):
    q = 1 - p
    return {"p":p, "q":q, "p2":p**2, "two_pq":2*p*q, "q2":q**2}

def chi_square_hwe(obs_aa, obs_aa_, obs_aa__, N, p):
    hw = hardy_weinberg(p)
    exp_AA = hw["p2"] * N
    exp_Aa = hw["two_pq"] * N
    exp_aa = hw["q2"] * N
    chi_val = ((obs_aa - exp_AA)**2 / exp_AA
               + (obs_aa_ - exp_Aa)**2 / exp_Aa
               + (obs_aa__ - exp_aa)**2 / exp_aa)
    df = 1
    pval = 1 - chi2.cdf(chi_val, df)
    return {"chi2":chi_val, "df":df, "p_value":pval,
            "exp":{"AA":exp_AA,"Aa":exp_Aa,"aa":exp_aa}}

def single_generation(p, N, wAA, wAa, waa, m, pmig):
    # selection
    q = 1-p
    mean_w = p**2 * wAA + 2*p*q * wAa + q**2 * waa
    p_after_sel = (p**2 * wAA + p*q * wAa) / mean_w
    # migration
    p_after = (1 - m)*p_after_sel + m * pmig
    # drift binomial sampling
    nA = np.random.binomial(2*N, p_after)
    p_next = nA / (2*N)
    return p_next

def run_simulation(p0, N, gens, wAA, wAa, waa, m, pmig, rep):
    out = []
    for r in range(rep):
        p = p0
        traj = [p]
        for g in range(gens):
            p = single_generation(p, N, wAA, wAa, waa, m, pmig)
            traj.append(p)
        for g_idx, val in enumerate(traj):
            out.append({"replicate":r, "generation":g_idx, "p":val})
    return pd.DataFrame(out)

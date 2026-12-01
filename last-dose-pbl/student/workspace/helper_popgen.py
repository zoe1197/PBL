import numpy as np
import pandas as pd
from scipy.stats import chi2


def make_rng(seed=None):
    return np.random.default_rng(seed)


def hardy_weinberg(p):
    q = 1 - p
    return {"p": p, "q": q, "p2": p**2, "two_pq": 2*p*q, "q2": q**2}


def chi_square_hwe(obs_AA, obs_Aa, obs_aa, estimate_p=True, p=None):
    """HWE goodness-of-fit. If p is estimated from the data, df = 3 - 1 - 1 = 1.
    If p is fixed in advance, df = 3 - 1 = 2."""
    N = obs_AA + obs_Aa + obs_aa
    if estimate_p:
        p = (2*obs_AA + obs_Aa) / (2*N)
        df = 1
    else:
        if p is None:
            raise ValueError("p is required when estimate_p is False")
        df = 2
    hw = hardy_weinberg(p)
    exp = {"AA": hw["p2"]*N, "Aa": hw["two_pq"]*N, "aa": hw["q2"]*N}
    obs = {"AA": obs_AA, "Aa": obs_Aa, "aa": obs_aa}
    chi_val = sum((obs[k] - exp[k])**2 / exp[k] for k in obs)
    return {"p_used": p, "chi2": chi_val, "df": df,
            "p_value": float(chi2.sf(chi_val, df)), "exp": exp}


def one_generation_haploid(p, N, w_A, w_a, m, pmig, rng):
    """Haploid selection (bacteria): p' = p*wA / (p*wA + q*wa), then migration, then drift."""
    q = 1 - p
    p_sel = p*w_A / (p*w_A + q*w_a)
    p_mig = (1 - m)*p_sel + m*pmig
    return rng.binomial(N, p_mig) / N


def one_generation_diploid(p, N, wAA, wAa, waa, m, pmig, rng):
    """Diploid selection + migration + drift (your original model)."""
    q = 1 - p
    mean_w = p**2*wAA + 2*p*q*wAa + q**2*waa
    p_sel = (p**2*wAA + p*q*wAa) / mean_w
    p_mig = (1 - m)*p_sel + m*pmig
    return rng.binomial(2*N, p_mig) / (2*N)


def run_phases(p0, N, phases, m, pmig, reps, seed=None):
    """Haploid run through a list of phases [{name, gens, w_A, w_a}, ...]."""
    rng = make_rng(seed)
    rows = []
    for r in range(reps):
        p, g = p0, 0
        rows.append({"replicate": r, "generation": g, "p": p, "phase": "start"})
        for ph in phases:
            for _ in range(ph["gens"]):
                p = one_generation_haploid(p, N, ph["w_A"], ph["w_a"], m, pmig, rng)
                g += 1
                rows.append({"replicate": r, "generation": g, "p": p, "phase": ph["name"]})
    return pd.DataFrame(rows)


def run_simulation(p0, N, gens, w_A, w_a, m, pmig, reps, seed=None):
    return run_phases(p0, N, [{"name": "drug on", "gens": gens, "w_A": w_A, "w_a": w_a}],
                      m, pmig, reps, seed)


def summarize(df, threshold=0.5):
    out = []
    for r, sub in df.groupby("replicate"):
        hit = sub.loc[sub["p"] >= threshold, "generation"]
        out.append({"replicate": r, "gen_to_threshold": int(hit.iloc[0]) if len(hit) else None,
                    "final_p": round(float(sub["p"].iloc[-1]), 3)})
    return pd.DataFrame(out)

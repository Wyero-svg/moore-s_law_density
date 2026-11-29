"""Transistor density doubling time of desktop CPUs, 2010-2024.

Reads data/processors.csv, computes density, fits ln(density) ~ year
(overall, before and after a breakpoint), and reports doubling times,
95% confidence intervals, a slope-difference test and a breakpoint
sensitivity analysis. Saves tables to results/ and Fig. 1 to results/fig1.png.

Usage:  python analysis.py [--year-mode calendar|fractional]
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LN2 = np.log(2)


def load(path, year_mode):
    df = pd.read_csv(path, parse_dates=["release_date"])
    df["density"] = df.transistors_millions / (df.die_area_mm2 * df.num_dies)
    d = df.release_date
    if year_mode == "calendar":
        df["year"] = d.dt.year.astype(float)
    else:
        df["year"] = d.dt.year + (d.dt.dayofyear - 1) / 365.25
    df["ln_density"] = np.log(df.density)
    return df.sort_values("year").reset_index(drop=True)


def fit(x, y):
    """OLS of y on x. Returns slope, its standard error, df, doubling time, 95% CI."""
    n = len(x)
    if n < 3:
        return None
    res = stats.linregress(x, y)
    dof = n - 2
    t = stats.t.ppf(0.975, dof)
    lo, hi = res.slope - t * res.stderr, res.slope + t * res.stderr
    dt = LN2 / res.slope
    # doubling-time CI from slope CI; if the slope CI includes <= 0 the upper bound is unbounded
    dt_lo = LN2 / hi if hi > 0 else np.inf
    dt_hi = LN2 / lo if lo > 0 else np.inf
    return dict(n=n, slope=res.slope, se=res.stderr, dof=dof, r2=res.rvalue ** 2,
                doubling=dt, ci_lo=dt_lo, ci_hi=dt_hi)


def compare_slopes(x_a, y_a, x_b, y_b):
    """Test of the slope difference (b - a) with pooled residual variance.

    Equivalent to the interaction term in ln(density) ~ year * period.
    """
    fits, ssr, dof, sxx = [], 0.0, 0, []
    for x, y in ((x_a, y_a), (x_b, y_b)):
        r = stats.linregress(x, y)
        res = np.asarray(y) - (r.intercept + r.slope * np.asarray(x))
        ssr += (res ** 2).sum()
        dof += len(x) - 2
        sxx.append(((np.asarray(x) - np.mean(x)) ** 2).sum())
        fits.append(r)
    se = np.sqrt(ssr / dof * (1 / sxx[0] + 1 / sxx[1]))
    diff = fits[1].slope - fits[0].slope
    t = stats.t.ppf(0.975, dof)
    p = 2 * stats.t.sf(abs(diff / se), dof)
    return diff, diff - t * se, diff + t * se, p


def split(df, breakpoint_year):
    """Breakpoint year belongs to the 'before' period (as in the paper)."""
    before = df[df.release_date.dt.year <= breakpoint_year]
    after = df[df.release_date.dt.year > breakpoint_year]
    return before, after


def fmt(r):
    hi = "inf" if np.isinf(r["ci_hi"]) else f"{r['ci_hi']:.1f}"
    return f"{r['doubling']:.1f} (95% CI {r['ci_lo']:.1f}-{hi})"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/processors.csv")
    ap.add_argument("--year-mode", choices=["fractional", "calendar"], default="calendar")
    ap.add_argument("--out", default="results")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    df = load(args.data, args.year_mode)
    t1 = df[["chip", "vendor", "die_area_mm2", "num_dies", "transistors_millions",
             "density", "release_date"]].copy()
    t1["density"] = t1["density"].round(1)
    t1.to_csv(f"{args.out}/table1_density.csv", index=False)

    # ---- Table 2: overall and 2016 breakpoint --------------------------------
    allfit = fit(df.year, df.ln_density)
    before, after = split(df, 2016)
    fb, fa = fit(before.year, before.ln_density), fit(after.year, after.ln_density)
    diff, dlo, dhi, p = compare_slopes(before.year, before.ln_density,
                                       after.year, after.ln_density)

    rows = [("2010-2015", fb), ("2017-2024", fa), ("Entire period", allfit)]
    t2 = pd.DataFrame([dict(period=n, N=r["n"], slope_per_year=round(r["slope"], 3),
                            doubling_years=round(r["doubling"], 1),
                            ci95_low=round(r["ci_lo"], 1),
                            ci95_high=round(r["ci_hi"], 1) if np.isfinite(r["ci_hi"]) else "inf")
                      for n, r in rows])
    t2.to_csv(f"{args.out}/table2_slopes.csv", index=False)

    print(f"Year mode: {args.year_mode}")
    print(f"R^2 (entire period): {allfit['r2']:.2f}")
    print("\nTable 2")
    print(t2.to_string(index=False))
    print(f"\nSlope difference (after - before): {diff:.3f} "
          f"(95% CI {dlo:.3f} to {dhi:.3f}), p = {p:.2f}")

    # ---- Table 3: breakpoint sensitivity ------------------------------------
    rows3 = []
    for bp in range(2014, 2019):
        b, a = split(df, bp)
        r_b, r_a = fit(b.year, b.ln_density), fit(a.year, a.ln_density)
        rows3.append(dict(breakpoint=bp,
                          before=f"{r_b['doubling']:.1f} (n = {r_b['n']})",
                          after=f"{r_a['doubling']:.1f} (n = {r_a['n']})"))
    t3 = pd.DataFrame(rows3)
    t3.to_csv(f"{args.out}/table3_sensitivity.csv", index=False)
    print("\nTable 3 (note: 2015 and 2016 give identical splits)")
    print(t3.to_string(index=False))

    # ---- Vendor sub-analysis ------------------------------------------------
    print("\nBy vendor (2010-2024)")
    for v, g in df.groupby("vendor"):
        r = fit(g.year, g.ln_density)
        print(f"  {v}: doubling {fmt(r)}, n = {r['n']}")

    # ---- Fig. 1 -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for v, c in [("Intel", "#1f5fbf"), ("AMD", "#e8731a")]:
        g = df[df.vendor == v]
        ax.scatter(g.year, g.density, color=c, label=v, zorder=3)
    for part, ls, lab in [(before, "-", "Regression, 2010-2015"),
                          (after, "--", "Regression, 2017-2024")]:
        r = stats.linregress(part.year, part.ln_density)
        xs = np.array([part.year.min(), part.year.max()])
        ax.plot(xs, np.exp(r.intercept + r.slope * xs), ls, color="#333", label=lab)
    ax.axvline(2016, color="gray", ls=":", lw=0.8)
    ax.set_yscale("log")
    ax.set_yticks([2, 5, 10, 20, 50, 100, 200])
    ax.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel("Year")
    ax.set_ylabel("Density (MTr/mm$^2$, log scale)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{args.out}/fig1.png", dpi=200)
    print(f"\nSaved tables and fig1.png to {args.out}/")


if __name__ == "__main__":
    main()

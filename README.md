# Transistor density of desktop CPUs, 2010-2024

Code and data for the paper **"Is Moore's Claim About Transistor Doubling Still Valid? Transistor Growth Trends, 2010-2026"** (Kyrylo Lukashyk, Vistula University).

The study asks whether the doubling time of transistor density (million transistors per mm²) in flagship Intel and AMD desktop processors became longer after 2016 compared with the classic two-year benchmark.

## Repository contents

| Path | Description |
|---|---|
| `data/processors.csv` | Dataset of 14 desktop CPUs (Table 1 of the paper) |
| `analysis.py` | Computes density, regressions, doubling times, confidence intervals, the slope-difference test, the breakpoint sensitivity analysis and Fig. 1 |
| `requirements.txt` | Python dependencies |
| `results/` | Output of the script: `table1_density.csv`, `table2_slopes.csv`, `table3_sensitivity.csv`, `fig1.png` |

## Dataset columns

| Column | Meaning |
|---|---|
| `chip` | Processor name |
| `vendor` | AMD or Intel |
| `die_area_mm2` | Area of one compute die, mm² (I/O dies excluded) |
| `num_dies` | Number of compute dies in the package |
| `transistors_millions` | Transistor count in millions, as given in the sources |
| `estimated` | `yes` if the value is an approximate estimate (marked "~" in the paper) |
| `release_date` | First release date (YYYY-MM-DD) |
| `source` | TechPowerUp CPU Database; Wikipedia "Transistor count" |

Chips that reuse an earlier die (2014, 2016, 2025, 2026 releases) are not included as separate entries.

## Method

1. Density = `transistors_millions / (die_area_mm2 * num_dies)`.
2. `ln(density)` is regressed on release year (calendar year) with ordinary least squares: for the whole period, for 2010-2015 and for 2017-2024.
3. Doubling time = `ln 2 / slope`. Its 95% confidence interval comes from the t-based confidence interval of the slope.
4. The difference between the two slopes is tested with a pooled-variance t-test (equivalent to the interaction term in `ln(density) ~ year * period`).
5. Sensitivity: the analysis is repeated for breakpoint years 2014-2018; the breakpoint year belongs to the "before" period.
6. Separate fits per vendor are printed to the console.

## Reproducing the results

Requires Python 3.9 or newer.

```bash
pip install -r requirements.txt
python analysis.py
```

Optional: `python analysis.py --year-mode fractional` uses the exact release date as a fractional year instead of the calendar year (a robustness check; results differ slightly).

Expected output (default settings):

| Period | N | Slope per year | Doubling time, years | 95% CI |
|---|---|---|---|---|
| 2010-2015 | 5 | 0.335 | 2.1 | 1.3-5.8 |
| 2017-2024 | 9 | 0.218 | 3.2 | 2.1-6.2 |
| Entire period | 14 | 0.246 | 2.8 | 2.4-3.3 |

R² for the entire period is 0.94. The slope difference is -0.117 per year (95% CI -0.319 to 0.084, p = 0.22), so it is not statistically significant.

## Limitations

- Small sample, especially before 2016 (5 processors).
- Most data come from one database (TechPowerUp); values marked `estimated = yes` were not independently verified.
- Intel dies include integrated graphics, most Ryzen 1000-5000 dies do not, so vendor densities are not fully comparable.
- Package-level transistor counts (including I/O dies) are not analyzed.

## Data sources

- TechPowerUp, "CPU Database": https://www.techpowerup.com/cpu-specs/
- Wikipedia, "Transistor count": https://en.wikipedia.org/wiki/Transistor_count#Microprocessors

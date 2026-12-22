"""Consistency checks on Supporting Information Tables S4-S30 (no rngdetect needed).

Reads moe_mt_tables_S4_S12.csv, md_tables_S13_S30.csv and compare.csv (written by replay.py).
Checks 4-5 use the same seed-5489 stream as replay.py, only to search it for other columns.
"""
import csv

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

AMBER = "Standard Deviation (MOE-MT-amber)"
GARF = "Standard Deviation (MOE-MT-garf)"
moe = list(csv.DictReader(open("moe_mt_tables_S4_S12.csv", encoding="utf-8")))
md = list(csv.DictReader(open("md_tables_S13_S30.csv", encoding="utf-8")))
cmp_rows = list(csv.DictReader(open("compare.csv", encoding="utf-8")))


def f(x):
    return float(x) if x != "" else np.nan


claimed = [r for r in cmp_rows if r["SD_MOE-MT-amber_published"] and not (r["Table"] == "S9" and r["Ligand"] == "59")]
pa = np.array([float(r["SD_MOE-MT-amber_published"]) for r in claimed])
ua = np.array([float(r["SD_MOE-MT-amber_generated"]) * 9 / 2 for r in claimed])        # the draws u1
pg = np.array([float(r["SD_MOE-MT-garf_published"]) for r in cmp_rows])
ga = np.array([float(r["SD_MOE-MT-amber_generated"]) for r in cmp_rows])
gg = np.array([float(r["SD_MOE-MT-garf_generated"]) for r in cmp_rows])
u1 = ga * 9 / 2
u2 = (3 * gg - 1 / 9 - ga) * 9 / 2

print("1. Ranges of the two MOE-MT standard-deviation columns (Tables S4-S12)")
print(f"   SD (MOE-MT-amber): {len(pa)} claimed cells, {pa.min():.4f} to {pa.max():.4f}; the recipe's range is 0 to 2/9 = {2/9:.4f}")
print(f"   SD (MOE-MT-garf):  {len(pg)} cells, {pg.min():.4f} to {pg.max():.4f}; the recipe's range is 1/27 = {1/27:.4f} to 5/27 = {5/27:.4f}")
md_sd = np.array([f(r[c]) for r in md for c in ("Standard Deviation (amber)", "Standard Deviation (garf)")])
md_sd = md_sd[~np.isnan(md_sd)]
print(f"   For comparison, the cMD-MT and CHMC-cMD-MT standard deviations (Tables S13-S30, {len(md_sd)} cells) "
      f"run from {md_sd.min():.4f} to {md_sd.max():.4f}; {np.sum(md_sd > 2/9)} of them are above 2/9.")

print("2. The multiplier of the amber column")
lo = np.max((pa - 5e-5) / ua)
hi = np.min((pa + 5e-5) / ua)
print(f"   SD (MOE-MT-amber) = c * u reproduces all {len(pa)} claimed cells for c from {lo:.7f} to {hi:.7f}; 2/9 = {2/9:.7f} lies inside.")
for c in (0.2222, 2 / 9):
    n = sum(f"{c * u:.4f}" == f"{p:.4f}" for u, p in zip(ua, pa))
    print(f"   c = {c:.7f}: {n} of {len(pa)} reproduced")

print("3. The garf column uses the unrounded draws")
exact = sum(f"{g:.4f}" == f"{p:.4f}" for g, p in zip((2/9*u1 + 2/9*u2 + 1/9) / 3, pg))
rounded = sum(f"{g:.4f}" == f"{p:.4f}" for g, p in zip((np.round(2/9*u1, 4) + np.round(2/9*u2, 4) + 1/9) / 3, pg))
print(f"   (2/9 u1 + 2/9 u2 + 1/9) / 3 from unrounded draws: {exact} of {len(pg)}; from the two SDs rounded to 4 decimals first: {rounded} of {len(pg)}")
r_ag = np.corrcoef([float(r["SD_MOE-MT-amber_published"]) for r in claimed],
                   [float(r["SD_MOE-MT-garf_published"]) for r in claimed])[0, 1]
print(f"   Hence the two published columns are correlated: Pearson r = {r_ag:.3f} over the {len(pa)} rows with both values.")

print("4. Table S9, ligands 59 and 62")
s9 = {r["Ligand"]: r for r in cmp_rows if r["Table"] == "S9"}
for lig in ("59", "60", "62"):
    r = s9[lig]
    print(f"   ligand {lig}: draw {r['draw_u1']}, published amber SD '{r['SD_MOE-MT-amber_published']}', "
          f"generated {float(r['SD_MOE-MT-amber_generated']):.4f}; garf SD published {r['SD_MOE-MT-garf_published']}, "
          f"generated {float(r['SD_MOE-MT-garf_generated']):.4f}")
row62 = [r for r in moe if r["Table"] == "S9" and r["Ligand"] == "62"][0]
blank = [c for c, v in row62.items() if v == ""]
print(f"   Ligand 62 is blank in: {', '.join(blank)}.")
print("   The amber SD printed for ligand 59 equals the value generated for ligand 62; the value generated for ligand 59 "
      f"({float(s9['59']['SD_MOE-MT-amber_generated']):.4f}) is printed nowhere in Table S9.")

print("5. Other columns searched against the seed-5489 stream (first 60,000 draws, any offset, any linear scale)")
u = np.random.RandomState(5489).random_sample(60000)


def best_r(values):
    v = np.array(values)
    m = ~np.isnan(v)
    W = sliding_window_view(u, len(v))[:, m]
    W = W - W.mean(1, keepdims=True)
    x = v[m] - v[m].mean()
    c = (W @ x) / np.sqrt((W ** 2).sum(1) * (x ** 2).sum())
    k = int(np.argmax(np.abs(c)))
    return abs(c[k]), k


worst = []
for t in sorted({r["Table"] for r in moe}, key=lambda s: int(s[1:])):
    rows = [r for r in moe if r["Table"] == t]
    for col in ("Exp. ΔG", "MOE-MT-amber", "MOE-MT-garf", "MOE-MT-amber_rescaled", "MOE-MT-garf_rescaled"):
        worst.append((best_r([f(r[col]) for r in rows]), f"{t} {col}"))
r_moe = max(worst)
md_best = []
for t in sorted({r["Table"] for r in md}, key=lambda s: int(s[1:])):
    rows = [r for r in md if r["Table"] == t]
    for col in ("Standard Deviation (amber)", "Standard Deviation (garf)"):
        md_best.append((best_r([f(r[col]) for r in rows]), f"{t} {col}"))
r_md = max(md_best)
amber_best = [best_r([f(r[AMBER]) if not (r["Table"] == "S9" and r["Ligand"] == "59") else np.nan
                      for r in moe if r["Table"] == t]) for t in ("S4", "S8", "S12")]
print(f"   The amber SD columns, for scale: |r| = {', '.join(f'{a:.6f} at draw {k}' for (a, k) in amber_best)} (Tables S4, S8, S12).")
print(f"   The other 45 columns of Tables S4-S12: highest |r| = {r_moe[0][0]:.3f} ({r_moe[1]}).")
print(f"   The 36 standard-deviation columns of Tables S13-S30: highest |r| = {r_md[0][0]:.3f} ({r_md[1]}).")

print("6. Rounding pattern of the cMD-MT and CHMC-cMD-MT standard deviations")
for proto in ("cMD-MT", "CHMC-cMD-MT"):
    v = np.array([f(r[c]) for r in md if r["Protocol"] == proto
                  for c in ("Standard Deviation (amber)", "Standard Deviation (garf)")])
    v = v[~np.isnan(v)]
    k = np.abs(v / 0.0025 - np.round(v / 0.0025)) < 1e-6
    print(f"   {proto}: {k.sum()} of {len(v)} values are multiples of 0.0025")
k = np.abs(pa / 0.0025 - np.round(pa / 0.0025)) < 1e-6
print(f"   MOE-MT amber SD: {k.sum()} of {len(pa)} are multiples of 0.0025 (about 1 in 25 expected by chance)")

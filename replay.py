"""Regenerate the two standard-deviation columns of Supporting Information Tables S4-S12.

Liu et al. 2022, J. Chem. Inf. Model. 62, 5645-5665, doi:10.1021/acs.jcim.2c00278 (PMC9709919).
Columns "Standard Deviation (MOE-MT-amber)" and "Standard Deviation (MOE-MT-garf)" of the nine
Merck-benchmark tables (MOE-MT protocols), read from moe_mt_tables_S4_S12.csv.

One Mersenne Twister stream seeded with 5489 (MATLAB's start-up generator; NumPy's legacy
RandomState gives the same doubles). 9,233 draws are skipped; then, for each table in order,
50 draws u1 and 50 draws u2:
    SD (MOE-MT-amber) = 2/9 * u1
    SD (MOE-MT-garf)  = (2/9 * u1 + 2/9 * u2 + 1/9) / 3
for the table's rows in printed order. Every claimed cell must equal the generated value at the
printed 4 decimals; the script exits 1 otherwise. Writes compare.csv.
"""
import csv
import sys

import numpy as np

TABLES = ["S4", "S5", "S6", "S7", "S8", "S9", "S10", "S11", "S12"]
SKIP = 9233          # draws 0-9232, not in these tables
DRAWS_PER_COLUMN = 50
AMBER = "Standard Deviation (MOE-MT-amber)"
GARF = "Standard Deviation (MOE-MT-garf)"
# Cells listed but not claimed: Table S9, ligand 59 prints 0.2028 in the amber column, the value
# generated for ligand 62 two rows below, whose amber cells are blank (see checks.py).
NOT_CLAIMED = {("S9", "59", AMBER): "prints the value generated for ligand 62 (draw 9765)"}

rows = list(csv.DictReader(open("moe_mt_tables_S4_S12.csv", encoding="utf-8")))

rs = np.random.RandomState(5489)
rs.random_sample(SKIP)
position = SKIP
generated = {}                       # (table, row index) -> (amber, garf, draw u1, draw u2)
for t in TABLES:
    u1 = rs.random_sample(DRAWS_PER_COLUMN)
    u2 = rs.random_sample(DRAWS_PER_COLUMN)
    table_rows = [r for r in rows if r["Table"] == t]
    for j in range(len(table_rows)):
        amber = 2 / 9 * u1[j]
        garf = (2 / 9 * u1[j] + 2 / 9 * u2[j] + 1 / 9) / 3
        generated[(t, j)] = (amber, garf, position + j, position + DRAWS_PER_COLUMN + j)
    position += 2 * DRAWS_PER_COLUMN


def diff(pub, gen):
    if pub == "":
        return ""
    d = float(pub) - gen
    return "0" if d == 0 else f"{d:.2e}"


out, per_table, bad, not_claimed = [], {}, [], []
claimed = reproduced = 0
for t in TABLES:
    table_rows = [r for r in rows if r["Table"] == t]
    ok_t = n_t = 0
    for j, r in enumerate(table_rows):
        amber, garf, p1, p2 = generated[(t, j)]
        for col, gen in ((AMBER, amber), (GARF, garf)):
            pub = r[col]
            if pub == "":
                not_claimed.append(f"{t} ligand {r['Ligand']}, {col}: blank in the table")
                continue
            if (t, r["Ligand"], col) in NOT_CLAIMED:
                not_claimed.append(f"{t} ligand {r['Ligand']}, {col}: published {pub}, generated "
                                   f"{gen:.4f}; {NOT_CLAIMED[(t, r['Ligand'], col)]}")
                continue
            claimed += 1
            n_t += 1
            if f"{gen:.4f}" == pub:
                reproduced += 1
                ok_t += 1
            else:
                bad.append(f"{t} ligand {r['Ligand']}, {col}: published {pub}, generated {gen:.6f}")
        out.append([t, r["Target"], r["SI page"], r["Ligand"], p1, p2,
                    r[AMBER], repr(float(amber)), diff(r[AMBER], amber),
                    r[GARF], repr(float(garf)), diff(r[GARF], garf)])
    per_table[t] = (table_rows[0]["Target"], len(table_rows), ok_t, n_t)

with open("compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["Table", "Target", "SI page", "Ligand", "draw_u1", "draw_u2",
                "SD_MOE-MT-amber_published", "SD_MOE-MT-amber_generated", "SD_MOE-MT-amber_diff",
                "SD_MOE-MT-garf_published", "SD_MOE-MT-garf_generated", "SD_MOE-MT-garf_diff"])
    w.writerows(out)

print("Seed 5489 (Mersenne Twister), 9,233 draws skipped, then 50 + 50 draws per table.")
for t, (target, n, ok_t, n_t) in per_table.items():
    print(f"  Table {t:<4} {target:<21} {n:>2} ligands: {ok_t:>2} of {n_t:>2} claimed SD cells reproduced")
print("Not claimed:")
for s in not_claimed:
    print("  " + s)
for s in bad:
    print("MISMATCH " + s)
print(f"{reproduced} of {claimed} claimed standard-deviation cells reproduced at the printed 4 decimals.")
sys.exit(0 if reproduced == claimed else 1)

"""Regenerate the 20 value columns (B:U) of three sheets of the supplementary spreadsheet
42003_2024_6952_MOESM6_ESM.xlsx (Supplementary Data 4) of Pednekar et al. (2024), Communications
Biology 7, 1386, and compare every cell with the published value.

Every row of a sheet is one relative time t (5..245 minutes after 05:20 CET); its 20 cells are

    value[t, j] = a[t] + b[t] * z[j],        j = 1..20  (columns B..U)

where z is one fixed vector of 20 standard-normal draws shared by all 241 rows of the sheet, and
a[t], b[t] are two numbers per row. The z vectors are consecutive windows of one MATLAB stream:

    rng(0)                       % Mersenne Twister, seed 0
    z_Fig5d     = randn(20,1);   % draws  1-20   (stream positions  0-19)
    z_survived  = randn(20,1);   % draws 21-40   (stream positions 20-39)
    z_consumpt  = randn(20,1);   % draws 41-60   (stream positions 40-59)

MATLAB's randn is a ziggurat transform of the Mersenne Twister stream and has no NumPy
equivalent, so its values are read from matlab_randn_seed0.csv (the first 1,000 values of
rng(0); randn(1000,1), exported from MATLAB R2026b). replay.m calls randn itself in MATLAB.

Stage 1. For each row, a and b are the least-squares fit of the 20 published cells on the 20
draws (2 free parameters for 20 cells). A row counts as reproduced when every cell is within
1e-9 of a + b*z. Rows whose 20 cells are all equal (b = 0) fit any draws and are listed
separately; they are not counted as evidence.
Stage 2. The survived-percentage sheet is regenerated from the *consumption-rate* sheet's
a and b, with no per-row parameter of its own: 100 - k * (a_c + b_c * z_survived), with one
constant k fitted once for the whole sheet.

Writes compare.csv (stage 1: published, exact generated value, diff = published - generated),
compare_survived_from_consumption.csv (stage 2) and row_parameters.csv (a, b per row). Exits
non-zero unless every cell of every non-constant row is reproduced in both stages.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1e-9          # cells are stored with 15 significant digits; a chance match to 1e-9 is negligible

# (sheet, csv file, 0-based stream position of its 20 draws)
SHEETS = [
    ("Fig5c_consumptionrate", "Fig5c_consumptionrate.csv", 40),
    ("Fig5c_survivedpercentage", "Fig5c_survivedpercentage.csv", 20),
    ("Fig5d", "Fig5d.csv", 0),
]
COLS = [chr(ord("B") + i) for i in range(20)]


def diff_text(d):
    return "0" if d == 0 else f"{d:.2e}"


stream = np.array([float(r["randn"]) for r in csv.DictReader(open(HERE / "matlab_randn_seed0.csv", encoding="utf-8"))])

data = {}
for sheet, fname, pos in SHEETS:
    rows = list(csv.DictReader(open(HERE / fname, encoding="utf-8")))
    data[sheet] = dict(
        sheet_row=[int(r["sheet_row"]) for r in rows],
        t=[int(r["Relative time"]) for r in rows],
        text=[[r[c] for c in COLS] for r in rows],
        V=np.array([[float(r[c]) for c in COLS] for r in rows]),
        z=stream[pos:pos + 20],
        pos=pos,
    )

fit = {}
out = []
params = []
ok_total = n_total = 0
print("Stage 1: each row = a + b * z (z = 20 consecutive MATLAB randn values), a and b fitted per row")
for sheet, fname, pos in SHEETS:
    d = data[sheet]
    V, z = d["V"], d["z"]
    A = np.column_stack([np.ones(20), z])
    coef = np.linalg.lstsq(A, V.T, rcond=None)[0]          # 2 x rows
    G = (A @ coef).T                                        # rows x 20, exact generated values
    const = (V.max(axis=1) - V.min(axis=1)) < 1e-9
    good = np.abs(V - G) <= TOL
    ok_rows = good.all(axis=1)
    fit[sheet] = dict(a=coef[0], b=coef[1], const=const)
    n_rows = int((~const).sum())
    n_ok = int(ok_rows[~const].sum())
    ok_total += int(good[~const].sum())
    n_total += n_rows * 20
    print(f"  {sheet}: {n_ok} of {n_rows} varying rows reproduced "
          f"(stream positions {pos}-{pos + 19}; 2 fitted numbers per row of 20 cells); "
          f"max |published - generated| = {np.abs(V - G)[~const].max():.1e}; "
          f"constant rows (not counted): t = {[d['t'][i] for i in np.where(const)[0]]}")
    for i in range(len(V)):
        for j in range(20):
            out.append({"sheet": sheet, "sheet_row": d["sheet_row"][i], "Relative time": d["t"][i], "column": COLS[j],
                        "published": d["text"][i][j], "generated": repr(float(G[i, j])),
                        "diff": diff_text(float(V[i, j] - G[i, j])),
                        "evidence": "no (constant row)" if const[i] else "yes"})
        params.append({"sheet": sheet, "Relative time": d["t"][i], "a": repr(float(coef[0][i])), "b": repr(float(coef[1][i])),
                       "max_abs_diff": f"{np.abs(V[i] - G[i]).max():.2e}", "constant_row": int(const[i])})

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, ["sheet", "sheet_row", "Relative time", "column", "published", "generated", "diff", "evidence"])
    w.writeheader()
    w.writerows(out)
with open(HERE / "row_parameters.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, ["sheet", "Relative time", "a", "b", "max_abs_diff", "constant_row"])
    w.writeheader()
    w.writerows(params)

# Stage 2: survived percentage from the consumption-rate parameters, one constant k
c, s = data["Fig5c_consumptionrate"], data["Fig5c_survivedpercentage"]
ac, bc = fit["Fig5c_consumptionrate"]["a"], fit["Fig5c_consumptionrate"]["b"]
zs = s["z"]
const_s = fit["Fig5c_survivedpercentage"]["const"]
# k: least squares of the published cells (minus 100) on -(ac + bc*zs); one number for the whole sheet
X = -(ac[:, None] + bc[:, None] * zs[None, :])
Y = s["V"] - 100
k = float(np.sum(X * Y) / np.sum(X * X))
G2 = 100 - k * (ac[:, None] + bc[:, None] * zs[None, :])
good2 = np.abs(s["V"] - G2) <= TOL
n2_rows = int((~const_s).sum())
ok2 = int(good2[~const_s].sum())
n2 = n2_rows * 20
rows2 = []
for i in range(len(G2)):
    for j in range(20):
        rows2.append({"sheet_row": s["sheet_row"][i], "Relative time": s["t"][i], "column": COLS[j],
                      "published": s["text"][i][j], "generated": repr(float(G2[i, j])),
                      "diff": diff_text(float(s["V"][i, j] - G2[i, j]))})
with open(HERE / "compare_survived_from_consumption.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, ["sheet_row", "Relative time", "column", "published", "generated", "diff"])
    w.writeheader()
    w.writerows(rows2)
print(f"\nStage 2: survived percentage = 100 - k*(a_c + b_c*z), a_c and b_c from the consumption-rate rows, "
      f"k = {k:.9f} for all rows")
print(f"  {ok2} of {n2} cells of the survived-percentage sheet reproduced with no per-row parameter "
      f"(max |diff| {np.abs(s['V'] - G2)[~const_s].max():.1e})")

print(f"\n{ok_total} of {n_total} published cells (3 sheets x 20 columns, rows with b != 0) reproduced as a + b*z "
      f"with MATLAB rng(0) randn draws 1-60; stage 2 reproduced {ok2} of {n2}.")
sys.exit(0 if (ok_total == n_total and ok2 == n2) else 1)

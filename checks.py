"""Consistency checks on three sheets of 42003_2024_6952_MOESM6_ESM.xlsx (Supplementary Data 4 of
Pednekar et al. 2024, Communications Biology 7, 1386): Fig5c_consumptionrate,
Fig5c_survivedpercentage and Fig5d. Checks 1-5 and 7-8 need no random-number generator; check 6
reads the exported MATLAB randn values in matlab_randn_seed0.csv.
"""

import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
COLS = [chr(ord("B") + i) for i in range(20)]
NAMES = {"c": "Fig5c_consumptionrate", "s": "Fig5c_survivedpercentage", "d": "Fig5d"}
POS = {"c": 40, "s": 20, "d": 0}


def load(name):
    rows = list(csv.DictReader(open(HERE / f"{name}.csv", encoding="utf-8")))
    return np.array([int(r["Relative time"]) for r in rows]), np.array([[float(r[c]) for c in COLS] for r in rows])


stream = np.array([float(r["randn"]) for r in csv.DictReader(open(HERE / "matlab_randn_seed0.csv", encoding="utf-8"))])
T, V = {}, {}
for k, n in NAMES.items():
    T[k], V[k] = load(n)


def fit(Vk, z):
    A = np.column_stack([np.ones(20), z])
    coef = np.linalg.lstsq(A, Vk.T, rcond=None)[0]
    return coef[0], coef[1], np.abs(Vk.T - A @ coef).max(axis=0)


print("1. Shape. Each sheet has one row per minute and 20 value columns (B:U)")
for k, n in NAMES.items():
    t = T[k]
    print(f"   {n}: {len(t)} rows, relative time {t[0]}..{t[-1]} min step {np.unique(np.diff(t)).tolist()}, "
          f"{V[k].size} numeric cells, range {V[k].min():.4f}..{V[k].max():.4f}")

print("\n2. Each 241 x 20 block has numerical rank 2: its 20 columns are not independent series")
for k, n in NAMES.items():
    s = np.linalg.svd(V[k], compute_uv=False)
    print(f"   {n}: singular values 1-4 = {s[0]:.4g}, {s[1]:.4g}, {s[2]:.2e}, {s[3]:.2e}; "
          f"sigma_3 / sigma_1 = {s[2] / s[0]:.1e}")
    # remove the row mean: the remaining 20-column matrix has rank 1 (the rows all scale one vector)
    Vc = V[k] - V[k].mean(axis=1, keepdims=True)
    sc = np.linalg.svd(Vc, compute_uv=False)
    print(f"      after subtracting each row's mean: sigma_2 / sigma_1 = {sc[1] / sc[0]:.1e} (rank 1)")

print("\n3. Negative control: the same fit with every other window of 20 consecutive randn draws")
for k, n in NAMES.items():
    errs = []
    for w in range(0, len(stream) - 19):
        a, b, r = fit(V[k], stream[w:w + 20])
        errs.append(r.max())
    errs = np.array(errs)
    true = POS[k]
    others = np.delete(errs, true)
    print(f"   {n}: worst row residual with the window at draw {true + 1}: {errs[true]:.1e}; "
          f"best of the other {len(others)} windows: {others.min():.1e} (window starting at draw {np.argmin(np.where(np.arange(len(errs)) == true, np.inf, errs)) + 1})")

print("\n4. Rows with no spread (all 20 cells equal) and the sign of the spread around them")
for k in "cs":
    z = stream[POS[k]:POS[k] + 20]
    a, b, r = fit(V[k], z)
    const = np.where((V[k].max(axis=1) - V[k].min(axis=1)) < 1e-9)[0]
    print(f"   {NAMES[k]}: constant rows at t = {T[k][const].tolist()}")
    for t0 in (14, 15, 16):
        i = int(np.where(T[k] == t0)[0][0])
        print(f"      t = {t0}: b = {b[i]:+.3e}")
    before, after = b[(T[k] > 5) & (T[k] < 15)], b[T[k] > 15]
    print(f"      rows t = 6..14: b > 0 in {int((before > 0).sum())} of {len(before)}, b < 0 in {int((before < 0).sum())}; "
          f"rows t = 16..245: b > 0 in {int((after > 0).sum())} of {len(after)}, b < 0 in {int((after < 0).sum())}")
print("   (t = 15 is 05:35 CET, the time of the last remote-sensing measurement used in the Methods)")
z = stream[0:20]
a, b, r = fit(V["d"], z)
print(f"   Fig5d: no constant row; b changes sign between t = {T['d'][np.where(np.diff(np.sign(b)) != 0)[0][0]]} and "
      f"{T['d'][np.where(np.diff(np.sign(b)) != 0)[0][0] + 1]}")

print("\n5. The survived-percentage sheet is the consumption-rate sheet's rows, scaled")
ac, bc, _ = fit(V["c"], stream[40:60])
as_, bs, _ = fit(V["s"], stream[20:40])
m = T["c"] > 5
k1 = (100 - as_[m]) / ac[m]
m2 = np.abs(bc) > 1e-6
k2 = bs[m2] / bc[m2]
print(f"   (100 - a_survived) / a_consumption: min {k1[np.isfinite(k1)].min():.9f}, max {k1[np.isfinite(k1)].max():.9f}  "
      f"(rows t = 6..245; the t = 15 row is included)")
print(f"   b_survived / b_consumption: min {k2.min():.9f}, max {k2.max():.9f}  ({int(m2.sum())} rows)")
kk = float(np.mean(k1))
print(f"   so survived = 100 - k * (consumption-type row) with k = {kk:.6f}; 100/k = {100 / kk:.4f}")
print("   a_survived and b_survived therefore carry no information beyond a_consumption and b_consumption")

print("\n6. The 20 draws behind each sheet (matlab_randn_seed0.csv)")
for k in "dsc":
    z = stream[POS[k]:POS[k] + 20]
    print(f"   {NAMES[k]}: draws {POS[k] + 1}-{POS[k] + 20}; mean {z.mean():+.3f}, SD {z.std(ddof=1):.3f}, "
          f"min {z.min():+.3f}, max {z.max():+.3f}")
print(f"   first three draws of the stream: {stream[0]:.4f}, {stream[1]:.4f}, {stream[2]:.4f} (the well-known rng(0); randn values)")
print("\n7. Last row of each sheet (t = 245 min, 09:25 CET) and the text's numbers")
for k in "csd":
    a, b, _ = fit(V[k], stream[POS[k]:POS[k] + 20])
    print(f"   {NAMES[k]}: a = {a[-1]:.6f}, b = {b[-1]:+.6f}; the 20 cells run from {V[k][-1].min():.4f} to {V[k][-1].max():.4f}")
print("   text (Results): 'an areal consumption rate of 3.32 million-capelin/km2' after about 4 hours;"
      f" no cell of the last consumption-rate row equals 3.32 (maximum {V['c'][-1].max():.4f})")
print(f"   100 - 16.2767 * 3.32 = {100 - kk * 3.32:.2f} percent survived for that rate; the last survived-percentage row has"
      f" a = {as_[-1]:.2f}")

print("\n8. What the screen covered (the screen's run record, kept locally, not in this repository)")
meta = json.load(open(HERE / "screen" / "run_meta.json")) if (HERE / "screen" / "run_meta.json").exists() else {"inputs": []}
if not meta["inputs"]:
    print("   run record not available in this copy")
for i in meta["inputs"]:
    if i["file"].endswith("xlsx"):
        print(f"   {i['file']}: {i['n_tested']} numeric columns/rows tested, {i['n_hits_all_tiers']} matched blocks at any tier"
              f" ({meta['n_findings']} findings; both are the sheets above)")

# Reproducing data in "Rapid predator-prey balance shift follows critical-population-density transmission between cod (Gadus morhua) and capelin (Mallotus villosus)" with a random number generator

## Summary

- **What is reproduced.** 14,380 cells in 719 rows of three sheets of the paper's Supplementary
  Data 4 (`42003_2024_6952_MOESM6_ESM.xlsx`): the 20 value columns (B:U) of `Fig5c_consumptionrate`,
  `Fig5c_survivedpercentage` and `Fig5d`, at 15 significant digits.
- **The recipe.** Each row (one minute, t = 5..245) is `a(t) + b(t)*z`, where `z` is the same 20
  standard-normal draws in every row of a sheet: draws 1-20 (Fig5d), 21-40 (survived) and 41-60
  (consumption) of MATLAB's `rng(0); randn`. Each row has its own two numbers a and b.
- **What the paper says.** The sheets are "Numerical source data for figures" (Data availability).
  Neither the legend of Fig. 5 nor the Methods describes the 20 columns or says that any values
  were generated. The only random draws it discloses (Monte-Carlo runs for OAWRS density errors)
  are for a different quantity.
- **Supporting observations.** Each 241 x 20 block has numerical rank 2. The survived-percentage
  sheet equals `100 - 16.2767 x` the consumption-rate rows, with no parameter of its own. The
  spread across the 20 columns is zero at t = 15 (05:35 CET) in both Fig. 5c sheets.
- **Unknown.** Whether Fig. 5 plots these 20 columns (faint grey lines around the curves), and
  how a(t) and b(t) arise, was not established.

## Paper

Shourav Pednekar, Ankita Jain, Olav Rune Godø, Nicholas C. Makris. "Rapid predator-prey balance
shift follows critical-population-density transmission between cod (Gadus morhua) and capelin
(Mallotus villosus)." *Communications Biology* 7, 1386 (2024).
[doi:10.1038/s42003-024-06952-6](https://doi.org/10.1038/s42003-024-06952-6) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC11522373).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Fig. 5c plots an areal consumption rate and a survived percentage of capelin against time, and
Fig. 5d the capelin-to-cod ratio. The legend:

> "Time series of c the number of capelin consumed per unit area, percent capelin survived in
> capelin shoal, and d capelin-to-cod population ratio." (Fig. 5 legend)

The estimates are made "using instantaneous wide-area population density measurements for each
species over time" (Methods, Estimated cod predation on capelin). The error bars are described as
deterministic:

> "Estimation error bars in Fig. 5c, d account for the uncertainty in capelin population density."
> (Methods, Estimated cod predation on capelin)

The upper bar assumes capelin densities above 0.4 capelin/m2 "have uniformly increased by 1
capelin/m2" after 05:35 CET; the lower bar "assumes no change in capelin densities from last
measurement at 05:35 CET". The Data availability section says:

> "Numerical source data for figures in the manuscript can be found in Supplementary Data 1 - 4."

Supplementary Data 4 (`MOESM6`) holds six sheets. Three are the subject here. Each has the header
`Relative time` in A1 and a label in B1 (`Areal consumption rate`, `Survived percentage`,
`Capelin-cod ratio`), then 241 rows (5 to 245 minutes after 05:20 CET, per the Fig. 5 axis) with 20
unlabelled value columns B:U. `Fig5c_consumptionrate.csv`, `Fig5c_survivedpercentage.csv` and
`Fig5d.csv` transcribe them with their sheet row. `Fig5a` and `Fig5b` (125 x 220 grids) and
`Fig5ab-xy-data` match no generator (see "Not explained").

## Finding

```matlab
rng(0)
zFig5d = randn(20,1);                         % draws 1-20
zSurv  = randn(20,1);                         % draws 21-40
zCons  = randn(20,1);                         % draws 41-60
% for every minute t = 5..245, with two numbers a(t), b(t) per row:
Fig5d(t,:)       = a_d(t) + b_d(t)*zFig5d';
Consumption(t,:) = a_c(t) + b_c(t)*zCons';
Survived(t,:)    = 100 - 16.2767*(a_c(t) + b_c(t)*zSurv');   % same a_c, b_c as consumption
```

- **Structure.** The 20 cells of a row are an exact affine image of 20 consecutive `randn` draws.
  The draws are the same in all rows of a sheet, so the 20 columns are one scaled vector, not 20
  series. a(t) is a smooth curve (consumption 0 to 3.125; survived 100 to 49.14; ratio 103.8 to
  35.4) and b(t) a small, smooth, signed scale.
- **Stream positions.** 0-19, 20-39 and 40-59 (0-based), back to back: one session drew them in
  turn. The workbook lists the sheets in the opposite order.
- **Rows without spread.** Rows t = 5 and t = 15 of both Fig. 5c sheets have 20 equal cells (b = 0).
  They fit any draws and are not counted. In Fig. 5c b changes sign at t = 15, so the 20 curves
  cross there. Per the Methods, 05:35 CET is the "last remotely measured" capelin density.
- **The paper does not say** that the 20 columns, or any sheet values, were simulated.

Run `python replay.py`. It fits a and b to each row, regenerates all 20 cells, and writes
`compare.csv`, `row_parameters.csv` and `compare_survived_from_consumption.csv`. It prints:

```
14380 of 14380 published cells (3 sheets x 20 columns, rows with b != 0) reproduced as a + b*z with MATLAB rng(0) randn draws 1-60; stage 2 reproduced 4780 of 4780.
```

Stage 1 reproduces 239 of 239, 239 of 239 and 241 of 241 varying rows (consumption, survived,
Fig5d), largest difference 5.1e-13. Two numbers are fitted per row of 20 cells, so 18 cells per
row are predicted. Stage 2 regenerates the survived sheet from the consumption sheet's a and b
and draws 21-40, with one constant k for all rows. `replay.m` prints the same count.

## Published vs generated values

Selected rows and columns (the full 14,460 pairs are in `compare.csv`). "Generated" is the fitted
row recipe's exact output, shown to six decimals; published and generated agree to 5e-13 or better
at every counted cell.

<table>
  <thead>
    <tr><th rowspan="2">sheet</th><th rowspan="2">time (min)</th><th colspan="2">column B</th><th colspan="2">column C</th><th colspan="2">column U</th></tr>
    <tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
  </thead>
  <tbody>
    <tr><td>Fig5c consumption</td><td>6</td><td>0.067264</td><td>0.067264</td><td>0.067117</td><td>0.067117</td><td>0.068547</td><td>0.068547</td></tr>
    <tr><td>Fig5c consumption</td><td>20</td><td>0.591140</td><td>0.591140</td><td>0.591830</td><td>0.591830</td><td>0.585094</td><td>0.585094</td></tr>
    <tr><td>Fig5c consumption</td><td>100</td><td>1.817883</td><td>1.817883</td><td>1.828029</td><td>1.828029</td><td>1.728998</td><td>1.728998</td></tr>
    <tr><td>Fig5c consumption</td><td>245</td><td>3.139804</td><td>3.139804</td><td>3.159960</td><td>3.159960</td><td>2.963216</td><td>2.963216</td></tr>
    <tr><td>Fig5c survived</td><td>6</td><td>98.891922</td><td>98.891922</td><td>98.924099</td><td>98.924099</td><td>98.932730</td><td>98.932730</td></tr>
    <tr><td>Fig5c survived</td><td>20</td><td>90.440627</td><td>90.440627</td><td>90.289005</td><td>90.289005</td><td>90.248333</td><td>90.248333</td></tr>
    <tr><td>Fig5c survived</td><td>100</td><td>71.328708</td><td>71.328708</td><td>69.099740</td><td>69.099740</td><td>68.501829</td><td>68.501829</td></tr>
    <tr><td>Fig5c survived</td><td>245</td><td>50.717838</td><td>50.717838</td><td>46.289578</td><td>46.289578</td><td>45.101716</td><td>45.101716</td></tr>
    <tr><td>Fig5d ratio</td><td>6</td><td>102.945804</td><td>102.945804</td><td>102.937131</td><td>102.937131</td><td>102.939919</td><td>102.939919</td></tr>
    <tr><td>Fig5d ratio</td><td>20</td><td>95.880590</td><td>95.880590</td><td>95.986444</td><td>95.986444</td><td>95.952415</td><td>95.952415</td></tr>
    <tr><td>Fig5d ratio</td><td>100</td><td>74.819942</td><td>74.819942</td><td>76.321845</td><td>76.321845</td><td>75.839031</td><td>75.839031</td></tr>
    <tr><td>Fig5d ratio</td><td>245</td><td>36.286096</td><td>36.286096</td><td>38.443522</td><td>38.443522</td><td>37.749979</td><td>37.749979</td></tr>
  </tbody>
</table>

## Supporting observations (`python checks.py`)

1. **Shape.** Each sheet has 241 rows (5..245 min in steps of 1) and 20 value columns, 4,820 cells.
2. **Rank 2.** The singular values of each 241 x 20 block beyond the second are below 2e-12 (sigma 3 /
   sigma 1 about 3e-16). After subtracting each row's mean, the block has rank 1.
3. **Negative control.** The same fit with each of the other 980 windows of 20 consecutive draws
   leaves a worst-row residual of at least 0.16 (consumption), 3.8 (survived) and 3.5 (Fig5d), against
   7e-15, 1e-13 and 5e-13 for the windows above.
4. **Survived = 100 - k x consumption.** (100 - a_survived) / a_consumption is 16.276703967 in every
   row t = 6..245, and b_survived / b_consumption is -16.276703967 in all 239 rows with a spread. The
   two sheets carry one set of a, b, but different draws.
5. **The draws.** The three windows (Fig5d, survived, consumption) have sample means of 0.66, -0.06
   and 0.05 and sample SDs of 1.48, 1.21 and 0.78.
6. **Text versus sheet.** The Results give "an areal consumption rate of 3.32 million-capelin/km2"
   after about four hours. The last consumption row has a = 3.125 and cells from 2.9031 to 3.3008; no
   cell equals 3.32. At 3.32 the survived percentage would be 45.96; the last survived row has a = 49.14.

## Not explained

- **a(t) and b(t).** The 723 fitted pairs are smooth functions of time, not generator output, and we
  did not identify how they were computed. In Fig. 5c b(t) vanishes at 05:35 CET and grows after
  it, which resembles an uncertainty that increases with time since the last measurement, but the
  paper describes the error bars as an upper and a lower deterministic estimate.
- **What the 20 columns are.** Possible neutral readings: perturbed copies drawn to show a band
  around each curve, a sensitivity analysis with random scale factors, or placeholders. The paper
  states none of them. Whether the faint grey lines around the curves in Fig. 5c, d are these
  columns was not checked.
- **The 3.32 figure** in the Results (check 6).
- **The screen's blocks.** It listed 226 (survived) and 228 (Fig5d) blocks and none for the
  consumption sheet; here 239, 241 and 239 varying rows reproduce.
- **Other sheets.** The screen tested 1,449 columns and rows of the workbook and flagged only the
  sheets above (`screen/run_meta.json`, 454 blocks at any tier, equal to the 226 + 228 listed). We
  did not try other transformations of `Fig5a`, `Fig5b` or `Fig5ab-xy-data`.

## Open checks

- Read the authors' code (Code availability: 10.5281/zenodo.13298961); it was not downloaded.
- Digitise Fig. 5c, d and test whether the grey lines follow the 20 columns.
- Run `replay.m` in MATLAB itself to confirm `randn` equals `matlab_randn_seed0.csv`.
- Ask what the 20 columns are (the authors have not been contacted).
- Compare with an earlier version of the work (a thesis or conference paper); none was searched for.

## Technical notes

- **The stream.** MATLAB's `randn` is a ziggurat transform of the Mersenne Twister stream and has
  no NumPy or Octave equivalent. `matlab_randn_seed0.csv` holds the first 1,000 values of
  `rng(0); randn(1000,1)`, exported from MATLAB R2026b (Update 1); `rng(0)` is the Mersenne Twister
  seeded with 5489. `replay.py` and `replay.m` under Octave read draws 1-60 from it.
- **Tolerance.** The cells carry 15 significant digits; a match is judged at 1e-9 absolute.
- **Labels.** The screen's kit labels a block by the row's first cell, the relative time, so its
  "row 20" is t = 20 (sheet row 17). `compare.csv` gives both.
  `randn`; the replay of this paper is the top-level `replay.py` and `replay.m`.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why
  the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '20' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B2 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '21' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B3 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '22' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B4 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '23' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B5 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '24' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B6 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '25' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B7 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '26' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B8 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '27' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B9 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '28' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B10 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '29' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B11 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '30' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B12 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '31' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B13 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '32' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B14 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '33' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B15 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '34' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B16 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '35' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B17 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '36' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B18 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '37' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B19 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '38' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B20 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '39' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B21 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '40' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B22 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '41' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B23 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '42' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B24 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '43' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B25 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '44' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B26 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '45' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B27 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '46' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B28 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '47' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B29 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '48' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B30 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '49' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B31 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '50' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B32 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '51' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B33 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '52' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B34 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '53' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B35 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '54' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B36 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '55' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B37 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '56' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B38 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '57' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B39 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '58' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F1B40 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5c_survivedpercentage], row '59' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 20–39 | — of 20 |
| F2B1 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '18' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B2 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '19' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B3 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '20' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B4 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '21' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B5 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '22' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B6 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '23' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B7 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '24' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B8 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '25' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B9 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '26' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B10 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '27' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B11 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '28' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B12 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '29' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B13 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '30' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B14 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '31' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B15 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '32' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B16 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '33' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B17 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '34' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B18 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '35' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B19 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '36' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B20 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '37' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B21 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '38' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B22 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '39' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B23 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '40' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B24 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '41' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B25 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '42' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B26 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '43' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B27 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '44' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B28 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '45' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B29 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '46' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B30 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '47' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B31 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '48' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B32 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '49' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B33 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '50' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B34 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '51' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B35 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '52' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B36 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '53' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B37 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '54' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B38 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '55' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B39 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '56' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |
| F2B40 | 42003_2024_6952_MOESM6_ESM.xlsx [Fig5d], row '57' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 0–19 | — of 20 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Fig5c_consumptionrate.csv`, `Fig5c_survivedpercentage.csv`, `Fig5d.csv` | the three sheets, transcribed (sheet row, relative time, columns B:U) |
| `matlab_randn_seed0.csv` | first 1,000 values of MATLAB `rng(0); randn(1000,1)` |
| `replay.py` | NumPy replay; writes the three files below; exits non-zero on any mismatch |
| `replay.m` | the same in MATLAB or GNU Octave |
| `compare.csv` | every cell: published, generated, diff, and whether it counts as evidence |
| `row_parameters.csv` | the fitted a and b of every row |
| `compare_survived_from_consumption.csv` | stage 2: survived sheet from the consumption sheet's a, b |
| `checks.py` | the supporting observations above |
| `screen/run_meta.json` | the detector's run record for this paper |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
octave --no-gui --quiet replay.m
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "This work was funded by Office of Naval Research and Institute of Marine Research, Norway."

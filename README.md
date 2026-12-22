# Reproducing data in "Free Energy Calculations Using the Movable Type Method with Molecular Dynamics Driven Protein–Ligand Sampling" with a random number generator

**Summary**

- Both standard-deviation columns of Supporting Information Tables S4–S12, "Standard Deviation (MOE-MT-amber)" and "Standard Deviation (MOE-MT-garf)" for the nine Merck-benchmark target sets, are reproduced: **582 of 582** claimed cells, at the printed 4 decimals.
- The recipe is one Mersenne Twister stream with seed 5489 (MATLAB's start-up stream): 9,233 draws skipped, then 50 + 50 draws per table. The amber SD is `2/9 * u1`; the garf SD is `(2/9 * u1 + 2/9 * u2 + 1/9) / 3`.
- The paper describes its standard deviations as estimated from "5 different sets of the 500 snapshots from the converged MD trajectories" (Methods). The MOE-MT protocols score docking poses and run no MD. The paper does not say how their standard deviations were obtained, or that any values were generated.
- One cell differs: Table S9, ligand 59 prints the amber SD that the recipe gives two rows further down, for ligand 62, whose amber cells are blank.

**Paper.** Wenlang Liu, Zhenhao Liu, Hao Liu, Lance M. Westerhoff, Zheng Zheng. "Free Energy Calculations Using the Movable Type Method with Molecular Dynamics Driven Protein–Ligand Sampling." *Journal of Chemical Information and Modeling* 2022, 62(22), 5645–5665. [doi:10.1021/acs.jcim.2c00278](https://doi.org/10.1021/acs.jcim.2c00278) · [Europe PMC](https://europepmc.org/article/PMC/PMC9709919).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article ([doi:10.1021/acs.jcim.2c00278](https://doi.org/10.1021/acs.jcim.2c00278), or [PMC9709919](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9709919/)) and download the second Supporting Information file, `ci2c00278_si_002.pdf`. Tables S4–S12 ("Free energy estimation results for the CDK8 set using the MOE-MT-amber, and MOE-MT-garf protocols", then C-Met, Eg5, Eg5_alternativeloop, HIF-2α, PFKFB3, SHP2, SYK and TNKS2) are on pages 24–35. The values are the fifth and sixth columns, "Standard Deviation (MOE-MT-amber)" and "Standard Deviation (MOE-MT-garf)", all 292 rows. `moe_mt_tables_S4_S12.csv` in this repository transcribes every column of these tables, with the page of each row, so you can check it against the PDF.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Journal-of-Chemical-Information-and-Modeling-2022-PMC9709919-10.1021--acs.jcim.2c00278-free-energy.git
   cd Journal-of-Chemical-Information-and-Modeling-2022-PMC9709919-10.1021--acs.jcim.2c00278-free-energy
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState`, whose stream has not changed between NumPy versions and equals MATLAB's `rand`. For `replay.m` you need GNU Octave or MATLAB.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Seed 5489 (Mersenne Twister), 9,233 draws skipped, then 50 + 50 draws per table.
     Table S4   CDK8                  33 ligands: 66 of 66 claimed SD cells reproduced
     Table S5   C-Met                 24 ligands: 48 of 48 claimed SD cells reproduced
     Table S6   Eg5                   28 ligands: 56 of 56 claimed SD cells reproduced
     Table S7   Eg5_alternativeloop   28 ligands: 56 of 56 claimed SD cells reproduced
     Table S8   HIF-2α                42 ligands: 84 of 84 claimed SD cells reproduced
     Table S9   PFKFB3                40 ligands: 78 of 78 claimed SD cells reproduced
     Table S10  SHP2                  26 ligands: 52 of 52 claimed SD cells reproduced
     Table S11  SYK                   44 ligands: 88 of 88 claimed SD cells reproduced
     Table S12  TNKS2                 27 ligands: 54 of 54 claimed SD cells reproduced
   Not claimed:
     S9 ligand 59, Standard Deviation (MOE-MT-amber): published 0.2028, generated 0.0858; prints the value generated for ligand 62 (draw 9765)
     S9 ligand 62, Standard Deviation (MOE-MT-amber): blank in the table
   582 of 582 claimed standard-deviation cells reproduced at the printed 4 decimals.
   ```
   Success is the last line `582 of 582 ...` and exit status 0. The script writes `compare.csv`: for every row, the published, generated (unrounded) and diff values of both columns.
5. **Check it by hand, without this repository's code.** Paste into a Python session with NumPy:
   ```python
   import numpy as np
   rs = np.random.RandomState(5489)           # MATLAB's start-up stream
   rs.random_sample(9233)                     # skip draws 0-9232
   u1 = rs.random_sample(50)                  # Table S4: 50 draws
   u2 = rs.random_sample(50)                  # and 50 more
   for j in range(4):                         # ligands 13-16
       print(f"{2/9*u1[j]:.4f}  {(2/9*u1[j] + 2/9*u2[j] + 1/9)/3:.4f}")
   ```
   It prints
   ```
   0.0464  0.0659
   0.1179  0.0850
   0.0187  0.0703
   0.0535  0.0847
   ```
   which are the first four rows of Table S4 (page 24, ligands 13, 14, 15 and 16): "Standard Deviation (MOE-MT-amber)" 0.0464, 0.1179, 0.0187, 0.0535 and "Standard Deviation (MOE-MT-garf)" 0.0659, 0.0850, 0.0703, 0.0847.
6. **The other language.** `octave --no-gui --quiet replay.m` (or `replay.m` in MATLAB) prints `582 of 582 claimed standard-deviation cells reproduced in MATLAB/Octave.`

## Tables

Tables S4–S12 of the Supporting Information give, for each ligand of the nine Merck KGaA target sets, the experimental ΔG, the binding free energy predicted by the MOE-MT-amber and MOE-MT-garf protocols, a standard deviation for each, and rescaled predictions. Each caption reads "Free energy estimation results for the <target> set using the MOE-MT-amber, and MOE-MT-garf protocols" (Supporting Information).

- **The protocol.** The article describes MOE-MT as "the MT ensemble scoring protocol challenged with MOE induced-fit docking poses" and says "Finally, 25 poses were passed to MTScoreE as landscape minima for ensemble scoring." (Methods). The protocol has no MD step.
- **Standard deviations.** The only description of how standard deviations were estimated is: "For each protein–ligand complex, 5 different sets of the 500 snapshots from the converged MD trajectories are selected for the estimation of error bars (standard deviations) and 90% confidence intervals." (Methods).
- **The file.** The article lists the file as "Free energy calculation results for CASF-2016 benchmark, rescale set, and Merck KGaA benchmark using cMD-MT-amber, cMD-MT-garf, CHMC-cMD-MT-amber, and CHMC-cMD-MT-garf protocols (PDF)" (Supporting Information).

No sentence in the article or in the Supporting Information says that the MOE-MT standard deviations were simulated, generated or set as placeholders. The article has no data availability statement.

## Finding

The complete program, in the order of the draws (MATLAB; in GNU Octave, load the start-up state first as `replay.m` does, because Octave's `rng('default')` is a different stream):

```matlab
rng('default');                     % MATLAB's start-up stream: Mersenne Twister, seed 5489
skipped = rand(9233, 1);            % draws 0-9232: not in these tables

% Tables S4-S12 of the Supporting Information, in order, and their number of ligands
tables  = {'S4 CDK8', 'S5 C-Met', 'S6 Eg5', 'S7 Eg5_alternativeloop', 'S8 HIF-2a', ...
           'S9 PFKFB3', 'S10 SHP2', 'S11 SYK', 'S12 TNKS2'};
ligands = [33 24 28 28 42 40 26 44 27];

for t = 1:9
  u1 = rand(50, 1);                 % 50 draws for this table
  u2 = rand(50, 1);                 % 50 more draws
  n  = ligands(t);
  sd_amber = 2/9 * u1(1:n);                                  % "Standard Deviation (MOE-MT-amber)"
  sd_garf  = (2/9 * u1(1:n) + 2/9 * u2(1:n) + 1/9) / 3;      % "Standard Deviation (MOE-MT-garf)"
  fprintf('Table %s\n', tables{t});
  for j = 1:n
    fprintf('%.4f  %.4f\n', sd_amber(j), sd_garf(j));          % printed to 4 decimals
  end
end
```

- **Distributions.** The amber SD is uniform on 0 to 2/9 (0.2222). The garf SD is the mean of three numbers: the amber SD, a second uniform value on 0 to 2/9, and 1/9. It therefore lies between 1/27 (0.0370) and 5/27 (0.1852). The published columns run from 0.0021 to 0.2213 and from 0.0404 to 0.1803.
- **Stream positions** (0-based). Table S4 takes draws 9,233–9,282 and 9,283–9,332, and each later table starts exactly 100 draws after the one before: S5 at 9,333, through to S12 at 10,033. The rows are used in printed order. Draws beyond a table's ligand count (for example 33–49 of S4's 50) are not printed.
- **Derived column.** The garf SD uses the unrounded draws. Computing it from the amber SD rounded to 4 decimals reproduces 266 of 292 cells, instead of 292.
- **Exceptions.** Table S9, ligand 59 prints 0.2028 in the amber column. The recipe gives 0.0858 there and gives 0.2028 to ligand 62, the second row below, whose amber ΔG, amber SD and amber rescaled cells are blank. Ligand 59's garf SD (0.0753) follows the recipe at its own row.
- The paper does not say these values were simulated.

How to run and check it: see "How to reproduce" above.

## Published vs generated values

The first two rows and the last row of each table, and the S9 rows discussed above, built from `compare.csv`, which has all 292 rows with unrounded generated values and differences. "Draw" is the 0-based stream position of `u1` (`u2` is 50 later).

<table>
  <thead>
    <tr><th rowspan="2">Table</th><th rowspan="2">Target</th><th rowspan="2">Ligand</th><th rowspan="2">draw</th><th colspan="2">Standard Deviation (MOE-MT-amber)</th><th colspan="2">Standard Deviation (MOE-MT-garf)</th></tr>
    <tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
  </thead>
  <tbody>
    <tr><td>S4</td><td>CDK8</td><td>13</td><td align="right">9233</td><td align="right">0.0464</td><td align="right">0.0464</td><td align="right">0.0659</td><td align="right">0.0659</td></tr>
    <tr><td>S4</td><td>CDK8</td><td>14</td><td align="right">9234</td><td align="right">0.1179</td><td align="right">0.1179</td><td align="right">0.0850</td><td align="right">0.0850</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S4</td><td>CDK8</td><td>45</td><td align="right">9265</td><td align="right">0.1763</td><td align="right">0.1763</td><td align="right">0.1233</td><td align="right">0.1233</td></tr>
    <tr><td>S5</td><td>C-Met</td><td>CHEMBL3402741_400</td><td align="right">9333</td><td align="right">0.0571</td><td align="right">0.0571</td><td align="right">0.0899</td><td align="right">0.0899</td></tr>
    <tr><td>S5</td><td>C-Met</td><td>CHEMBL3402742_23</td><td align="right">9334</td><td align="right">0.1614</td><td align="right">0.1614</td><td align="right">0.1562</td><td align="right">0.1562</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S5</td><td>C-Met</td><td>CHEMBL3402765_11-charged-pKa-8.1</td><td align="right">9356</td><td align="right">0.2157</td><td align="right">0.2157</td><td align="right">0.1246</td><td align="right">0.1246</td></tr>
    <tr><td>S6</td><td>Eg5</td><td>CHEMBL1077204</td><td align="right">9433</td><td align="right">0.0240</td><td align="right">0.0240</td><td align="right">0.0824</td><td align="right">0.0824</td></tr>
    <tr><td>S6</td><td>Eg5</td><td>CHEMBL1077227</td><td align="right">9434</td><td align="right">0.1531</td><td align="right">0.1531</td><td align="right">0.1301</td><td align="right">0.1301</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S6</td><td>Eg5</td><td>CHEMBL1096003</td><td align="right">9460</td><td align="right">0.1143</td><td align="right">0.1143</td><td align="right">0.0764</td><td align="right">0.0764</td></tr>
    <tr><td>S7</td><td>Eg5_alternativeloop</td><td>CHEMBL1077204</td><td align="right">9533</td><td align="right">0.1146</td><td align="right">0.1146</td><td align="right">0.0868</td><td align="right">0.0868</td></tr>
    <tr><td>S7</td><td>Eg5_alternativeloop</td><td>CHEMBL1077227</td><td align="right">9534</td><td align="right">0.1067</td><td align="right">0.1067</td><td align="right">0.0847</td><td align="right">0.0847</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S7</td><td>Eg5_alternativeloop</td><td>CHEMBL1096003</td><td align="right">9560</td><td align="right">0.0770</td><td align="right">0.0770</td><td align="right">0.1280</td><td align="right">0.1280</td></tr>
    <tr><td>S8</td><td>HIF-2α</td><td>1</td><td align="right">9633</td><td align="right">0.0077</td><td align="right">0.0077</td><td align="right">0.0864</td><td align="right">0.0864</td></tr>
    <tr><td>S8</td><td>HIF-2α</td><td>124</td><td align="right">9634</td><td align="right">0.0267</td><td align="right">0.0267</td><td align="right">0.1110</td><td align="right">0.1110</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S8</td><td>HIF-2α</td><td>84</td><td align="right">9674</td><td align="right">0.1561</td><td align="right">0.1561</td><td align="right">0.1365</td><td align="right">0.1365</td></tr>
    <tr><td>S9</td><td>PFKFB3</td><td>19</td><td align="right">9733</td><td align="right">0.1757</td><td align="right">0.1757</td><td align="right">0.1621</td><td align="right">0.1621</td></tr>
    <tr><td>S9</td><td>PFKFB3</td><td>20</td><td align="right">9734</td><td align="right">0.0300</td><td align="right">0.0300</td><td align="right">0.1095</td><td align="right">0.1095</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S9</td><td>PFKFB3</td><td>59</td><td align="right">9763</td><td align="right">0.2028</td><td align="right">0.0858</td><td align="right">0.0753</td><td align="right">0.0753</td></tr>
    <tr><td>S9</td><td>PFKFB3</td><td>60</td><td align="right">9764</td><td align="right">0.1617</td><td align="right">0.1617</td><td align="right">0.1297</td><td align="right">0.1297</td></tr>
    <tr><td>S9</td><td>PFKFB3</td><td>62</td><td align="right">9765</td><td align="right">(blank)</td><td align="right">0.2028</td><td align="right">0.1080</td><td align="right">0.1080</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S9</td><td>PFKFB3</td><td>70</td><td align="right">9772</td><td align="right">0.0046</td><td align="right">0.0046</td><td align="right">0.0904</td><td align="right">0.0904</td></tr>
    <tr><td>S10</td><td>SHP2</td><td>3</td><td align="right">9833</td><td align="right">0.1761</td><td align="right">0.1761</td><td align="right">0.1649</td><td align="right">0.1649</td></tr>
    <tr><td>S10</td><td>SHP2</td><td>4</td><td align="right">9834</td><td align="right">0.0887</td><td align="right">0.0887</td><td align="right">0.1112</td><td align="right">0.1112</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S10</td><td>SHP2</td><td>SHP836-2</td><td align="right">9858</td><td align="right">0.1189</td><td align="right">0.1189</td><td align="right">0.1410</td><td align="right">0.1410</td></tr>
    <tr><td>S11</td><td>SYK</td><td>CHEMBL3259820</td><td align="right">9933</td><td align="right">0.1949</td><td align="right">0.1949</td><td align="right">0.1413</td><td align="right">0.1413</td></tr>
    <tr><td>S11</td><td>SYK</td><td>CHEMBL3264994</td><td align="right">9934</td><td align="right">0.1668</td><td align="right">0.1668</td><td align="right">0.1420</td><td align="right">0.1420</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S11</td><td>SYK</td><td>CHEMBL3265037</td><td align="right">9976</td><td align="right">0.0058</td><td align="right">0.0058</td><td align="right">0.0582</td><td align="right">0.0582</td></tr>
    <tr><td>S12</td><td>TNKS2</td><td>1a</td><td align="right">10033</td><td align="right">0.0632</td><td align="right">0.0632</td><td align="right">0.0835</td><td align="right">0.0835</td></tr>
    <tr><td>S12</td><td>TNKS2</td><td>1b</td><td align="right">10034</td><td align="right">0.1508</td><td align="right">0.1508</td><td align="right">0.1050</td><td align="right">0.1050</td></tr>
    <tr><td align="center" colspan="8">&middot; &middot; &middot;</td></tr>
    <tr><td>S12</td><td>TNKS2</td><td>8f</td><td align="right">10059</td><td align="right">0.1810</td><td align="right">0.1810</td><td align="right">0.0979</td><td align="right">0.0979</td></tr>
  </tbody>
</table>

## Supporting observations (`python checks.py`)

1. **Ranges.** The 290 claimed amber SDs run from 0.0021 to 0.2213 and the 292 garf SDs from 0.0404 to 0.1803, inside the recipe's ranges (0 to 0.2222; 0.0370 to 0.1852). The 1,168 standard deviations of the MD-based protocols in Tables S13–S30 run from 0.0004 to 0.6799, and 216 of them are above 2/9.
2. **The multiplier.** `c * u` reproduces all 290 amber cells for c between 0.2222195 and 0.2222223. That interval contains 2/9 but not 0.2222, which reproduces 258 of 290.
3. **The garf column is built from the amber draws.** The unrounded recipe reproduces 292 of 292 cells; the rounded one 266. This explains why the two published columns are correlated (Pearson r = 0.730 over 290 rows).
4. **Table S9, ligands 59 and 62.** These are the values listed under Exceptions above. The value the recipe gives ligand 59 (0.0858) is printed nowhere in Table S9.
5. **Nothing else in these tables follows the seed-5489 stream.** At any offset in its first 60,000 draws and any linear scale, the amber SD columns correlate with the stream at |r| = 1.000000. The other 45 columns of Tables S4–S12 (experimental ΔG, predicted ΔG, rescaled values) reach at most |r| = 0.781. The 36 SD columns of the MD-based Tables S13–S30 reach at most 0.804.
6. **The MD-based standard deviations look different.** 582 of the 584 cMD-MT standard deviations (Tables S13–S21) are multiples of 0.0025, and 167 of the 584 CHMC-cMD-MT ones are. Only 16 of the 290 MOE-MT amber SDs are, close to the 1 in 25 expected by chance.

## No figure comparison

No figure in the article plots these standard deviations. Figure 2 shows error bars, but for the CASF-2016 benchmark and the MD-based protocols. The values are a table typeset in the Supporting Information PDF, so this repository has no overlay.

## Not explained

- **Draws 0–9,232.** Nothing in the article or the Supporting Information was found to use them. The automated screen tested 551 number sequences from the Supporting Information PDF against its seed index, and its only matches were the amber SD blocks of Tables S4–S12. The first 9,233 draws may have been used by other code run earlier in the same session.
- **The unused end of each 50-draw half.** Every table takes 50 + 50 draws but has 24 to 44 ligands, so the draws past its ligand count in each half are printed nowhere (for Table S4, the 34th to 50th draw of each half).
- **Table S9, ligand 59.** Why its amber SD equals the value generated for ligand 62 is not known. One possibility is that rows were rearranged after the values were generated. The article does not discuss the missing amber result for ligand 62.
- **The other columns** of Tables S4–S12 (experimental and predicted ΔG, rescaled values) and the standard deviations of Tables S13–S30 are not reproduced by the seed-5489 stream (observation 5), and the screen found no other generator for them.

## Open checks

- How the authors obtained the MOE-MT standard deviations, and whether the "90% confidence intervals" reported in the main-text Tables 2–4 for the MOE-MT protocols use them. Those tables are images in the article XML and were not checked here.
- No earlier version of this work (preprint or thesis) was looked for or compared.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-file screen, 2026-12-22).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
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
| F1B1 | ci2c00278_si_002.pdf [page 24], column 'p2 | `np.random.seed(5489)`, then `-1e-05 + 0.22224 * np.random.random_sample(9266)` | `rng('default')`, then `-1e-05 + 0.22224 * rand(9266, 1)` | 9233–9265 | 33 of 33 |
| F2B1 | ci2c00278_si_002.pdf [page 25], column 'p2 | `np.random.seed(5489)`, then `0 + 0.22222 * np.random.random_sample(9356)` | `rng('default')`, then `0 + 0.22222 * rand(9356, 1)` | 9333–9355 | 23 of 23 |
| F3B1 | ci2c00278_si_002.pdf [page 26], column 'p2 | `np.random.seed(5489)`, then `0 + 0.22221 * np.random.random_sample(9448)` | `rng('default')`, then `0 + 0.22221 * rand(9448, 1)` | 9433–9447 | 15 of 15 |
| F4B1 | ci2c00278_si_002.pdf [page 27], column 'p2 | `np.random.seed(5489)`, then `-1e-05 + 0.22224 * np.random.random_sample(9461)` | `rng('default')`, then `-1e-05 + 0.22224 * rand(9461, 1)` | 9448–9460 | 13 of 13 |
| F5B1 | ci2c00278_si_002.pdf [page 28], column 'p2 | `np.random.seed(5489)`, then `-1e-05 + 0.22224 * np.random.random_sample(9561)` | `rng('default')`, then `-1e-05 + 0.22224 * rand(9561, 1)` | 9538–9560 | 23 of 23 |
| F6B1 | ci2c00278_si_002.pdf [page 29], column 'p2 | `np.random.seed(5489)`, then `0 + 0.22223 * np.random.random_sample(9664)` | `rng('default')`, then `0 + 0.22223 * rand(9664, 1)` | 9633–9663 | 31 of 31 |
| F7B1 | ci2c00278_si_002.pdf [page 30], column 'p3 | `np.random.seed(5489)`, then `0 + 0.22222 * np.random.random_sample(9757)` | `rng('default')`, then `0 + 0.22222 * rand(9757, 1)` | 9733–9756 | 24 of 24 |
| F7B2 | ci2c00278_si_002.pdf [page 30], column 'p3 | `np.random.seed(5489)`, then `0 + 0.2223 * np.random.random_sample(9675)` | `rng('default')`, then `0 + 0.2223 * rand(9675, 1)` | 9664–9674 | 11 of 11 |
| F8B1 | ci2c00278_si_002.pdf [page 31], column 'p3 | `np.random.seed(5489)`, then `1e-05 + 0.22222 * np.random.random_sample(9852)` | `rng('default')`, then `1e-05 + 0.22222 * rand(9852, 1)` | 9833–9851 | 19 of 19 |
| F9B1 | ci2c00278_si_002.pdf [page 32], column 'p3 | `np.random.seed(5489)`, then `0 + 0.2222 * np.random.random_sample(9946)` | `rng('default')`, then `0 + 0.2222 * rand(9946, 1)` | 9933–9945 | 12 of 12 |
| F10B1 | ci2c00278_si_002.pdf [page 33], column 'p3 | `np.random.seed(5489)`, then `-2e-05 + 0.22225 * np.random.random_sample(9972)` | `rng('default')`, then `-2e-05 + 0.22225 * rand(9972, 1)` | 9946–9971 | 26 of 26 |
| F11B1 | ci2c00278_si_002.pdf [page 34], column 'p3 | `np.random.seed(5489)`, then `1e-05 + 0.22221 * np.random.random_sample(10057)` | `rng('default')`, then `1e-05 + 0.22221 * rand(10057, 1)` | 10033–10056 | 24 of 24 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `moe_mt_tables_S4_S12.csv` | Tables S4–S12 of the Supporting Information, every row and column, as printed |
| `md_tables_S13_S30.csv` | Tables S13–S30 (cMD-MT and CHMC-cMD-MT), every row and column, used by `checks.py` |
| `transcribe_tables.py` | writes both CSVs from `sources/ci2c00278_si_002.pdf` (PyMuPDF) |
| `replay.py` | regenerates both SD columns with NumPy and compares every cell; writes `compare.csv`; exits 1 on any mismatch |
| `replay.m`, `mt19937_seed5489_state.txt` | the same recipe in MATLAB / GNU Octave (Octave loads the seed-5489 state from the text file) |
| `checks.py` | observations 1–6 |
| `compare.csv` | per row: stream positions, and published, generated and diff for both SD columns |
| `requirements.txt` | `numpy`, and `pymupdf` for `transcribe_tables.py` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
octave --no-gui --quiet replay.m
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Acknowledgments). "Z.Z. acknowledges support from the National Natural Science Foundation of China (Grant No. 21903061). L.M.W. acknowledges being supported in part by the National Institute of General Medical Sciences of the National Institutes of Health under Small Business Innovative Research (SBIR) Award R44GM134781."

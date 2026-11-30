# Fission-Track-Age-Calculator
Calculates LA-ICP-MS fission track ages (mainly for apatite).

**Web app:** https://malcmcmreal.github.io/Fission-Track-Age-Calculator/

The web app (in [`docs/`](docs/)) is a browser version of the Simple GUI notebook. It runs the Python calculations and matplotlib figures in your browser through [Pyodide](https://pyodide.org), so there is no server and your data never leaves your computer. The maths is in one file, [`docs/ftcalc.py`](docs/ftcalc.py), which also runs in ordinary Python.

## Using the web app

1. **Data:** drop in a workbook (.xlsx; old .xls also works) that uses the template ([`docs/templates/Blank Sheet.xlsx`](docs/templates/Blank%20Sheet.xlsx), one sample per sheet), or try the example. Pick the sample (sheet). The metadata (sample, lab, standards, etchant…) is read from rows 2–3 and can be edited for the exports. Lab defaults to Melbourne Thermochronology.
2. **Grains:** include or exclude grains by clicking them, either here, in the grain table, or on the figure. Grains marked `Bad? = Yes` start excluded. Grains with no area, no U (lost or below LOD) or no U error are removed automatically, with the reason shown.
3. **Ages:** the central-age and pooled-error methods, whether the U error column is 2SE or 1SE, an optional ξ systematic error, the constants and ξ (with quick values for apatite, zircon and monazite; R is entered in µm, 7.17 µm by default, or estimated per grain or per sample from Dpar as R = l0/2 with l0 = 15.63 + 0.283·Dpar, or from a lab-measured L0 on a reference apatite), ξ calibrated on an age standard such as Durango instead of the absolute constants, the etchant, the rmr0/eCl models and the c-axis projection model. A box compares the result with the original sheet's methods.
4. **Plot:** five figures, all matplotlib:
   - **Summary:** the four-panel figure from the notebook. Ages are coloured by eU, eCl or Dpar, or any other variable.
   - **Radial:** a Galbraith radial plot with log, square-root or linear transformation and optional 2–4-component (or BIC “auto”) mixture models, ported from IsoplotR's `normal_mixtures()` (Galbraith & Green 1990). Hover a grain to project its age onto the arc.
   - **Distribution:** detrital-geochronology style. *This sample*: adaptive KDE (Botev 2010 bandwidth, Abramson 1982 adaptive kernels, as IsoplotR; checked against a port of Botev's code) with labelled peaks, optional histogram/PDP, mixture components or the minimum age, a rug coloured by any grain variable (e.g. eU, Dpar), and a cumulative age distribution with ±1σ bars. *All samples*: stacked KDEs with a common (median) bandwidth, labelled with n and central age.
   - **X–Y:** any two grain variables, e.g. age against eU.
   - **Lengths:** the track-length histogram (lab style: stepped bars, dashed mean, count and relative frequency, orange KDE, bins optionally coloured by Dpar, angle, rmr0 or z-depth), length against angle to the c-axis, and a second row with **c-axis projected lengths** (Ketcham et al. 2007a). Click a track in an angle panel to remove it or add it back.

   Hover over a point to see the grain. Click it to exclude or include it; “Show removed grains” hides or shows them.
5. **Style:** figure size, font size, title, ticks, marker size and colours.
6. **tTHist:** writes a complete **QTQt input file** (QTQt 5.4 guide, Appendix 1) for the current sample, or a zip with one per sample, ready for *File → Open* in QTQt. Controls:
   - annealing model code (105 Ketcham 2007, 100 Ketcham 1999, 102, 1);
   - composition (Dpar, Cl wt% or rmr0) and whether QTQt samples its error;
   - initial length code and value;
   - lengths as length + angle for QTQt to project (+1), angles unused (−1), length only (0), or this app's projected lengths (2), with Dpar per length;
   - Cf irradiation and etchant code (5.5 M = 0, 5 M = 1; read from the sheet by default);
   - present-day temperature and time–temperature constraint boxes;
   - X, Y, Z (from Lat/Long/Elevation unless typed in), and central or pooled age for the age line.

   Removed grains and lengths are left out. QTQt only reads EDM counts, so each grain is written as Ns with an equivalent Ni = K·U·A/(2ξ), where ζ·ρd = K. This is the same idea as QTQt's own *Convert ICPMS to Ni_eq*, but the Ni come from U and area rather than from the rounded age, so zero-track grains are kept. QTQt's age equation, t = ln(1 + λ·ζ·ρd·Ns/(2Ni))/λ, then gives back every single-grain age exactly (checked to 1e-6 %).

   K is fitted so that 1/Ni stands in for (σU/U)². QTQt's single-grain errors then match this app's (median within 0.2 % for OKU-21, -22, -23). ζ is arbitrary (350 by default; ρd is derived), and Nd = 1e9 makes the dosimeter term negligible. The tab shows the reproduced-age and error checks and a preview of the file.
7. **Export:**
   - Figures as PDF, SVG or PNG.
   - The summary workbook, laid out like the notebook export, with sheets for removed grains, variables, settings, the single-grain body, raw lengths and a QTQt copy-paste sheet.
   - CSVs of the single-grain ages, the lengths, and this sample's one-row pooled summary.
   - A `pooled_age_summary.csv` for every sample in the workbook.
   - An **IsoplotR session file** (`.json`) and an IsoplotR CSV for R (see below).
   - An **EarthBank upload workbook** for the whole suite, made by filling the FT Datapoint template v2026-11-04 ([`docs/templates/EarthBank_FTDatapoint_template.xlsx`](docs/templates/EarthBank_FTDatapoint_template.xlsx)). It is written only once, after every sample has been calculated, with each sample's own grain and length removals and metadata edits.
     - *FT Datapoints*, one row per sample:
       - N, area, ρs, Ns, U ± SD, and Dpar ± SE with its count;
       - rmr0/κ (κ = 1.04 − rmr0) and the rmr0 equation;
       - P(χ²) and dispersion (0–1);
       - mean (± SE), central and pooled ages, all ±1σ;
       - MTL, its SE and SD, and the number of tracks;
       - etchant, etch time and etch temperature;
       - R, λ (Jaffey et al. 1971), λf (Holden & Hoffman 2000; Spadavecchia & Hahm 1967 if 8.46e-17), q and Cf irradiation;
       - the age equation: "Absolute Dating via Direct U Determination", or "Zeta-Calibration…" if ξ was calibrated. In that case ζ = 2ξ (yr cm², Vermeesch 2017 Eq. 7) replaces R, λf and q.

       The age comment gives the method and the removed grains with their reasons.
     - *FTCountData* and *FTSingleGrain*: the grains in the age. U errors are typed as 1 standard error (half the 2SE input) and ages as 1σ. Removed grains are optional, listed with a comment.
     - *FTLengthData*: the lengths in the MTL. The sheet's Type column is mapped T → TINT, C → TINCLE, S → Semi-track; anything else gets the default.
     - *FTBinnedLengthData*: 1 µm bins of the unprojected lengths.
     - *Datapoint Props* is left empty.

     Every number is rounded to the precision in EarthBank's field table (FTDataPoint_Tables), except ages and the MTL SD, which are given to 2 decimal places. For example: ages 0.01 Ma, Dpar 0.01 µm, rmr0 1e-5, area 1e-9 cm², dispersion 0.01. Any value with more digits than the field length allows is reported after export. For ρs (8, 6) that is every real density, so the table probably intends something else there.

     Lab, analyst, date and etch conditions come from each sheet's metadata. Lab defaults to Melbourne Thermochronology (the template's "Thermochronolgy" spelling is corrected on reading) and can be edited per sheet. Instrument, ORCID, funding, DOI, batch, mount, counting method and software, and the default track type are set in the export tab. Lab and instrument must match EarthBank's registered names.
8. **IsoplotR export** (Export tab): the current sample as an IsoplotR session file (`.json`). In IsoplotR (online or local GUI), click **Open**, choose the file, then **PLOT**. Everything is converted:
   - fission tracks, LA-ICP-MS (format 2), radial plot;
   - U errors given at 2σ with `ierr = 2` (the 1σ used here is doubled, whatever the sheet's 2SE/1SE setting);
   - counted area cm² → µm²;
   - ζ = 200·ξ (IsoplotR works in Ma, µm² and ppm), with any ξ systematic error as its 2σ uncertainty;
   - spot size from the metadata (30 µm if blank);
   - grains you excluded stay in the table but are marked `x` in `(omit)`; grain IDs go in `(comment)`.

   The same data as a CSV runs in R with `read.data(f, method = "fissiontracks", format = 2, ierr = 2)`.

eU is always U + 0.238·Th + 0.0012·Sm (ppm), 1σ in quadrature; the equation is listed with the others under “Method & equations”.

Settings are remembered in the browser.

To publish: in the repository's **Settings → Pages**, deploy from the `main` branch, folder `/docs`.

## Method review

The notebook (`age_calculation.py`, `plotting.py`, `Simple_GUI.ipynb`) was checked against Vermeesch (2017) and the IsoplotR source code (`fissiontracks.R`, `central.R`), which is the reference implementation of that paper.

### What agrees with Vermeesch (2017) / IsoplotR

- **Single-grain ages and errors.** The ξ form t = ln(1 + λ ξ ρs/U)/λ is the same as IsoplotR's LA-ICP-MS equation with ζ<sub>icp</sub> = 2ξ. Its 1σ is t·√(1/Ns + (σU/U)²).
- **Zero-track grains.** The code (not the README) uses ρᵢ = U/(A σU²) and Nᵢ = (U/σU)² with the +½ correction, exactly as IsoplotR's `ICP_age()` does. A test grain gave the same age and error to 16 digits.
- **χ².** It is computed on log ages, the same as IsoplotR's `central.default()`.
- **Central age.** The original Newton–Raphson routine solves Galbraith (2005) eq. 6.9, Σw²(z−μ)² = Σw. IsoplotR solves the same equation for LA-ICP-MS data, so for normal data the two agree. On the example sheets they give 100.24 ± 10.64 Ma (45.5%), 41.60 ± 3.84 Ma and 58.78 ± 4.92 Ma.

So the method is right for LA-ICP-MS data. The problems are in the implementation.

### Errors found and what the web app does

| # | Problem in the notebook | Effect | Web app |
|---|---|---|---|
| 1 | `CentralAge` Newton–Raphson: the step is computed in σ² but applied to σ, there are fixed iteration counts, and the `si/mu > 100` guard breaks when ln(age) < 0 | Returns **NaN for samples younger than ~1 Ma**. Dispersion and error are off by up to ~15% when dispersion is above ~100%. Some small, overdispersed samples get 0% dispersion when the true value is ~12% (52 of 400 synthetic datasets differed from IsoplotR) | Same equation solved by bisection on log σ, so it always converges and matches IsoplotR. The old routine stays available as “Original sheet” for comparison |
| 2 | `CentralAge_simplified` does not nest the μ and σ loops, so it is not the same algorithm | EX2: 35.8 ± 42.3 Ma instead of 41.6 ± 3.8 Ma | Removed |
| 3 | `CentralAge_KDE` returns the global `Central_age`/`Central_age_1sigma` from an earlier run, not its own values. Its age grid stops at the pooled age, and the bandwidth is fixed | The “KDE ± IQR” option reports stale numbers, and its peak can never be older than the pooled age | Removed as a “central age”. KDE and PDP are now a plot (Distribution) |
| 4 | Pooled-age 1σ is a weighted scatter of the single-grain ages (`prelim_age` uses the mean age instead of the pooled age) | This is not a counting error. It mixes overdispersion into the pooled error (EX1: 12.0 Ma against 5.9 Ma) | Default is t·√(1/ΣNs + Σ(Aσᵤ)²/(ΣUA)²). The old method is an option |
| 5 | For zero-track grains the reported ρs is set to ρᵢ | The table shows a ρs that is not a track density | ρs = Ns/A (0) |
| 6 | The template's columns are `U_2std`/`Th_2std`/`Sm_2std` but the code reads `U_2SE` etc. | `KeyError` with the current Blank Sheet. If “2std” really is 2SD of the signal rather than 2SE, every single-grain error is overstated | Either name is accepted. A setting says whether the column is 2SE (halved) or 1SE |
| 7 | “Equivalent to IsoplotR ζ” printed ξ·2·10⁶ | IsoplotR works in Ma with U in ppm and A in µm², so ζ = 200·ξ ≈ 4.335·10⁵ for the default constants. The printed value is wrong (display only). In IsoplotR, enter the U errors as 2σ (`ierr = 2`) | Correct value shown and written to the Variables sheet |
| 8 | The length histogram edges `[0,1,2,4,5,…]` miss 3 µm. `lengths_summary[3]` and `[4]` both return the (2,4] bin. `Bad?` lengths are not excluded, and “Var” is actually the SE | The 2–3 and 3–4 µm counts are wrong (double counted) | 1 µm bins from 0–20 µm. Lengths marked bad can be left out. Labelled SE |
| 9 | rmr0 from Dpar is not capped | **Correction:** an earlier version of this review called this an error. Ketcham et al. (1999, Fig. 7b) and (2007b, Fig. 6b) both draw their Dpar curves above 0.84 for small Dpar (≈0.85–0.86 at 1.5 µm), and fitted rmr0 reaches 0.857 (HS apatite, 2007b Table 5a), so the uncapped values are as published | Uncapped by default; an optional 0.84 cap remains |
| 10 | eU error adds the U, Th and Sm errors linearly | Overstates the eU error | Added in quadrature |
| 11 | The `g` (geometry) widget is never used in ξ | None (misleading) | Removed |
| 12 | `prelim_age` raises `NameError` if the Th or Sm column is empty | Crash | Missing Th or Sm are treated as 0 for eU |
| 13 | README typos: σ[t₀] had the bracket squared, and ρᵢ was written as (C_U/A)·σ² | Docs only (the code was right) | Fixed below |
| 14 | ξ uses M(²³⁸U) = 238.051 with [U] from NIST 612, which is **total** U | Only 99.27% of U atoms are ²³⁸U. IsoplotR's absolute ζ uses M(U)·(1+²³⁸U/²³⁵U)/(²³⁸U/²³⁵U) = 239.757 g/mol. Ages are ~0.72% too young (OKU-22: 592.0 → 596.1 Ma) | Option “[U] is total U”, off by default so results match earlier work |

### Check against IsoplotR on real data (OKU-21, -22, -23)

These were calculated with U errors as 2SE, the `Bad? = Yes` grains having no area. They were compared with a line-by-line port of IsoplotR's `ICP_age`, `pooled_age`, `central.default` and `continuous_mixture`, using ζ = 200·ξ:

| Sample | n | Central age (web app = IsoplotR = original notebook) | Dispersion | χ², P(χ²) | Pooled age: web app = IsoplotR | Pooled age: original notebook |
|---|---|---|---|---|---|---|
| OKU-21 | 33 | 664.73 ± 30.04 Ma | 20.3% | 87.0, 0.0% | 664.56 ± 17.65 Ma | 664.56 ± 28.60 Ma |
| OKU-22 | 35 | 592.00 ± 16.54 Ma | 8.7% | 46.4, 7.7% | 588.22 ± 13.63 Ma | 588.22 ± 16.20 Ma |
| OKU-23 | 32 | 481.01 ± 15.37 Ma | 8.9% | 50.5, 1.5% | 477.42 ± 12.70 Ma | 477.42 ± 17.49 Ma |

Single-grain ages agree to machine precision. The only difference from IsoplotR is the original pooled-age 1σ (item 4).

IsoplotR's built-in *absolute* ζ for apatite (format 3) uses L = 16.2 µm, d = 3.22, λf = 8.5·10⁻¹⁷ and the total-U correction. It gives ζ = 3.862·10⁵, about 11% lower than 200·ξ, so ages about 10% younger (OKU-22: 529.9 Ma). That gap comes from the choice of constants, mostly R = 7.17 µm against L/2 = 8.1 µm. Neither is an error. This is why a check against Durango (31.44 Ma) matters.

### What the core literature adds (papers reviewed 30 Nov 2026)

Implemented from the papers:

- **ξ calibration on an age standard** (Vermeesch 2017; IsoplotR `set.zeta`): Ages tab → “ξ from: age standard”. Load your Durango sheet, enter 31.44 ± 0.09 Ma (1σ), click calibrate; the value is kept for unknowns and its uncertainty is used as the ξ systematic error. This removes the R/q/λf/U-standard bias that otherwise has to be assumed.
- **Lab-calibrated initial length** (Ketcham et al. 2009): R = l0/2 with l0 = L0<sub>lab</sub> + 0.283·(Dpar − Dpar<sub>ref</sub>), i.e. your own induced L0 on a reference apatite shifted with the Carlson et al. (1999) slope. With 14.34 µm (= 2 × 7.17) at your Durango Dpar this keeps the lab calibration but lets R vary with kinetics, instead of adopting Carlson's absolute l0 (which makes ages ~10% younger).
- **Minimum age model** (Galbraith 2005 §6.11; port of IsoplotR `min_age_model`, 3 parameters), checked against SciPy's L-BFGS-B on the same likelihood (identical optimum).
- **BIC caution** (Vermeesch 2018): automatic peak counts grow with n; a fixed k or the minimum age model is preferred.
- **Radial centre for linear / square-root plots** = weighted mean (Galbraith 1990; RadialPlotter Eq. 4); log keeps the central age (IsoplotR). The arcsine transformation needs real induced counts, so it is not offered for LA-ICP-MS (IsoplotR also restricts it to EDM).
- **HeFTy import files** (HeFTy 1.8 manual A.4/A.5): LAICPMS-ratio age file ([U] as Pcorr, ζ = 2ξ) and length/angle/Dpar file; Dpar converted to 5.5 M because HeFTy's Dpar calibration is only valid for 5.5 M, 20 s, 21 °C (manual §3.2.2). The ζ = 2ξ equivalence is inferred from the manual's example (≈34.5 Ma), so check one sample in HeFTy.
- **QTQt paste blocks** (QTQt 5.4 guide p.11–12): “Ns age 1σ Dpar” and “length angle Dpar”; QTQt's own *Convert ICPMS to Ni_eq*. QTQt's etchant default is 5 M (code 1) – choose 5.5 M (code 0) for Melbourne data.

Validation against published results:

- **Vermeesch (2017) data set 2** (Durango + Mount Dromedary, ζ = 342 ± 23): 2-component log mixture gives 31.15 ± 2.27 and 102.9 ± 8.0 Ma (ζ error added in quadrature) vs published 31.3 ± 2.3 and 104.4 ± 8.1 Ma; BIC selects k = 2.
- **Mixture-model uncertainties** equal the inverse numerical Hessian of the log-likelihood to all printed digits.
- **c-axis projection**: Ketcham et al. (2007a) Fig. 5 contours reproduced only with s₀ = (π/2)/exp(l<sub>c,alr</sub>s₁).

Confirmed, no change needed: zero-track handling (Vermeesch 2017 Eqs. 14–18); χ² on internal errors only (Vermeesch 2017 §6); Dpar 5.0 → 5.5 M conversion (Ketcham et al. 2007b); eCl inversions of Ketcham et al. (1999, Fig. 7a) and (2007b, Fig. 6a); l0(Dpar) = Carlson et al. (1999) Eqs. 1–2.

Noted, not implemented: multi-spot U averaging (Vermeesch 2017 Eqs. 9–13; the template has one U per grain); the paper's pooled age uses the area-weighted log-mean U (Eq. 19) while IsoplotR's code (and this app) use the arithmetic area-weighted mean – the difference is small; rmr0 from full EMP composition (Ketcham et al. 2007b Eq. 11, needs Ketcham 2015 stoichiometry, which needs a full analysis rather than Cl wt% alone). The remaining papers ((U-Th)/He averaging and HelioPlot, α-emitting inclusions, zircon damage, HeFTy vs QTQt, AFTSolve, transdimensional inversion) concern other systems or thermal-history modelling and don't change these calculations.

### Other methods worth considering

- **ζ calibration against an age standard.** Instead of an absolute ξ (R, q, λf and the U standard all carry bias), IsoplotR can fit ζ<sub>icp</sub> to Durango or Fish Canyon grains (`set.zeta`). Calibrating ξ against your Durango measurements would remove that systematic bias. Until then, the optional “ξ syst. error (%)” adds it to the pooled and central age errors.
- **Several laser spots per grain.** IsoplotR averages the log-U of multiple spots and scales the variance by spot area over counted area (`get_UsU`). The template has one U per grain. If you start using several spots, this is worth adding.
- **Low-track grains.** The log-age random-effects model treats ln t as Gaussian with s² = 1/Ns + (σU/U)², which is poor for grains with only a few tracks. Vermeesch (2017) applies the EDM-equivalent counts only to zero-track grains, and that is what IsoplotR and this app do. For very low-ρs samples, a useful check is to put every grain into EDM-equivalent counts and use Galbraith's binomial central age.
- **c-axis projection** (added; see also the literature section above): Ketcham et al. (2007a) Eqs. 1a, 1b and 2 with Table 1 parameters (Carlson 1999 for 5.5 M HNO₃, Barbarand 2003 analyst 1 for 5.0 M; analyst 3 selectable). The paper prints s₀ = π/exp(l<sub>c,alr</sub>s₁); its Fig. 5 model contours (bends at ≈30° and ≈49° for l<sub>c</sub> = 10 and 11 µm, analyst 1) and the stated onset of accelerated length reduction at l<sub>c</sub> ≈ 13 µm only match **π/2**, which is what is used. Each track is projected to the l<sub>c</sub> whose model curve passes through (l, φ).
- **Initial length from Dpar** (added): Carlson et al. (1999) Eqs. 1–2, l0,m = 15.63 + 0.283·Dpar and l0,c,mod = 16.10 + 0.205·Dpar (µm), calibrated on 15 apatites etched 20 s in 5.5 M HNO₃ at 21 °C. There is no 5.0 M version; 5.0 M Dpar is converted to its 5.5 M equivalent (0.9231·Dpar + 0.2515) first. Using R = l0/2 instead of 7.17 µm makes ages ~10% younger for Dpar ≈ 1.4 µm. Note Carlson et al. measured TINTs and Cf-irradiated their Durango etch series, and their Durango points sit above Eq. 1 (their Fig. 2), so l0 from this calibration is longer than the 14.34 µm (2 × 7.17) the lab uses.
- **Not included yet:** the minimum age model.

### References
Galbraith (1990) *Nucl. Tracks Radiat. Meas.* 17, 207–214 · Galbraith (2005) *Statistics for Fission Track Analysis* · Hasebe et al. (2004) *Chem. Geol.* 207, 135–145 · Ketcham et al. (1999) *Am. Mineral.* 84, 1235–1255 · Ketcham et al. (2007) *Am. Mineral.* 92, 799–810 · Vermeesch (2017) *Chem. Geol.* 456, 19–27 · Vermeesch (2018) IsoplotR, *Geosci. Front.* 9, 1479–1493.

---

# Equations (original notes)


## Calculating Single Grain Ages

Single grain fission track ages in the FTAC are calculated as described by Hasebe (2004).
 
The general age equation is:
$$D_t=\frac{\lambda_f}{\lambda_d}N_{238}\Big[e^{\lambda_Dt}-1\Big]$$
Where $D_t$ is the number of decay events of 238U for time $t$ in a unit volume, $\lambda_f$ is the spontaneous 238U fission decay constant, $\lambda_d$ is the 238U total decay constant (essentially just the alpha-decay constant), $N_{238}$ is the number of 238U atoms in a unit volume, and $t$ is the apparent fission track age in years.

However, because the number of decay events is record by the observed spontaneous track density:

$$\rho=\frac{\lambda_f}{\lambda_d}N_{238}\Big[e^{\lambda_dt}-1\Big]Rq$$
Where $\rho$ is the spontaneous track density (defined as $\rho=N_s/A$ where $N_s$ is the number of counted tracks of unit area $A$) , $R$ is the etchable track range of a fission fragment (generally taken as half the confined track length), and $q$ is the detection efficiency---an etchant factor defined as the fraction of etched fission tracks intersecting the counting surface that are accounted for by the system. $N_{238}$ is calculated by using the content of uranium collected by the LA-ICP-MS following:

$$N_{238} = \frac{No \ C_U \ d}{M_{238U}}$$
Where $No$ is Avogadro's number, $C_U$ is the concentration of 238U (ppm) as measured by the ICP-MS, $d$ is the density of the mineral (apatite), and $M_{238U}$ is the atomic mass of 238U.

The final equation with respect to time becomes:
$$t=\frac{1}{\lambda_d}\ln\Bigg[1+\lambda_d \ \xi \ \frac{\rho}{C_U}\Bigg] \ \Longrightarrow \ \xi=\frac{M_{238U}}{\lambda_{f} \ No \ d \ R \ q}$$
Where, $M_{238U}$ is the atomic mass of 238U, $No$ is Avogadro's number, $d$ is the density of the mineral, $R$ is the etchable range of one fission fragment (generally taken as half the confined track length $l_0/2$), and $q$ is the detection efficiency factor.  Where the aggregate factor $\xi$ is made up of $M_{238U}$, $\lambda_{f} $, $No$, $d$, $R$ and $q$ previously defined variables.

To calculate the single grain age standard error ( $\sigma\left[t\right]$ ):
$$\sigma\left[t\right] = t\sqrt{\frac{1}{N_s}+\left[\frac{\sigma[C_U]}{[C_U]}\right]^2}$$
Where, $N_s$ is the counted track density at the mineral surface $\sigma[C_U]$ is the propagated uncertainty of the 238U measurement and $C_U$ is the 238U measurement.

It becomes apparent in the age equation that when the track count $N_s$ = 0, the age is mathematically not resolvable. However, this is not true geologically and has been referred to as the "zero tracks" problem (e.g., Vermeesch, 2017).  In the past, for External Detector Method dating, one could add a half count (0.5) to the spontaneous and induced tracks to solve the problem. For the LA-ICP-MS dating method, the concentration of U is measured directly and does not require an induced track count; therefore this simple solution does not work. The solution to this problem is beyond the scope of this github, however it effectively relies on recasting the LA-ICP-MS age equation into an "EDM-like" form, the full details of which can be found in Vermeesch, (2017). Here a simplified version has been developed using $\xi$ over $\zeta$ and assuming: 1) There are no uncertainties associated with $\xi$ and 2) The grains a homogenous in 238U implying that one laser spot per grain is sufficient. This would not be used until later steps in the FTAC however it's better to introduce it now alongside the "normal" age equation.

Here, what the FTAC does in later steps is use a simple "if" statement to divert the single grain age equation from the one described above to the one described in Vermeesch (2017) if the track density $N_s$ is = 0.

The single grain age equation then becomes as follows when $N_s=0$
$$t_0=\frac{1}{\lambda_d}\ln\Bigg[1+\lambda_d \ \xi \ \rho_i \frac{N_s + 0.5}{N_i + 0.5}\Bigg]$$
Where $t_0$ is the single grain age for 0-track grains and $N_i$ is the EDM-like induced track count (calculated below).

$\rho_i$ converts the (log)normal distributed 238U measurement into a Poisson distributed EDM-like equivalent induced count over area $A$:
$$\rho_i=\frac{C_U}{A \ \sigma[C_U]^2}$$

And $N_i$ is simply:
$$N_i=\Bigg[\frac{C_U}{\sigma[C_U]}\Bigg]^2$$

Finally, in order to calculate the single grain age uncertainties associated with zero-track grains ( $\sigma\left[t_0\right]$ ), assuming there's no error associated with $\xi$:
$$\sigma\left[t_0\right]=t_0\sqrt{\frac{1}{N_s+0.5}+\frac{1}{N_i+0.5}}$$

## Calculating Pooled and Central ages

Equation used to calculate the AFT pooled age modified after Donelick (2005), Hasebe (2004):
$$t_{pooled} = \frac{1}{\lambda_d} \ln\Bigg[1 + \xi \lambda_d \frac{ \sum\limits_{j}^{n} N_{sj}} { \sum\limits_{j}^{n} C_{Uj} A_j}\Bigg]$$


And to then calculate 1-sigma error, rearranged after Hasebe (2004):
$$\sigma_{pooled} = \frac{\sqrt{\sum\limits_{j}^{n}\Big[t_j - t_{pooled}\Big]^2 f(t_k)}}{\sqrt{n-1}}$$

Where $n$ is the number of grains counted in total and $f(t_k), f(t_j)$ are calculated as follows:
$$f(t_k) = \frac{f(t_j)}{\sum\limits_{j}^{n}f(t_j)}$$

and
$$f(t_j) =\Bigg[\frac{1}{\sqrt{2\pi} \Big(\frac{ \sigma\left[t_j\right]}{t_j}\Big)}\Bigg]$$


Following the calculation of the pooled ages and pooled age errors, the commonly used $\chi^2$ is calculated after Vermeesch (2017).

$$\chi^{2}_{stat} = \sum\limits_{j}^{n}\Big(\frac{z_j}{s_j}\Big)^2 - \frac{\Big[\sum\limits_{j}^{n} \Big(\frac{z_j}{s_j^2}\Big)\Big]^2}{\sum\limits_{j}^{n}\Big(\frac{1}{s_j^2}\Big)}$$

where
$$z_j = \ln\Big({t_j}\Big)$$

and
$$s_j =\frac{\sigma\left[t_j\right]}{t_j}$$


To calculate probability of null hypothesis given $\chi^2$ value (the $P(\chi^2)$ ), the FTAC takes use of a python package from scipy. The output is in percentage: 
$$P(\chi^2) = stats.chi2.sf(\chi^2, n-1)100$$



The central age is calculated after Galbraith (2005) using the Newton-Raphson method of approximation. The included script to calculate the central age is included in age is included in the files. The script was adapted from a VBA script previously developed for use in our lab by Christian Seiler.

## Estimating rmr0 from Dpar, calculating eCl

The FTAC will attempt to estimate the rmr0 from the measured Dpar values either by way of Ketcham (2007) or by Carlson (1999), Ketcham (1999) depending on multiple selections in step 2); a combination of the etchant used and the preferred model.

Estimated using the Ketcham (2007) For apatites etched with 5.0M HNO3:
$$r_{mr0D_{5.0}} = 0.84\left[\frac{4.58-(0.9231D_{par} + 0.2515)}{2.98}\right]^{0.21}$$

Estimated using the Carlson (1999), Ketcham (1999) For apatites etched with 5.0M HNO3:
$$r_{mr0D_{5.0}} = 1-exp\Big[0.647\left[(0.9231D_{par}+0.2515)-1.75\right]-1.834\Big]$$

Estimated using the Ketcham (2007) For apatites etched with 5.5M HNO3:
$$r_{mr0D_{5.5}} = 0.84\left[\frac{4.58-D_{par}}{2.98}\right]^{0.21}$$


Estimated using the Carlson (1999), Ketcham (1999) For apatites etched with 5.5M HNO3:
$$r_{mr0D_{5.5}} = 1-exp\Big[0.647(D_{par}-1.75)-1.834\Big]$$

The FTAC will estimate rmr0 from Dpar for both the FT Age results and FT length results. Estimating rmr0 for the age results is useful for comparison when rmr0 is measured by EPMA directly. For the length results, estimating rmr0 becomes crucial for modeling if rmr0 is measured directly for the age results yet not for the length results. 

Individual single grain rmr0's are normally calculated following one of two models.

The rmr0 model after Carlson (1999):

$$r_{mr0} = \Big[0.027 + 0.431\left|Cl-1\right| + 0.107 \left|OH-1\right| - 1.01Mn - 2.67Fe - 0.144Others\Big]^{0.25}$$
Where $Others$ is the sum of all cation substitutes except for Mn and Fe.

The rmr0 model after Ketcham (2007):
$$r_{mr0} = \Big[-0.0495 - 0.0348F + 0.3528\left|Cl-1\right| + 0.071 \left|OH-1\right| - 0.8592Mn - 1.2252Fe - 0.1721Others\Big]^{0.1433}$$
Where $Others$ is the sum of all cation substitutes except for Mn and Fe.

The FTAC does not calculate rmr0 directly. This is beyond the scope of the FTAC. However, the main differences between the Carlson (1999) and  Ketcham (2007) include the upper limits of each (0.84 for the Carlson (1999) model and 0.83 for the Ketcham (2007a) model) and the general spread in rmr0 has been noted to be larger using the Carlson (1999) model. What the FTAC does calculate using the rmr0 is the "effective Cl" (eCl) content in atoms per formula unit (apfu) using one of two equations. In this thesis, the model after Ketcham (2007) was used to calculate all rmr0 and eCl values.

Equation used to calculate eCl if rmr0 model is after Carlson (1999):
$$eCl =\frac{\ln(1-r_{mr0})+1.834}{2.107}$$

Equation used to calculate eCl if rmr0 model is after Ketcham (2007):
$$eCl  = 1-\left[\Big(\frac{r_{mr0}}{0.857015}\Big)^{(\frac{1}{0.23})}+0.13\right]$$


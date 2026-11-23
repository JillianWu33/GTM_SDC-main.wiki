# GTM Trigger Algorithm

> Script: `GTM_trigger_algorithm_final_ver2609.py` (Version 2026/09/23)
> Author: Jillian Wu

This page describes the GRB trigger algorithm used on simulated GTM (Gamma-ray Transients Monitor) data. The algorithm takes the event lists of the 8 detectors and:

- locates the burst,
- builds a background model,
- computes T50 / T90,
- reports the source and background counts inside T90 for each detector and energy band.

---

## Contents

1. [Overview](#1-overview)
2. [Detector naming and the N / P units](#2-detector-naming-and-the-n--p-units)
3. [Input files](#3-input-files)
4. [Parameters](#4-parameters)
5. [Algorithm steps](#5-algorithm-steps)
   - [Step 1 Load data](#step-1-load-data)
   - [Step 2 Split by detector and apply the main energy band](#step-2-split-by-detector-and-apply-the-main-energy-band)
   - [Step 3 Trigger search](#step-3-trigger-search)
   - [Step 4 Background fitting](#step-4-background-fitting)
   - [Step 4b Light-curve plots](#step-4b-light-curve-plots)
   - [Step 5 Cumulative light curve and T50 / T90](#step-5-cumulative-light-curve-and-t50--t90)
   - [Step 6 Source / background counts inside T90](#step-6-source--background-counts-inside-t90)
6. [Output files](#6-output-files)
7. [Design rationale](#7-design-rationale)
8. [Known limitations and caveats](#8-known-limitations-and-caveats)
9. [Common modifications](#9-common-modifications)

---

## 1. Overview

```mermaid
flowchart TD
    A[Step 1<br/>Load light curve / GRB info / attitude] --> B[Step 2<br/>Split by detector<br/>Build N / P sets<br/>Select 50–300 keV]
    B --> C[Step 3<br/>Trigger search<br/>2 shifts × 13 bin sizes × 10 sensors<br/>Iterative background + Poisson threshold]
    C -->|t_start, t_end| D[Step 4<br/>Background fit on 1 s grid<br/>Burst window masked<br/>2nd-order polynomial → r t]
    D --> E[Step 5<br/>Select N or P unit<br/>1 ms cumulative light curve<br/>T05 / T25 / T75 / T95]
    E -->|T05, T95| F[Step 6<br/>Source / background counts in T90<br/>Main band + 6 energy bins]
    F --> G[CSV outputs + figures]
```

The pipeline has two main threads:

- **Timing** (Step 3 → 5). Uses only the main energy band (50–300 keV). It first locates the burst roughly (`t_start`, `t_end`), then determines T05 / T95 precisely from the cumulative light curve.
- **Counting** (Step 4 → 6). Fits a separate background for every detector and energy band, then computes source and background counts inside `[T05, T95)`.

Both threads use the same background model, the continuous rate function r(t) fitted in Step 4. The background that defines T90 is therefore the same background used to count photons inside it.

---

## 2. Detector naming and the N / P units

GTM has two units, N and P, with 4 detectors each. Inside the script they are indexed 0–9:

| Index | Name | Description | `Detector` value in the input CSV |
|---|---|---|---|
| 0 | NN | N unit | 1 |
| 1 | NP | N unit | 2 |
| 2 | NT | N unit | 3 |
| 3 | NB | N unit | 4 |
| 4 | PN | P unit | 5 |
| 5 | PP | P unit | 6 |
| 6 | PT | P unit | 7 |
| 7 | PB | P unit | 8 |
| 8 | N  | Events of NN + NP + NT + NB combined | — |
| 9 | P  | Events of PN + PP + PT + PB combined | — |

- The trigger search (Step 3) scans all 10 indices.
- Background fitting (Step 4) is done only for indices 0–7. The N / P backgrounds are the **sum** of their four detectors' fits; they are not fitted directly to the combined data.
- Source / background counts are reported only for the 8 individual detectors (0–7).

---

## 3. Input files

All input files live in `./1.input/` and follow this naming pattern:

```
{prefix}_{test_fluence}_{grb_theta}_{grb_phi}_{spectrum_type}_alpha{GT_alpha}_Ep{GT_E_peak}.csv
```

| Prefix | Columns used | Description |
|---|---|---|
| `lightcurve` | `Time`, `Energy`, `Detector` | Event list. `Time` in s, `Energy` in keV, `Detector` from 1 to 8 |
| `real_grb_info` | `UTC`, `GRB Start`, `GRB End` | Ground-truth time interval of the simulated GRB. Used only for plotting, never in the calculation |
| `satellite_attitude` | `Time`, `Qw`, `Qx`, `Qy`, `Qz`, `ECIx`, `ECIy`, `ECIz` | Satellite attitude quaternion and position |

The total observation length, `real_total_duration`, is the maximum of `lightcurve['Time']`.

---

## 4. Parameters

### GRB / file-name parameters

| Parameter | Default | Description |
|---|---|---|
| `is_self_defined_simulated_GRB` | `True` | If `True`, `spectrum_type = 'self-defined'`. Otherwise `table_number` selects medium / hard / soft |
| `test_fluence` | `4e-6` | erg/cm². Used only in file names |
| `grb_theta`, `grb_phi` | `135`, `120` | deg, mass-model coordinates. Used only in file names |
| `GT_alpha`, `GT_E_peak` | `'-0p5'`, `100` | Spectral parameters. Used only in file names |
| `suffix_for_output` | `'6bins_for_thesis_appendix_v2'` | Appended to every output file name |

### Algorithm parameters

| Parameter | Default | Used in | Description |
|---|---|---|---|
| `bin_size_list` | 13 values, 1 ms – 10 s | Step 3 | Bin widths scanned in the trigger search |
| `main_energy_band` | `(50, 300)` keV | Steps 2–6 | Energy band used for the trigger search, unit selection and T90. Interval is `[lo, hi)` |
| `energy_bins` | `[50, 100, 150, 200, 250, 350, 500]` keV | Steps 4, 6 | 6 energy bins. Each gets its own background fit and reported counts |
| `bkg_bin_size` | `1.0` s | Step 4 | Bin width used to fit the background |
| `bkg_exclude_backward` | `10` s | Steps 4, 5 | Extra time masked before `t_start` when fitting the background |
| `bkg_exclude_forward` | `10` s | Steps 4, 5 | Extra time masked after `t_end` when fitting the background |
| `cumulative_bin_size` | `0.001` s | Step 5 | Bin width of the cumulative light curve, and therefore the time resolution of T05 / T95. Must divide `bkg_bin_size` exactly |
| `trigger_backward_time` | `30` s | Steps 4b, 5 | How far the plot / cumulative window extends before `t_start` |
| `trigger_forward_time` | `30` s | Steps 4b, 5 | How far the window extends after `t_end` |
| `trigger_forward_gap` | `10` s | Step 5 | Time skipped after `t_end` before averaging the post-burst plateau |

---

## 5. Algorithm steps

### Step 1 Load data

Read the three CSV files and set `real_total_duration = max(Time)`.

### Step 2 Split by detector and apply the main energy band

1. Group events by `Detector` (1–8) into `sensor_data[i]` (times) and `sensor_energy[i]` (energies).
2. Concatenate indices 0–3 into N (index 8), and 4–7 into P (index 9).
3. Keep events with `50 ≤ E < 300 keV` in `sensor_data_main[i]`.

`sensor_data` keeps the full energy range because the energy bins in Steps 4 / 6 extend up to 500 keV, beyond the main band.

### Step 3 Trigger search

**Goal:** find roughly where the burst is, giving `t_start` and `t_end`.

**Method:** run one search for every combination of:

- 2 shifts (`is_shift = 0, 1`; with `is_shift = 1` the grid is offset by half a bin)
- × 13 bin sizes
- × 10 sensors (8 detectors + N + P)

That is 260 combinations in total. All of them use main-band events only.

Each combination is processed by `iterative_bkg_fit`:

1. Histogram the events with bin width Δt to get counts $n_i$.
2. Fit a 2nd-order polynomial background $B_i$ to the bins still in the fitting sample (`fit_bkg`; x and y are standardised before the linear regression).
3. Compute the Poisson threshold:

   $$
   \text{thr}_i = \text{PoissonPPF}\left(1 - \frac{0.001}{T_\text{total}/\Delta t},\ B_i\right)
   $$

   This is a false-alarm probability of 0.001 over the whole observation, Bonferroni-corrected by the number of bins.
4. Remove every bin with $n_i > \text{thr}_i$ from the fitting sample and go back to step 2.
5. Stop when the set of excluded bins no longer changes (converged), or after 50 iterations. If fewer than 3 bins remain, stop and keep the previous iteration's result.

After convergence, every bin with $n_i > \text{thr}_i$ is a trigger bin and is recorded in `trigger_info`:

| Column | Content |
|---|---|
| 0 | Left edge of the trigger bin |
| 1 | Bin size |
| 2 | Sensor index |
| 3 | `is_shift` |

**Combining all combinations:**

| Variable | Definition |
|---|---|
| `t_start_raw` | Earliest **left edge** among all trigger bins |
| `t_end_raw` | Latest **right edge** among all trigger bins (left edge + that row's own bin size) |
| `min_trigger_time_bin` | Smallest bin size that triggered |
| `t_start`, `t_end` | The raw values rounded **up** to the next multiple of `bkg_bin_size` (1 s) |

> The per-combination backgrounds from this step are **not** reused downstream. Only `t_start`, `t_end` and `min_trigger_time_bin` are passed on.

If no combination triggers, the script raises a `RuntimeError`.

### Step 4 Background fitting

**Goal:** build, for each detector and energy band, a continuous background rate function r(t) that is not contaminated by the burst.

#### 4.1 Grid and mask

- Grid: `[0, floor(T_total)]` with 1 s bins. The final incomplete bin is dropped so that a partially filled bin cannot drag the fit down.
- Burst window:

  $$
  [\,t_\text{start} - 10\text{ s},\ \ t_\text{end} + 10\text{ s}\,)
  $$

  Both ends are clipped to the grid range.
- Only bins outside the burst window are used in the fit. The pre-burst and post-burst segments are **not** stitched together: they keep their real times, and a single 2nd-order polynomial is fitted across the gap.
- A warning is printed if fewer than 3 bins remain on either side of the burst window, since the background there may be poorly constrained.

#### 4.2 What is fitted

Each of the 8 detectors (indices 0–7) gets 7 fits:

- 1 for the main band (50–300 keV)
- 6 for the energy bins

Every fit calls `fit_bkg_rate_model`. It uses bin mid-points as x and counts per bin as y, fits a 2nd-order polynomial, and returns a **rate function**:

$$
r(t) = \max\left(0,\ c_0 + c_1 t + c_2 t^2\right)\quad[\text{counts/s}]
$$

- The result is a callable rather than an array on a fixed grid. It can therefore be evaluated on any grid (the 1 ms grid in Step 5) or integrated over any interval (`[T05, T95)` in Step 6).
- The rate is clipped at 0, because a polynomial extrapolated in a low-count band can go negative.
- The unclipped coefficients are attached as `rate_func.coef = [c0, c1, c2]`, with t the absolute simulation time.

**Coefficient conversion.** The fit is done in standardised space, with $x_s = (t-\mu_x)/s_x$ and $y_s = (y-\mu_y)/s_y$. Converting back to the original time axis:

$$
\begin{aligned}
k_1 &= b_1/s_x,\quad k_2 = b_2/s_x^2 \\
C_2 &= s_y k_2 \\
C_1 &= s_y (k_1 - 2k_2\mu_x) \\
C_0 &= \mu_y + s_y (b_0 - k_1\mu_x + k_2\mu_x^2)
\end{aligned}
$$

These are then divided by `bkg_bin_size` to convert from counts/bin to counts/s. As a sanity check, the script rebuilds the polynomial with `np.polyval` and compares it against the rate function.

#### 4.3 N / P backgrounds

The backgrounds of N (index 8) and P (index 9) are the **sum** of their four detectors' rate functions (`sum_rate_models`). They are not refitted on the combined data.

### Step 4b Light-curve plots

This step only produces diagnostic figures. It does not affect any numerical result.

- One 2×5 multi-panel figure is drawn for each of these bin widths: `min_trigger_time_bin`, 0.1 s (only if the minimum bin is below 0.1 s), and `cumulative_bin_size`.
- Top row: P unit. Bottom row: N unit. The rightmost panel in each row shows the combined set.
- Dashed line: the Step 4 background r(t) × bin width.
- Dotted line: the Poisson threshold computed on that background.
- Grey shading: the ground-truth GRB interval.
- On the x-axis, t = 0 corresponds to `t_start_raw`.

### Step 5 Cumulative light curve and T50 / T90

#### 5.1 Unit selection

Inside the burst window, compute the source counts of N and of P:

$$
S_\text{unit} = N_\text{obs}\big|_{\text{burst window}} - \int_\text{burst window} r_\text{unit}(t)\,dt
$$

The unit with the larger $S$ is used for the cumulative light curve, with its four detectors summed.

#### 5.2 Cumulative curve

- Window: `[t_start − 30 s, t_end + 30 s]`, clipped to the grid range.
- Histogram the events with 1 ms bins to get $n_j$. The background per bin is $b_j = r(t_{\text{mid},j}) \times 1\text{ ms}$.
- Cumulative curve: $C_k = \sum_{j \le k} (n_j - b_j)$.
- **No zero-point correction is applied.** The background was fitted on burst-free data, so the curve should already start flat around 0. The mean of the first 30 s is printed as a diagnostic (`residual zero point`) but is not subtracted.

#### 5.3 Total flux

The total source counts are the mean of $C_k$ over the **last 20 s** of the window (`trigger_forward_time − trigger_forward_gap`).

#### 5.4 Crossing times

Find where the curve crosses 5 %, 25 %, 75 % and 95 % of the total flux (`find_crossing_time`):

| Time | Level | Which crossing |
|---|---|---|
| T05 | 5 % | **Last** crossing |
| T25 | 25 % | **Last** crossing |
| T75 | 75 % | **First** crossing |
| T95 | 95 % | **First** crossing |

If the crossing lies between samples idx and idx+1, the reported time is:

$$
t = t_\text{window front} + (\text{idx}+1)\times\Delta t_\text{cum}
$$

This is the left edge of bin idx+1, i.e. the same time axis used when the curve is drawn with `plt.step(..., where='post')`.

$$
T50 = T75 - T25,\qquad T90 = T95 - T05
$$

Taking the last crossing for the start points and the first crossing for the end points keeps noise before and after the burst from being picked up. The script prints the number of crossings for each level. Many crossings mean the curve wanders around that level, and the result is then sensitive to Poisson fluctuations.

If no crossing is found, the script raises a `ValueError`.

### Step 6 Source / background counts inside T90

For each of the 8 detectors, in the main band and in each of the 6 energy bins:

$$
\begin{aligned}
\text{bkg} &= \int_{T05}^{T95} r(t)\,dt \\
\text{src} &= N_\text{obs}\big|_{[T05,\,T95)} - \text{bkg}
\end{aligned}
$$

- $N_\text{obs}$ is obtained by counting events directly in `[T05, T95)`, without any histogram.
- The integral uses a 2001-point trapezoid rule (`integrate_rate`).
- Both values are clipped at 0.

Because no histogram grid is involved, it does not matter that T05 / T95 fall inside a 1 s background bin.

Finally, the attitude row closest to `(T25 + T75) / 2` is used to read `Qw, Qx, Qy, Qz, ECIx, ECIy, ECIz`.

---

## 6. Output files

All outputs are written to `./2.trigger/`.

| File | Content |
|---|---|
| `trigger_output_..._{suffix}.csv` | Main result. See the column table below |
| `bkgcoef_..._bkgBin_1.0s_..._{suffix}.csv` | For the 10 main-band backgrounds (8 detectors + N + P): $c_0, c_1, c_2$, the rate at `t_start` / `t_end`, the masked range, and `first_trigger_time` |
| `bkgfit_..._{suffix}.png` | 1 s light curve, masked region and fitted curve for each of the 8 detectors |
| `lightcurve_..._bin_{Δt}s_..._{suffix}.png` | Step 4b multi-panel light curves, one per bin width |
| `accumulative_..._cumBin_0.001s_unit_{N/P}_..._{suffix}.png` | Cumulative light curve with T05 / T25 / T75 / T95 marked |

### `trigger_output` columns (123 in total)

| Order | Column | Count |
|---|---|---|
| 1 | `Trigger UTC` | 1 |
| 2 | `Trigger Min Time Bin` | 1 |
| 3 | `T50`, `T90` (rounded to 3 decimals) | 2 |
| 4 | `{det} SRC Count (50-300keV)` | 8 |
| 5 | `{det} BKG Count (50-300keV)` | 8 |
| 6 | `{det} SRC Count ({lo}-{hi}keV)`, ordered by detector, then by energy bin | 48 |
| 7 | `{det} BKG Count ({lo}-{hi}keV)`, same order | 48 |
| 8 | `Qw`, `Qx`, `Qy`, `Qz`, `ECIx`, `ECIy`, `ECIz` | 7 |

`{det}` runs over NN, NP, NT, NB, PN, PP, PT, PB.

---

## 7. Design rationale

| Choice | Reason |
|---|---|
| Background fitted on a separate 1 s grid instead of reusing the trigger-search background | At ms-scale bins there are very few counts per bin, which makes a polynomial fit unstable. 1 s bins keep the counts per bin high |
| A fixed burst window is masked instead of removing bins iteratively | At low counts, iterative sigma-clipping may leave part of the burst in the fitting sample and bias the background upward. A fixed window removes the whole burst explicitly |
| Background stored as a continuous rate function | Separates the grid used for fitting from the grids where the background is used. The cumulative curve can run at 1 ms, and the counts can be integrated over an arbitrary interval |
| Fixed `cumulative_bin_size` (1 ms) | Gives every GRB the same T90 time resolution, independent of which bin size happened to trigger |
| No zero-point correction | The background is fitted on burst-free data, so no offset is expected. The residual is still printed for checking |
| Step 6 counts events directly and integrates r(t) | Avoids rounding and off-by-one errors from mapping T05 / T95 onto a histogram index |
| N / P background = sum of the four detector fits | Keeps the N / P background consistent with the individual-detector backgrounds reported in the output |

---

## 8. Known limitations and caveats

1. **`t_start` is rounded up.**
   `ceil` can move `t_start` up to 1 s later, so `t_start` is no longer exactly "the left edge of the earliest trigger bin". With the 10 s mask buffer the effect on the background fit is small, and the cumulative window starts at most 1 s later. Use `floor` instead if a more conservative start is preferred.

2. **No constant-background fallback in the trigger search.**
   For very low-count combinations (e.g. 1 ms bins on a single detector), the polynomial can extrapolate below zero in places. `poisson.ppf` then returns `NaN`, and `hist > NaN` is always `False`. Those bins silently never trigger, with no warning.

3. **No zero-point correction.**
   On a 1 ms grid over a window of 60 s or more, even a small systematic error in the background accumulates into a slope in the cumulative sum. Check that `|zero point| / total_flux` is small for every case.

4. **Diagnostics are unreliable when the window is clipped.**
   - If the burst is close to the start of the observation, `window_front` is clipped at 0. `zero_point_residual` still averages the first 30 s, which may then include the burst.
   - If the burst is close to the end, `window_back` is clipped. The last 20 s used for `total_flux` may fall inside the burst, which biases T90 short.

5. **`sum_rate_models` coefficients.**
   The N / P rate function sums the individually **clipped** rates, but `.coef` sums the **unclipped** coefficients. If any member detector is clipped at 0 within the time range of interest, the N / P coefficients in the `bkgcoef` CSV will not match the rate actually used. The printed `max|poly - rate_func|` can be used to check this.

6. **Crossing stability.**
   The 1 ms cumulative curve is noisy, and a single level may be crossed many times. Taking the last / first crossing for T05 / T95 makes weak bursts more sensitive to fluctuations. Refer to the printed number of crossings.

7. **`np.trapz`.**
   Deprecated since NumPy 2.0 (renamed `np.trapezoid`) and may be removed in a future release. Update `integrate_rate` when upgrading NumPy.

8. **Runtime.**
   Step 3 runs 260 iterative fits. For 1 ms bins the histogram length equals the observation length in seconds × 1000, so this step dominates the runtime for long observations.

---

## 9. Common modifications

| To change | Edit |
|---|---|
| Energy band used for trigger / T90 | `main_energy_band` |
| Energy bins for the reported counts | `energy_bins` (the output CSV columns follow automatically) |
| Time resolution of T90 | `cumulative_bin_size` (must divide `bkg_bin_size` exactly) |
| Coarser / finer background bins | `bkg_bin_size` |
| More / less background masked around the burst | `bkg_exclude_backward`, `bkg_exclude_forward` |
| False-alarm probability | The `0.001` in `iterative_bkg_fit` (Step 3) and in Step 4b |
| A different simulated GRB | `test_fluence`, `grb_theta`, `grb_phi`, `GT_alpha`, `GT_E_peak`, `spectrum_type` (these only affect file names) |

### Running

```bash
python GTM_trigger_algorithm_final_ver2609.py
```

Required packages: `numpy`, `pandas`, `matplotlib`, `scikit-learn`, `scipy`. The working directory must contain the `1.input/` and `2.trigger/` folders.

### What to check after a run

- `Trigger summary`: do `t_start` / `t_end` agree with the ground-truth interval?
- `[Step 4]`: is each detector's residual RMS close to the Poisson expectation $\sqrt{\bar n}$?
- `bkgfit_*.png`: does the background curve bridge the masked region sensibly?
- `Cumulative light curve`: is `|zero point| / total_flux` small?
- `[crossing]`: how many crossings were found at each level?
- `accumulative_*.png`: is the cumulative curve flat before and after the burst?

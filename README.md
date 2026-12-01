>**About this repository**
>
>This repository contains the code work of my project during summer 2026 in EnvStat/University of Helsinki. The outline of the folders and the relevant parts of the documentation:
>- `./Peaks` – Peak extraction pipeline (§1–11)
>- `./Weather` – Weather covariate calculation (§12)
>- `./Model` – Initial Stan-models for the regression modelling (Only mentioned in §13)
>- `./Plots`– Descriptive plots, e.g. the ones used in this Readme.
>
>The job ended in August 2026. As for December 2026 onwards, this repository is updated as a hobby.

# Peak Extraction Pipeline

Documentation for `butterflies.py` (the algorithm) and `pipeline.py` (the main script that runs it end‑to‑end).

> **Reading this as an R user.**
> - A Python **class** bundles data and the functions that operate on it, similar to an R6 object. `self` inside a method is how the the object itself is referenced (`self$field` in R6 becomes `self.field` in Python).
> - A `pandas.DataFrame` is a `data.frame`/tibble. `df.groupby(...).agg(...)` is `group_by() %>% summarise()`. `df.query('x == 1')` is `filter(x == 1)`.
> - `@cached_property` marks a field that's computed lazily the first time you access it and then cached.
> - A leading asterisk (`*`) in a function's parameter list (e.g. `def f(a, *, b=1)`) means everything after it **must** be passed with name (`f(a, b=2)`, never `f(a, 2)`). This is closer to R's normal calling convention than Python's default (Python normally lets you pass by position too).
> - `NaN`/`None` is R's `NA`.

---

## 1. What this pipeline does

The code estimates for each (species, transect, year) combination, **how many generations ("peaks") of that species flew that year, and when**, by using daily abundance counts from transect walks. It:

1. Loads and cleans three input tables (§4).
2. Decides which (site, year) combinations were sampled thoroughly enough (§5.2, `filter_siteyears`).
3. For each accepted (species, site, year), detects 1–3 peaks ("generations") in the daily-abundance time series, twice: once on the raw counts and once on a smoothed version. The detection is based on `scipy.signal.find_peaks` (§7).
4. Estimates the start/end date of each generation's flight period using a watershed-style algorithm (§7.4).
5. Post-processes the results: where fewer peaks were found than the species' expected voltinism, it tries to insert an explicit "this generation wasn't detected" (null) peak rather than silently leaving a gap (§8).
6. Writes everything out as CSVs (§9).

---

## 2. Requirements & running it

The script depends on:

```
pandas==3.0.3, numpy==2.5.0, scipy==1.18.0, matplotlib==3.11.0, tqdm==4.68.2
```

None of these come with base Python. Install them once with:

```bash
pip install pandas==3.0.3 numpy==2.5.0 scipy==1.18.0 matplotlib==3.11.0 tqdm==4.68.2
```

>When running the pipeline with a University of Helsinki laptop, the machine installation of pandas in September 2026 was older (2.1.4) than the ones used in the development of this (3.0.3). A warning can therefore appear in the beginning:
>```bash
>RuntimeWarning: Mean of empty slice return np.nanmean(a, axis, out=out, keepdims=keepdims)
>```
>The script should run regarless, and the warnings arise only due to the missing value handling of the older release of pandas, when calculating the effor table described in §5.1.

**To run the whole pipeline** (equivalent of sourcing a script that then calls its own `main()`), edit the four paths at the bottom of `pipeline.py` (§9) and run:

```bash
python pipeline.py
```

from a terminal, in the folder containing both `.py` files (`butterflies.py` must be importable, i.e. found in the same folder as `pipeline.py` or be on the Python path).

**To explore interactively** (closer to how you'd work in RStudio), open a Python console or Jupyter notebook in the same folder and do e.g.:

```python
from butterflies import Butterflies, SiteYear, Species, Peaks

bf = Butterflies(DATA_PATH, DF_FILE, ST_FILE, TT_FILE)
sy = SiteYear(261, 2010, bf)
sp = Species('Aglais io', sy)
sp.plot()
```

![example_time-series_plot](Plots/readme_plot3.png)

---

## 3. The class hierarchy

`butterflies.py` has five classes, each wrapping the level of the data
below it. These follow the specific class hierarchy described in the flowchart below:

```mermaid
    graph TD;
        A[Butterflies] --> B[SiteYear];
        B --> C[Species];
        C --> D[Peaks];
        A -."Butterflies.peaks_df".-> E[PeaksPostProcessing]
```

This means, you can't construct a `Peaks` object without first defining a `Species`, and never a `Species` without a `SiteYear`, and so on. Each constructor takes its parent object as an argument. The dotted line from `Butterflies` to `PeaksPostProcessing` represents that the latter depends on the former and specifically via the `Butterflies.peaks_df` attribute (see §5.4).

---

## 4. Input data files

`pipeline.py` points at three CSVs inside `DATA_PATH`.

### 4.1 `DF_FILE` – the REC Butterfly dataset

Read with `pd.read_table(path, sep=',')`. Required columns (used directly by `Butterflies.__prepare_df`):

| Column | Used for |
|---|---|
| `DatasetID`, `DatasetTitle`, `SampleEvent` | Dropped immediately (not used) |
| `Year`, `Month`, `Day` | Combined into a proper `Date` column, from which `Doy` (day-of-year) is derived |
| `SiteID` | Split on `_` into `SiteID_0` (transect ID, before the underscore) and `LineID` (transect-section ID, after the underscore). A missing `LineID` becomes `0` (pandas can't store an integer-type `NA`, so `0` is used as the "missing section" placeholder – see §11.1). The original `SiteID` column is dropped after this. |
| `SiteName` | Used to build the `SiteID_0 → SiteName` lookup (`butterflies.sitenames`) |
| `Species` | Species name, used throughout |
| `Abundance` | Observed count, summed across `LineID`s to get one transect-level value per (Date, Species) |

Note that the whole pipeline works at **transect level** (`SiteID_0`), not section level (`LineID`) i.e. abundances are always summed over sections. This is a deliberate resolution trade-off.

### 4.2 `ST_FILE` – the state/species-attributes table

Currently **loaded but not used anywhere in the peak-extraction pipeline**. The state and traits tables are loaded to have the species' traits data accessible for future development ideas, but in the current implementation only one column `Vol_maxFIN` from the traits table is used in the peak detection.

Columns given special handling: `WSp_Ts_male_min/max`, `WSp_Ts_female_min/max`, `FoL_HR_min/max`, `FoL_Ten_min/max` are explicitly cast to nullable `Float64` (they otherwise get inferred as an object dtype due to mixed blank/numeric
cells). Trailing columns `X`, `X.1`, `X.2` are dropped: These look like stray empty columns from however the CSV was exported (e.g. trailing commas or row names written out by `write.csv()` in R without `row.names = FALSE`).

### 4.3 `TT_FILE` – the traits table

Only one column is actually used:

| Column | Used for |
|---|---|
| `Vol_maxFIN` | Maximum expected number of generations/peaks per year for that species. Loaded as an attribute for the `Butterflies`-object. This is a **manually curated column**, derived from `Vol_min`/`Vol_max` where they agreed (`Vol_min == Vol_max == 1` ⇒ `Vol_maxFIN = 1`), and otherwise hand-corrected against two reference websites (suomen-perhoset.fi, luontoportti.com), because `Vol_max` alone didn't match field reality in Finland. |

**Species with a non-integer `Vol_maxFIN`** (e.g. a value like `0.5`) are silently excluded from `generate_peaks_csv`. This is how *Erebia ligea* and *Erebia medusa* (2-year life-cycle species, not truly annual) get kept
out of the analysis without deleting their row from the traits table (§5.4).

### 4.4 Optional: a pre-computed peaks file

`Butterflies.__init__` also accepts a keyword-only `PEAKS_FILE=None`. If given, it's read immediately (with `index_col=['Species','SiteID','Year']`) into `self.peaks_df`, letting the user skip straight to `PeaksPostProcessing` with a previously generated `peaks_raw*.csv` instead of re-running peak detection. `pipeline.py` doesn't use this option, but it's available.

---

## 5. Class reference: `Butterflies`

**Purpose:** loads and prepares all three input tables; provides dataset-wide filtering, top-level plotting, and the main `generate_peaks_csv` wrapper.

### Constructor

```python
Butterflies(DATA_PATH, DF_FILE, ST_FILE, TT_FILE, *, PEAKS_FILE=None)
```

`DATA_PATH` is prefixed onto each filename to build the full path (so it must end with a `/`, for example `'~/Desktop/Perhosten_kesa/Data/'`).

On construction it also prints two diagnostic notes (not raised as errors, just printed to the console) if species names don't match between the abundance data and the traits table. Worth reading on the first run, since a misspelled species name there will silently drop that species from `generate_peaks_csv`.

### Key attributes

| Attribute | What it is |
|---|---|
| `df` | The cleaned REC abundance data (§4.1) |
| `st` | The cleaned state table (loaded, unused downstream) |
| `sitenames` | `dict`: `SiteID_0 → SiteName` |
| `n_peaks` | `pandas.Series`: species name → `Vol_maxFIN` |
| `effort_req` | `dict`: `{1: {...}, 2: {...}, 3: {...}}` – default filtering thresholds per voltinism level; see §10 for exact values |
| `effort` (cached property) | Per (SiteID_0, Year) sampling-effort table; computed once, then cached (§5.1) |
| `peaks_df` | Only present after the `generate_peaks_csv()` run (or if `PEAKS_FILE` was provided) |

### 5.1 `effort` – the sampling-effort table

A `@cached_property`, so it's computed the first time you access
`butterflies.effort` and reused after that (it's expensive: several
grouped aggregations over the whole dataset). Grouped by `(SiteID_0, Year)`:

| Column | Meaning |
|---|---|
| `Days_visited` | Count of distinct visit dates that year |
| `First_visit` / `Last_visit` | Day-of-year of the earliest / latest visit |
| `Seasonal_center` | Mean day-of-year across all visit dates |
| `Seasonal_spread` | Std. dev. of visit-date day-of-year |
| `Mean_gap` / `Median_gap` / `Sd_gap` / `Max_gap` | Stats on the gap, in days, between consecutive visits |
| `Coverage` | Defined as `Days_visited / (Last_visit − First_visit + 1)` (fraction of the sampling period actually visited) |
| `CV_gap` | Defined as `Sd_gap / Mean_gap` (coefficient of variation of the visit gaps) |

None of these except `Days_visited`, `First_visit`, and `Last_visit` are currently used by the filtering functions below. The rest are computed and available, but not (yet) applied into any filtering decision. If needed, the effort table can be generated and saved by:

```
bf = Butterflies(DATA_PATH, DF_FILE, ST_FILE, TT_FILE)
effort = bf.effort
effort.to_csv(bf.DATA_PATH + 'effort.csv', index=True)
```

This can come handy if you decide to run the peak detection pipeline with no site-year effort requirements (default setting) and wish to apply the filtering to the output data of the algorithm.

### 5.2 `filter_siteyears(at_latest=130, earliest=250, days_th=9, **kwargs)`

Returns the `(SiteID_0, Year)` pairs where:

```
First_visit <= at_latest   AND   Last_visit >= earliest   AND   Days_visited >= days_th
```

i.e., sampling started early enough, ended late enough, and the transect was visited often enough. Note the parameter is `days_th` (a **threshold**).

>A rule of thumb for choosing the threshold for the `at_latest` and `earliest`. Assuming `at_latest` < `earliest`, the **closer to summer** both of them are, the **more relaxed** are the requirements for the sampling period's starting and ending requirements.

`generate_peaks_csv` never calls this with its defaults `at_latest=130`, `earliest=250`, `days_th=9`. It always passes the relevant entry from `effort_req` (§10) keyed by how many peaks are being searched for.

### 5.3 `filter_siteyears_pairwise(at_latest=130, earliest=250, days_th=9, **kwargs)`

Same idea, but pairs up consecutive years at the same site: year *n* qualifies only if year *n+1* also exists for that site, year *n*'s `Last_visit >= earliest` and `Days_visited >= days_th`, **and** year *n+1*'s `First_visit <= at_latest` and `Days_visited >= days_th`. Both years of a valid pair are returned. This is the "winters" branch used when exactly the interannual generations are of the interest.

`generate_peaks_csv` doesn't call this either with its defaults `at_latest=130`, `earliest=250`, `days_th=9`. It uses the entries from `effort_req` (§10).

### 5.4 `generate_peaks_csv(winters=False, **kwargs)`

The wraps everything and saves the result. For `i` in `{1, 2, 3}` (possible voltinism levels), builds the set of (site, year) pairs that pass `filter_siteyears` (`winters=False`) or `filter_siteyears_pairwise` (`winters=True`) using `effort_req[i]`. Then, for every species whose `Vol_maxFIN` is a whole number (§4.3), and for every (site, year): builds a `SiteYear` → `Species` → `Peaks` chain and calls `Peaks.generate_peaks(**kwargs)` (any extra keyword args here, e.g. `sigma=` or `distance=`, flow straight through to `Peaks.detect_peaks`, see §7.3).

Progress is shown with a `tqdm` bar (species-by-species).

**Output:** builds `self.peaks_df` (indexed by `Species, SiteID, Year`,
one row per detected peak, both original- and smoothed-signal versions, see §7.5 for the exact columns) and writes it to:
- `{DATA_PATH}peaks_raw.csv` if `winters=False`
- `{DATA_PATH}peaks_raw_winters.csv` if `winters=True`

**The `winters=True` variant does one extra thing:** for a (species, site, year) where the species wasn't recorded that year at that site, but *was* recorded the year immediately before or after, it inserts a placeholder row per expected generation (`Species`, `SiteID`, `Year`, `Gen` only, no `Position`/`Height`/etc., so those come out as `NaN`). These placeholders are what `PeaksPostProcessing.add_nullpeaks` later tries to resolve into either a confirmed "generation wasn't detected" null peak or leaves as genuinely unknown (§8.4). This lets a site-year with no records of an otherwise-regular species still be represented rather than silently dropped from the output.

In the `winters=True` branch the corresponding `YearPair` variable is associated to each site-year's peaks. This comes handy in the interannual weather covariate calculation (§12, used specifically in §12.5), but also if the site-year effort requirements are set, then `YearPair` indicates always the pair of years the site-year is accepted to. The following example illustrates this:

>Example: Assume a transect T is visited during years Y, Y+1 and Y+2 with the following effort stats:
>| Year | First_visit | Last_visit |
>|---|---|---|
>| Y | 120 | 252 |
>| Y+1 | 125 | 245 |
>| Y+2 | 129 | 253 |
>With thresholds `at_latest=130` and `earliest=250`, the year pair (Y, Y+1) is accepted, but (Y+1, Y+2) is not, since Last_visit for Year+1 is smaller than 250.

### 5.5 Plotting helpers

- **`years(siteid)`** – array of years with any observations at that site.
- **`plot_all_years(siteid, species, *, years=None)`** – one plot, all years for that (site, species) overlaid.
- **`plot_all_years_grid(species, n_peaks, *, siteid=None, plot_peaks=True, which='S', **kwargs)`** – a grid of subplots, one per year, optionally with detected peaks drawn on top (`**kwargs` flows to `Peaks.detect_peaks`). `plot_peaks='differ'` restricts the grid to years where the original- and smoothed-signal peak detections disagree (see `Peaks.differ`, §7.2) – clearing/hiding the axes for years where they agree, though the grid layout itself doesn't shrink to fit, so you may see a lot of blank panels if most years agree.

---

## 6. Class reference: `SiteYear`

```python
SiteYear(siteid, year, dataset)
```

Represents one transect, one year. Raises an `Exception` immediately if there are no observations for that `(siteid, year)` pair at all.

| Attribute | Meaning |
|---|---|
| `obs` | Subset of `dataset.df` for this site & year (all species, all visit dates) |
| `species` | `set` of species names observed here this year |
| `daily` (cached property) | Wide table: rows = day-of-year, columns = species, values = summed daily abundance (0-filled for days with no sighting of that species) |

`daily` groups `obs` by `(Date, Species)`, sums `Abundance`, and pivots
species into columns (`pandas.unstack`), the pandas equivalent of `obs %>% group_by(Date, Species) %>% summarise(Abundance = sum(Abundance)) %>% pivot_wider(names_from = Species, values_from = Abundance, values_fill = 0)`. Zero-observations (a visit where the species simply wasn't seen) are explicitly filled in as `0`, not left missing. This matters a lot for the peak-detection step, which needs to see the valleys between generations.

⚠️ **Zero-observations**
>A 0 for `(Date, Species)` means the transect had some record on that date (for any species) but not for this one. A visit day with no individuals of any species recorded never appears in the raw data at all, so it's treated identically to "not visited": invisible to daily and the effort table (§5.1). Whether the REC dataset ever omits genuinely-visited-but-nothing-seen days this way is a question for the REC curation metadata, not something this code can tell you.

---

## 7. Class reference: `Species` and the peak-detection algorithm (`Peaks`)

### 7.1 `Species`

```python
Species(species, sy, *, relative=False)
```

A single species within a `SiteYear`. Raises an `Exception` if that species wasn't actually observed in that site-year (check `species in sy.species` first if you're not sure).

| Attribute | Meaning |
|---|---|
| `y` | Daily abundance, as a plain `numpy` array, in date order |
| `t` | The corresponding day-of-year values |
| `ys` | Same as `y` but as a `pandas.Series` indexed by day-of-year (lets you look values up by day, e.g. `sp.ys[214]`) |

If `relative=True`, abundances are divided by the species' total count for that site-year (so `y` becomes a proportion of the season's total rather than a raw count). Not used anywhere in the pipeline, so only relevant if you construct a `Species` by hand.

`Species.plot(ax=None, xlims=None, ylims=None, annot=False)` draws the raw daily-abundance line/scatter. `annot=True` labels every point with its day-of-year.

### 7.2 `Peaks` – overview

```python
Peaks(species, n_peaks)
```

`species` is a `Species` object; `n_peaks` is how many generations to look
for (in the pipeline `Vol_maxFIN` for that species).

The workflow is always: construct → `detect_peaks(...)` → then either
`plot_peaks(...)` or `generate_peaks(...)` (the latter is what
`generate_peaks_csv` calls internally; `generate_peaks` calls
`detect_peaks` for you, so you don't need to call both yourself).

### 7.3 `detect_peaks(*, distance=3, height=0, sigma=None)`

This is the core algorithm. A pseudocode is presented first, then a step-by-step walkthrough below it. The numbered walkthrough steps match the numbered
blocks in the pseudocode.

```
function detect_peaks(y,            # daily abundances as as a vector
                      t,            # time vector of observational days
                      n_peaks,      # max number of peaks to be searched from y
                      distance = 3, # minimum required distance between two peaks in sample points (default is 3)
                      height = 0,   # required minimum height of the peaks (default is 0)
                      sigma = None  # the smoothing parameter sigma (default is 7 i.e. ± 7 day window is used for the smoothing)
                      ):

    # Step 1: prepare the raw ("original") signal

    eps ← 1e-12
    y_jit ← y + eps * t * [y > 0]            # tiny, doy-increasing tie-breaker
    y_pad ← zero_pad(y_jit, width = 1)       # one zero to each end e.g. [1,2,3] -> [0,1,2,3,0]
    first_day ← t[1]                         # first observational day
    last_day ← t[length(t)]                  # last observational day
    t_pad ← pad(t, width = 1, values = (first_day-1, last_day+1)) # pad the time vector as well e.g. [120,130,140] -> [119,120,130,140,141]

    # Step 2: find every local maximum in the raw signal

    (position, prominence, left_base, right_base, height)
        ← find_peaks(y_pad, min_height = height, min_distance = distance)
        # position, prominence, left_base, right_base and height are the peak properties returned by find_peaks

    # Step 3: keep only the n_peaks tallest by prominence
    # ARGSORT(a) = a permutation p of {0, ..., n-1} such that a[p[0]] ≤ a[p[1]] ≤ ... ≤ a[p[n-1]]

    O.sort_indices ← ARGSORT(prominence, descending=True) # descending flips the inequality signs there ↑
    O.keep ← sort_indices[1:n_peaks]                      # O.keep used to choose the peak properties belonging to the most prominent peaks

    O.positions ← t_pad[O.keep]
    O.heights ← height[O.keep]
    O.left_bases ← left_base[O.keep]
    O.right_bases ← right_base[O.keep]

    # Step 4: repeat steps 1-3 on a smoothed signal
    y_smooth ← temporal_gaussian_filter(y, t, sigma)    # custom, time-aware kernel
    y_smooth_pad ← zero_pad(y_smooth, width = 1)        # (no jitter needed here)

    (idx_s, prominence_s, left_base_s, right_base_s, height_s)
        ← find_peaks(y_smooth_pad, min_height = height, min_distance = distance)

    sort_indices_s ← ARGSORT(prominence, descending=True)
    keep_s ← sort_indices_s[1:n_peaks]
    S.peaks ← t_pad[idx_s[keep_s]]
    S.heights ← height_s[keep_s]
    S.left_bases ← left_base_s[keep_s]
    S.right_bases ← right_base_s[keep_s]

    # (Step 5: flag whether the two signals agree)
    differ   ← NOT (O.peaks and S.peaks are the same set of days)

    return O, S, differ
```

Walkthrough:

1. **Jitter + zero-pad.** Every positive daily-abundance value gets an infinitesimal jitter (`1e-12 × day-of-year`) added, purely to break exact ties between equal-height peaks. Since the jitter grows with day-of-year, a tie is always broken **in favour of the later peak**. This is a deterministic way to break ties, and can of course manifest in the form of a small bias in the estimated peak positions.

    The signal is then zero-padded by one sample on each end, so a peak sitting right at the first or last observation of the sampling period (which `scipy.find_peaks` normally can't recognise as a peak, since it needs neighbours on both sides) still gets detected.

    These operations can be formulated as a mapping of an input signal $y\in\N^n$:
    $$
    y \mapsto (0, y + \varepsilon, 0) \in \R^{n+2}
    $$
2. **Find all local maxima** with `scipy.signal.find_peaks(y, height=0, distance=distance, prominence=(None, None))`.
   - `distance` (default **3**) is the minimum required gap *in sample points* (visit indices), not calendar days – with sparse sampling, the same `distance=3` setting corresponds to a much longer real-world gap than with dense sampling. However, note that the temporal distance between peaks can be quite short, if the peaks are skewed towards each other.
   - `height` (default 0) means, **no minimum height is enforced at all**.
3. **Keep only the `n_peaks` most prominent** local maxima (`numpy.argsort` on `prominences`, take the top `n_peaks`).

   > **Prominence, defined mathematically.** For a candidate peak at sample `i` with signal value `y_i`, look outward from `i` in each direction and note the lowest point reached before the signal would have to start climbing toward a *taller* peak (or you run off the end of the signal). Call those two lowest points `y_L` (looking left) and `y_R` (looking right). These are exactly `left_base`/`right_base` in the code and table (§7.5), reused later for the flight-period boundaries in §7.4. Then:
   > ```
   > prominence(i) = y_i − max(y_L, y_R)
   > ```
   > i.e. the peak's height above the *higher* of its two flanking valleys; a deep valley on one side doesn't help a peak's prominence if the other side stays shallow, since it's bounded below by whichever side is less generous. This is `scipy.signal.find_peaks`'s own definition.
4. **Repeat on a smoothed signal.** The smoothing is a **custom, time-aware Gaussian kernel** (`Peaks.__temporal_gaussian_filter`). It weights every observation by `exp(-0.5 × ((day_i − day_j)/sigma)²)`, so unlike a standard fixed-window filter – it correctly handles irregular/gappy sampling, since the weighting is based on real calendar-day distance, not on how many samples away a point is.
   - `sigma` (default **7**, when `sigma=None` is passed, corresponding to seven days.)
    The smoothing+padding can be described as a mapping of the input signal $y\in \N^n$:
    $$ y \mapsto (0, \hat{y}, 0),$$
    where
    $$\hat{y}(t_i) = \frac{\sum_{j=1}^n w(t_i, t_j)y(t_j)}{\sum_{j=1}^n w(t_i, t_j)}$$
    and
    $$w(t_i, t_j) = \exp(-\frac{(t_j-t_i)^2}{2\sigma^2}),$$
    where $i=\{1,2,\ldots,n\}$.
5. `Peaks.differ` is set to `True` only if the original and smoothed signals picked **exactly the same set** of peak locations, used by `plot_all_years_grid(..., plot_peaks='differ')` for checking visually the possible difference between the original and the smoothed signal's results.

### 7.4 Peak boundaries – the "watershed" step

Both `plot_peaks` and `generate_peaks` (§7.5 below) use the same boundary-resolution logic. `scipy.find_peaks` returns `left_bases`/`right_bases` per peak, the lowest point reached descending from that peak on each side, but
these overlap between adjacent peaks (both peaks "claim" the shared valley). The fix, applied in ascending order of peak height (shortest peak processed first):

1. Take `[left_base, right_base]` as the peak's candidate window.
2. Shrink that window by whatever's already been claimed by a previously-processed (shorter) peak, with a one-sample buffer at the boundary so the two windows can touch without gapping.
3. Whatever's left becomes that peak's final window, its start/end translate back to `Left`/`Right` day-of-year values.

Because shorter peaks are resolved first, a shared valley between two peaks always ends up assigned to whichever peak is processed first (shortest first). This is the "water floods the shallowest valley first"
framing.

>Why this works: The shortest peaks have always `left_base` and `right_base` not overlapping with any other peak's `left_base` and `right_base`. That's why it's graphically sound that the shortest peaks get to claim the "shared valley" first, but as a contrast it can also manifest as a small bias in the peak boundaries' estimates. The following image displays the process step-by-step:
>![watershed_example](Plots/watershed_examples_series.png)
>In the leftmost plot, the smallest peak has been allocated the segment of the signal that's between its `left_base` and `right_base`. In the next plot, the same is done for the second smallest/highest of the three peaks. So far so good, but when it comes to the highest peak, its `left_base` extends all the way to the beginning of the signal. This causes the yellow area, belonging to the Gen 0 peak, being overlapped by the Gen 1 peak's area. This is then fixed, by shrinking the Gen 1 area to where Gen 0 area ends (or where the second smallest/highest peak's `right_base` is). Thus the result: no overlaps between the peak's boundaries, as can be seen from the rightmost plot.

### 7.5 `generate_peaks()` – output columns

Calls `detect_peaks` for you, then builds one row per detected peak, for
**both** the original and smoothed signal, so a species/site/year with `n_peaks=3` normally contributes up to
6 rows (3 original + 3 smoothed), fewer if `find_peaks` found less than `n_peaks` that year.

| Column | Original signal (`Filtered=False`) | Smoothed signal (`Filtered=True`) |
|---|---|---|
| `Gen` | Rank by peak position (between 0 and `n_peaks`-1) | same |
| `Position` | Day-of-year of the peak (jitter removed by rounding) | same, but from the smoothed signal's own peak location |
| `Left` / `Right` | Watershed boundary day-of-year (§7.4) | same, computed on the smoothed signal |
| `Height` | Integer-valued raw signal value at the peak | Raw smoothed value at the peak |
| `Abundance` | Integer-valued actual recorded count on the peak's day | same definition, evaluated at the smoothed signal's peak day |
| `Left_height` / `Right_height` | Integer-valued raw signal value at the boundary | Smoothed signal value at the boundary |
| `Left_abundance` / `Right_abundance` | Intefer-valued raw signal value at the boundary | **Also** the raw (not smoothed) signal value at the boundary – always drawn from the raw signal, on both row types, so you can compare "what the height columns say" against "what was actually counted" |
| `Integral` | Sum of raw values across the peak's window (same as `Total_abundance`) | Sum of the smoothed curve across the window (~ area under the smoothed curve) |
| `Total_abundance` | Rounded sum of raw values across the window | Same definition (always from the raw signal), so `Integral` and `Total_abundance` diverge on smoothed rows, but are identical on original rows |
| `Width` | Count of observation days inside the window (edge-corrected in §7.4) | same |
| `Filtered` | `False` | `True` |
| `Vol_maxFIN` | Joined in afterwards by `generate_peaks_csv`, the species' expected max generation count | same |

The overlap between `Integral`/`Total_abundance` and
`Left_abundance`/`Right_abundance`/`Left_height`/`Right_height` is
deliberate: it lets you compare "what the detection algorithm saw" against
"what was actually recorded," on the same row, whichever signal was used.

---

## 8. Class reference: `PeaksPostProcessing`

```python
PeaksPostProcessing(dataset, winters=False)
```

`dataset` must be a `Butterflies` object that already has `peaks_df` (i.e., `generate_peaks_csv()` has already run, or `PEAKS_FILE` was supplied at construction). Raises `AttributeError` otherwise.

On construction, it augments `peaks_df` with:

- `n_detected` – how many peaks were actually found for this `(Species, SiteID, Year, Filtered)` combination.
- `n_missing` – `Vol_maxFIN − n_detected`.
- `max_detected` – the larger of the original- vs smoothed-signal detection counts, for that `(Species, SiteID, Year)`.

### 8.1 `combine(df, favor='S')`

Where both the original and smoothed signal produced the same number of peaks for the same `(Species, SiteID, Year)`, keeps only one; the smoothed one if `favor='S'` (the default), the original one if `favor='O'`. This is a simple duplicate-resolution helper used internally by several other methods; you generally won't call it directly. In case when the original or the smoothed signal produced peaks than the other, the one with the most is chosen over the another (thus **combining** the peaks from the original and the smoothed signal, choosing whichever produced the most peaks).

### 8.2 `calculate_stats(combine=True, favor='S')`

Restricts to fully-detected site-years (`n_missing == 0`), then computes, per species and generation (combined across O/S if `combine=True` or kept
separate if `combine=False`), the median, IQR (25th/75th percentile) and IDR (10th/90th percentile) of `Position`, `Left`, and `Right`.

### 8.3 Distribution plots

- **`plot_peaks_distribution(species, *, kind='peaks', var='Position', quantiles='IQR')`**
  – a 2 × `n_peaks` grid (original signal on top, smoothed on the bottom;
  columns = "how many peaks were detected that year")either as a histogram of `var` or as vertical lines at each detected peak's position/height. Optional overlay: `quantiles='IQR'`, `'IDR'`, or `'MFP'`
  bands per generation, derived from the fully-detected site-years.
- **`plot_combined_peaks_distribution(species, *, favor='S', kind='peaks', var='Position', quantiles='IQR')`**
  – same idea, but a single row using `combine()`-deduplicated peaks, and restricted to site-years where the detected count **for this signal** matches the **max_detected**, which essentially means "use the signal that produced the most peaks compared to the other one" and break ties according to `favor`. E.g. If the smoothed signal produced only 2 peaks (due to for instance, too heavy smoothing), but the original one produced all 3, keep the original one.

### 8.4 `add_nullpeaks(combine, favor)`

The core post-processing step, and the most involved part of the code. For every `(Species, SiteID, Year)` where **fewer** peaks were detected than `Vol_maxFIN` expects, it tries to decide whether the missing generation(s) genuinely weren't there (in which case it inserts an explicit zero-abundance "null" peak) or whether there simply isn't enough information to say (in which case it leaves the missing generation's fields as `NA`, except `Gen`/`Vol_maxFIN`). Pseudocode first, matching the step numbers used in the detailed walkthrough below it:

```
function add_nullpeaks(combine, favor):

    # ---- Step 1: validate arguments ----
    require combine is not None or favor is not None
    require favor ∈ {'O', 'S'}

    # ---- Step 2: split detected peaks by expected voltinism ----
    uni, bi, tri ← peaks_df split by Vol_maxFIN ∈ {1, 2, 3}
    if not combine:
        uni, bi, tri ← keep only rows where Filtered == (favor == 'S')

    # ---- Step 3: reference generation windows (always from the ORIGINAL signal) ----
    stats ← calculate_stats(combine = False)          # per (Species, Filtered=False, Gen)

    # ---- Step 4: fully-detected site-years pass through unchanged ----
    allpeaks ← peaks_df where n_missing == 0
    allpeaks ← combine(allpeaks, favor) if combine else filter_by_favor(allpeaks, favor)
    nulls ← []

    # ---- Step 5: BIVOLTINE, exactly 1 of 2 peaks found ----
    for each lone peak p in bivoltine where n_detected == 1 (deduplicated per combine/favor):
        window ← does p fall in Gen0's or Gen1's window?
        other  ← the other generation
        if window resolves AND ≥2 visits fall inside `other`'s window:
            relabel p to its resolved Gen, if needed
            nulls.append( null peak for `other`:
                Position = nearest visit to its median position,
                Height   = actual recorded abundance that day,
                Abundance = 0 )
        else:
            nulls.append( UNRESOLVED placeholder for Gen1: only Gen/Vol_maxFIN set, rest NA )
        # p itself (possibly relabeled) is kept as-is

    # ---- Step 6: TRIVOLTINE, exactly 1 of 3 peaks found ----
    for each lone peak p in tri where n_detected == 1:
        # same idea as Step 5, but 3 windows; needs ≥2 visits in BOTH
        # of the other two windows before either missing Gen is confirmed
        ... (three-window version of Step 5) ...

    # ---- Step 7: TRIVOLTINE, exactly 2 of 3 peaks found ----
    for each pair (p0, p1) in tri where n_detected == 2, grouped by siteyear:
        # p0 = earlier detected peak, p1 = later detected peak
        pattern ← which two of {Gen0, Gen1, Gen2} do (p0, p1) match?
        if pattern resolves AND ≥2 visits in the one remaining window:
            relabel p0 / p1 to match the resolved pattern
            nulls.append( null peak for the missing generation )
        else:
            nulls.append( UNRESOLVED placeholder for Gen2 )
        # p0, p1 kept (relabeled per the resolved pattern, or unchanged)

    # ---- Step 8: "winters" mode only: resolve flat placeholder rows ----
    if self.winters:
        for each placeholder row (species, siteid, year, gen) with Position == NA:
            # species wasn't recorded at all this siteyear (see §5.4)
            nearest ← visit closest to Gen `gen`'s median position (original-signal stats)
            if ≥2 visits fall inside Gen `gen`'s window:
                nulls.append( null peak: Height = 0 (forced – no data to look up) )
            else:
                nulls.append( UNRESOLVED placeholder, unchanged )

    # ---- Step 9: concatenate and write to disk ----
    allpeaks ← concat(allpeaks, nulls)
    write_csv(allpeaks, '{filename}{suffix}.csv')
    return allpeaks
```

Walkthrough (each heading below corresponds to one pseudocode step):

**Step 1 – argument validation.** `combine` and `favor` must both be provided (`favor` must be `'O'` or `'S'`).

**Step 2 – split by voltinism.** `Vol_maxFIN == 1` (univoltine) is not considered, since single-generation species don't need missing-peak logic (there's nothing to disambiguate).

**Step 3 – reference windows.** However you set `combine`/`favor`, the "expected generation window" used to decide which generation a lone detected peak belongs to is always computed from the **original-signal** statistics (`calculate_stats(combine=False)`, `Filtered == False`). `favor` only affects deduplication of already-detected peaks (Steps 4, 5, 6, 7), never the reference windows used for the null-peak decisions themselves.

⚠️ The reference window used by the algorithm is determined by the median of `Left` and `Right` values for each (`Species`, `Gen`)-pair. This is a vague, circular argument (meaning, the data is used twice) made in the need for an expected window where the peak should be found, if there was any. Note however, that for multivoltine species, the reference window is defined half open for the first and last generations.

**Step 4 – fully detected site-years** Site-years that already have the expected count of peaks need no null-peak logic; they're deduplicated the same way as everywhere else and carried into the output as-is.

**Step 5 – bivoltine, exactly 1 of 2 peaks found:**

| Detected peak's position | Enough visits in the other window? | Result |
|---|---|---|
| At/before Gen 0's typical window | ≥2 visits in Gen 1's window | Keep as Gen 0; insert a null Gen 1 |
| At/after Gen 1's typical window | ≥2 visits in Gen 0's window | Relabel to Gen 1; insert a null Gen 0 |
| Neither, or not enough visits | – | Keep peak unchanged; Gen 1 row inserted with **no** position/height data (unresolved, not a confirmed null) |

**Step 6 – trivoltine, exactly 1 of 3 peaks found:** same idea, extended to three windows (Gen 0 / Gen 1 / Gen 2), each requiring ≥2 visits in **both** of the other two windows before the missing generations are confirmed as nulls; otherwise falls through to the unresolved case (both missing generations left as `NA`).

**Step 7 – trivoltine, exactly 2 of 3 peaks found:** checks which pair of windows the two detected peaks (`peak_0` = earlier, `peak_1` = later) fall into:

| Pattern | Missing generation | Relabeling applied |
|---|---|---|
| peak_0 in Gen 0, peak_1 in Gen 1, ≥2 visits in Gen 2's window | Null Gen 2 inserted | None needed |
| peak_0 in Gen 0, peak_1 in Gen 2, ≥2 visits in Gen 1's window | Null Gen 1 inserted | `peak_1` relabeled Gen 1 → Gen 2 |
| peak_0 in Gen 1, peak_1 in Gen 2, ≥2 visits in Gen 0's window | Null Gen 0 inserted | `peak_0` relabeled Gen 0 → Gen 1; `peak_1` relabeled Gen 1 → Gen 2 |
| None of the above | Gen 2 left unresolved (`NA`) | Both detected peaks kept as originally labeled |

**Step 8 – "winters" flat site-years (only when `winters=True`):** resolves the placeholder rows created back in §5.4 i.e. site-years where the species wasn't recorded at all. For each missing generation (also for the univoltine), it finds the nearest actual visit date to that generation's median expected position and, if there were ≥2 visits within the relevant window, inserts a null peak with `Height=0` (forced to zero here, rather than looked up from the data: The species has no recorded abundance column at all for that site-year, so there's nothing to look up). Otherwise, the row is left unresolved.

**Step 9 – write output.** `{DATA_PATH}{filename}{suffix}.csv`, where `filename` is `peaks_summer_postprocessed` (`winters=False`) or `peaks_winter_postprocessed` (`winters=True`), and `suffix` encodes the `combine`/`favor` choice (`_combined_fO`, `_combined_fS`, `_O`, or `_S`). While the final concatenation runs, a small background thread prints a `Concatenating...` spinner to the console – purely cosmetic, no effect on
the output.

---

## 9. `pipeline.py` – what actually runs

```python
class PeakExtractionPipeline:
    def __init__(self, DATA_PATH, DF_FILE, ST_FILE, TT_FILE): ...
    def run(self):
        butterflies = Butterflies(self.DATA_PATH, self.DF_FILE, self.ST_FILE, self.TT_FILE)
        for winters in [False, True]:
            butterflies.generate_peaks_csv(winters=winters)
            for combine, favor in [(True, 'O'), (True, 'S'), (False, 'O'), (False, 'S')]:
                ppp = PeaksPostProcessing(dataset=butterflies, winters=winters)
                ppp.add_nullpeaks(combine=combine, favor=favor)
```

One `Butterflies` object is built once. Then, for **each** of
`winters ∈ {False, True}`:

1. `generate_peaks_csv(winters=...)` re-runs peak detection over the whole dataset and **overwrites** `butterflies.peaks_df` in place.
2. For each of the 4 `(combine, favor)` combinations, a **fresh** `PeaksPostProcessing` is built from the current `peaks_df` (so it always reflects whichever `winters` pass just ran) and `add_nullpeaks(combine, favor)` is called, writing its own CSV.

Net result: **10 CSV files** written to `DATA_PATH` per full run:

| File | From |
|---|---|
| `peaks_raw.csv` | `generate_peaks_csv(winters=False)` |
| `peaks_raw_winters.csv` | `generate_peaks_csv(winters=True)` |
| `peaks_summer_postprocessed_combined_fO.csv` | `winters=False`, `combine=True`, `favor='O'` |
| `peaks_summer_postprocessed_combined_fS.csv` | `winters=False`, `combine=True`, `favor='S'` |
| `peaks_summer_postprocessed_O.csv` | `winters=False`, `combine=False`, `favor='O'` |
| `peaks_summer_postprocessed_S.csv` | `winters=False`, `combine=False`, `favor='S'` |
| `peaks_winter_postprocessed_combined_fO.csv` | `winters=True`, `combine=True`, `favor='O'` |
| `peaks_winter_postprocessed_combined_fS.csv` | `winters=True`, `combine=True`, `favor='S'` |
| `peaks_winter_postprocessed_O.csv` | `winters=True`, `combine=False`, `favor='O'` |
| `peaks_winter_postprocessed_S.csv` | `winters=True`, `combine=False`, `favor='S'` |

To point the pipeline at your own data, edit the four constants at the bottom of `pipeline.py`:

```python
DATA_PATH = '~/Desktop/Perhosten_kesa/Data/'   # must end with '/'
DF_FILE = 'Butterfly_toRecbase_V4_2Feb2026.csv'
ST_FILE = 'Butterflies_European&Maghreb_StateTable.csv'
TT_FILE = 'Butterflies_European&Maghreb_TraitsTable_wVolFIN.csv'
```

A full run does peak detection for every valid species × every accepted
site-year, twice (once per `winters` value) – for a large dataset this can
take a while; the `tqdm` progress bars are there so you can follow the progress.

---

## 10. Configuration & threshold quick-reference

| Setting | Default | Where |
|---|---|---|
| `effort_req[1]` | `at_latest=365, earliest=0, days_th=0` | `Butterflies.__init__` |
| `effort_req[2]` | `at_latest=365, earliest=0, days_th=0` | `Butterflies.__init__` |
| `effort_req[3]` | `at_latest=365, earliest=0, days_th=0` | `Butterflies.__init__` |
| `find_peaks` distance | `3` (sample points, not days) | `Peaks.detect_peaks` |
| `find_peaks` height (original signal) | `0`, i.e. **no threshold currently applied** | `Peaks.detect_peaks` |
| `find_peaks` height (smoothed signal) | `0`, by design (no sensible fixed cutoff exists) | `Peaks.detect_peaks` |
| Gaussian smoothing `sigma` | `7` days | `Peaks.detect_peaks` |
| Jitter magnitude | `1e-12 × day-of-year`, positive values only | `Peaks.detect_peaks` |
| Max generations supported | **3**, hard-coded throughout (colour lists, `effort_req` keys, the bivoltine/trivoltine null-peak logic) | whole file |
| Null-peak visit requirement | ≥2 visits within the relevant window | `PeaksPostProcessing.add_nullpeaks` |
| `calculate_stats` quantiles | 25/75 (IQR), 10/90 (IDR) | `PeaksPostProcessing.calculate_stats` |

---

## 11. Known limitations of the code

* The current implementation of the `Peaks.__temporal_gaussian_filter` doesn't truncate the Gaussian kernel window, which results in highly stretched peak boundary estimates for the smoothed signal's peaks. E.g. `scipy.gaussian_filter1d` has this and truncated window size is `2*round(4.0 * sigma)+1`. This should be thought through that is, what would be a sensible maximum window size for `Peaks.__temporal_gaussian_filter`.
* The reference window for the null peak addition is at the moment calculated from the already detected peaks, which does have a circular argument vibes in it. Either something else should be implemented for the "when the peak should have been observed, if we were there" -case, or the use of `median_Left` and `median_Right` should be properly investigated.
* Species-specific phenology thresholds, currently `at_latest`/`earliest` only vary by voltinism level, not by whether a species is an early- or late-flying multivoltine species (e.g. *Aglais io* vs. *Araschnia levana*, both bivoltine but with different expected flight timing). This can be also done by post-filtering the resulting data.

### 11.1 `LineID = 0` is encoded to mean "missing"

Since pandas can't natively store an integer column with `NA` values without upcasting to float, a genuinely missing `LineID` is coerced to `0`. This is a real, intentional constraint of the current code, not something to "fix" but just worth knowing if you ever see a `LineID` of exactly `0` and wonder whether that's a real transect section or a stand-in for "unknown." It doesn't affect peak extraction, since everything downstream works at the summed, transect-total (`SiteID_0`) level.

---

## 12. Weather covariates (`weather_covariates.R`, `percentiles.R`, `indices.R`)

This stage is **R**, not Python. It picks up the downstream of `pipeline.py`, reads the postprocessed peaks CSVs (§9) and, to each (`Species`, `SiteID`, `Year`)-triplet, attaches a set of climate-index covariates calculated on a user-specified interval. Three files, each doing one job:

| File | Job |
|---|---|
| `percentiles.R` | Builds a 365-row table of day-of-year climatological percentile thresholds (§12.3) |
| `indices.R` | Defines the 51 individual weather covariates (§12.6) and the shared `config` parameters (§12.4); auto-runs `percentiles.R` if its output doesn't exist yet |
| `weather_covariates.R` | The wrapper: decides *which* days to evaluate per species/site/year (§12.2), computes every index over that window, and writes the result out |

The R-script is built using the `tidyverse` collection of packages. However, it uses `data.table` for the tabular datasets instead of `tibble`. Install the tidyverse collection by running
```R
install.packages("tidyverse")
```

The pipeline depends heavily on the weather data, which is referred as `weather_dt` here. The required columns:

| Column | Used for |
|---|---|
| `SiteID` | Corresponds to `SiteID_0` defined in §4.1 |
| `Year`, `Date` | Throughout. `Date` is mutated into IDate class. |
| `meanTemp`, `minTemp`, `maxTemp`, `precipitation`, `snow` | The derived indices/covariates are based on these raw variables. The precise definitions can be found on en.ilmatieteenlaitos.fi/gridded-observations-on-aws-s3 |

> **Notation used throughout this section:** `TX_d` = daily maximum temperature, `TN_d` = daily minimum, `TM_d` = daily mean, `RR_d` = daily precipitation, `SNOW_d` = daily snow cover. All on day *d* within whatever window is currently being evaluated. `N` = number of days in that window. `doy(d)` = day-of-year of *d*. `TX90th(doy)`, `TN10th(doy)`, etc. refer to the day-of-year-specific percentile thresholds from §12.3; `T95` is the one *non*-day-of-year threshold, from §12.4.

### 12.1 How this connects to the Python output

`weather_covariates.R` loops over the same four `combine`/`favor` suffixes used by `PeaksPostProcessing.add_nullpeaks` (§8.4, §9) and, for each one, reads a postprocessed peaks CSV, computes covariates, and writes a matching `peaks_and_covariates*.csv`.

### 12.2 `siteyear(weather_dt, siteid, years, interval)` slices the weather data appropriately
Main idea: Slice the weather data for the given site-year, and for the given time interval given in day-of-year. In cases when
1. `siteid` isn't found in `weather_dt$SiteID`,
2. any of the `interval` endpoints is `NA`,
3. there isn't any data for the `interval` in question,
`siteyear` returns an empty data.table.

Additionally, if `interval[1] >= interval[2]`, the helper wraps around the New Year automatically, returning the rows until `interval[1]` on `year+1`.

### 12.3 `compute_variables(dt, Feb29th=FALSE)` calculates all the indices for a given `data.table` with the required columns
This is nothing complicated. Just checks that the input `dt` is non empty and has the required columns of what the indices depend on and calls each index from `indices.R` with `dt` as an input. If some of the required columns is missing, stops the execution and tells what the columns are. If `dt` is empty (see e.g. the cases in §12.2), returns a named list of `NA`s for the indices. If nothing fails, returns a named list of the calculated indices.

⚠️ **February 29th**
>On leap years, there are 366 days due to the additional February 29th. This mixes up the calculation of intra-annual indices especially when the index is based on number of days within a time interval. To avoid an implementation of a, possibly complicated and slowing, functionality to handle this, the February 29th observations were removed from the weather data and the day-of-year for leap-years corrected by offsetting by 1. According to my best knowledge, this is the general workaround used by climatologists. The R-code to do this goes as
```R
weather_dt <- data.table::fread('../Data/weather-covariates-1998-2023.csv')
 
weather_dt$Date <- as.IDate(weather_dt$Date)
weather_dt <- weather_dt[, doy:=yday(Date)]

weather_dt <- weather_dt[!(month(Date) == 2L & mday(Date) == 29L)]
weather_dt <- weather_dt[lubridate::leap_year(Date) & month(Date) > 2L, doy := doy -1L]
```
>Note however, that the REC-dataset contains observations from leap years. This can appear as a tiny bias in the weather calculations, but the proper sensitivity analysis for discovering the magnitude of this is left as a further development idea (§13).

### 12.4 `generate_weather_covariates(wide, weather_dt, start_col  = 'start', end_col = 'end')`

>Depending on the application, the weather covariates can be calculated for the time intervals between peak positions, within peak widths, before the occurence of the first peak for each site-year. The formatting of the table are left for the end user, but here are presented the examples for the between peak positions and fixed time interval -calculations

`generate_weather_covariates` is the wrapper for for `compute_variables()`. It expect the correctly formatted peaks data: In a wide format along the column `Gen`, so that each row in `wide` corresponds to a (`Species`, `SiteID`, `Year`) triplet.

`start_col` and `end_col` indicate the column names in `wide`, that correspond to the left and right values passed to `siteyear`. This means that **these are required columns in `wide`**. By default, these are "start" and "end", so you should define these for `wide` yourself and additionally use other names, if you pass the correct names to `start_col` and `end_col`.

The function iterates over all site-years, calculates the weather covariates for each time interval defined by `start_col` and `start_col`, and returns `wide` with the calculated indices appended to each row.

The required columns for the formatted peaks data (`wide`):
| Column | Used for | Note |
|---|---|---|
| `Species` | Not used for calculation, only as an index. (Used troughout in warning messages and the progress bar though.) |
| `SiteID` | Get the transect's weather weather data | Some of the indices use `SiteID` as well. Please familiarize yourself to the definitions below. |
| `Year` | Get the specific site-year's weather data | In `prepare_winter()` below, the `Year` column corresponds to the year of `start`, i.e. `Year1`
| `start`, `end` (or the user-defined names, must be passed to `start_col` and `end_col`) | Passed as `interval=c(start[i], end[i])` to `siteyear()` (§12.2) |

### 12.5 helpers `prepare_summer()` and `prepare_winter()` for the between-peaks and fixed time interval calculation.
Both of these are helpers in the sense that they wrap the formatting of the peaks table from the Python script into the expected format. `prepare_summer()` is reserved for the within-year table and `prepare_winter` for the yearpair table.

`prepare_summer()` does the following steps:
1. It splits the data to bivoltine and trivoltine species,
2. for the trivoltine species, encodes the pseudo-species "_Aglais urticae 1_" and "_Aglais urticae 2_" as described in §12.4 and binds these with the bivoltine data and
3. casts the resulting data into wide format along variable `Gen`, so that the peak properties become generation-specific (e.g. `Position_0` and `Position_1`). This results in one row per a (`Species`, `SiteID`, `Year`) triplet.

`prepare_winter()` differs only slightly from the summer-case.
1. It extracts the first and last year of `YearPair` into `Year1` and `Year2` and defines a new categorical variable `Endpoint` as follows:
    - If `Year` = `Year1`, then `Endpoint` = "Year1". If `Year` = `Year2`, then `Endpoint` = "Year2". So `Endpoint` marks if a (`Species`, `SiteID`, `Year`)-triplet corresponds to the first or the last of the `YearPair`.
2. splits the data to univoltine, bivoltine and trivoltine species,
3. performs the same pseudo-species encoding as described above,
4. casts the resulting data into wide format along variables `Gen` and `Endpoint`, so that the peak properties become generation and yearpair -specific (e.g. `Position_0_Year1` and `Position_1_Year1`). This results in one row per a (`Species`, `SiteID`, `Year`) triplet.
5. Renames the `Year1` into `Year`.


### 12.6 The day-of-year percentile calculation (`percentiles.R`)

Several indices (§12.6, Groups C and F) compare a day's temperature or precipitation against "what's normal for this time of year on this transect," rather than a fixed threshold. `calculate_percentiles(dt, window=5)` builds that baseline once, for the whole multi-year weather record:

For every transect: For every calendar day-of-year `d` from 1 to 365, pool **every observation within `±window` days of `d`, across all years** in the record (1998–2023; wraparound is handled at the Dec 31 / Jan 1 boundary), then compute:

| Column | Percentile of | Variable |
|---|---|---|
| `TN10th` / `TN90th` | 10th / 90th | `minTemp` |
| `TX10th` / `TX50th` / `TX90th` | 10th / 50th / 90th | `maxTemp` |
| `RR95th` / `RR99th` | 95th / 99th | `precipitation` |
| `SNOW10th` / `SNOW50th` / `SNOW90th` | 10th / 50th / 90th | `snow` |

With the default `window=5` (an 11-day pooling window), this produces a list (indexed by SiteID) of 365-row tables, cached to `percentiles365.rds`. `indices.R` regenerates it automatically if that file doesn't already exist. `TN10th(transect, doy(d))` in the formulas below means "look up the value in this table's `TN10th` column for row `doy(d)`."

### 12.7 `config` – shared parameters

| Name | Value | Used by |
|---|---|---|
| `highTX` | 25 (°C) | `SU` |
| `highTN` | 20 (°C) | `TR` |
| `n` | 5 (°C) | `GDDgrown` (growing-degree-day base temperature) |
| `minRR` | 1 (mm) | "wet day" threshold – `SDII`, `CDD`, `CWD`, `R95p`, `R99p`, `PRCPTOT`, `R95pTOT`, `R99pTOT` |
| `nn` | 5 (mm) | `Rnnmm` |
| `percentiles` | the 365-row table from §12.6 | every percentile-based index |
| `T95` | 95th percentile of daily mean temp, computed **once** across the *entire* multi-year record. The only percentile that is **not** day-of-year-specific | heatwave detection (§12.8) |

### 12.8 Heatwave detection – the EHF building blocks

`HWN`/`HWF`/`HWM`/`HWA` (Group G, §12.6) are all built on the **Excess Heat Factor (EHF)**, following the same logic as Nairn & Fawcett's heatwave definition referenced in the script's own comments:

```
Tmean_d  = (TX_d + TN_d) / 2
T3_d     = mean(Tmean over the 3 days ending on d)                  # right-aligned
T30_d    = mean(Tmean over the 30 days ending 3 days before d)      # right-aligned, then shifted 3 days
EHIsig_d  = T3_d − T95(transect)
EHIaccl_d = T3_d − T30_d
EHF_d     = EHIsig_d × max(1, EHIaccl_d)
heatwave_d = TRUE  iff  d belongs to a run of consecutive days with
                        EHF > 0 whose total length is ≥ 3
```

`EHIsig` ("significance") measures how hot the last 3 days were relative to the *climatological* extreme (`T95`); `EHIaccl` ("acclimatisation") measures how much hotter the last 3 days were relative to the preceding month, excluding the most recent 3 days. `EHF` combines both, and only sustained (≥3-day) stretches of positive `EHF` count as an actual heatwave.

### 12.9 The covariate table

All 51 indices, grouped by theme. `Category` is the tag in the code (`'summer'`, `'winter'`, or both) (Again, descriptive only, not currently used to filter computation (§12.2, step 6).)

**Group A – absolute-threshold day counts**

| Name | Category | Description | Formula |
|---|---|---|---|
| `FD` | summer | Frost days | `\|{d : TN_d < 0}\|` |
| `SU` | summer | Summer days | `\|{d : TX_d > highTX}\|` |
| `ID` | winter | Icing days | `\|{d : TX_d < 0}\|` |
| `TR` | summer | Tropical nights | `\|{d : TN_d > highTN}\|` |
| `TXge30` | summer | Hot days | `\|{d : TX_d ≥ 30}\|` |
| `TXge35` | summer | Very hot days | `\|{d : TX_d ≥ 35}\|` |
| `TNlt2` | both | Days below 2 °C | `\|{d : TN_d < 2}\|` |
| `TNltm2` | both | Days below −2 °C | `\|{d : TN_d < −2}\|` |
| `TNltm20` | winter | Days below −20 °C | `\|{d : TN_d < −20}\|` |
| `TMge5` | summer | Days TM ≥ 5 °C | `\|{d : TM_d ≥ 5}\|` |
| `TMlt5` | summer | Days TM < 5 °C | `\|{d : TM_d < 5}\|` |
| `TMge10` | summer | Days TM ≥ 10 °C | `\|{d : TM_d ≥ 10}\|` |
| `TMlt10` | summer | Days TM < 10 °C | `\|{d : TM_d < 10}\|` |

**Group B – extremes & basic summary stats**

| Name | Category | Description | Formula |
|---|---|---|---|
| `TXx` | both | Highest daily max temp | `max_d(TX_d)` |
| `TNx` | both | Highest daily min temp | `max_d(TN_d)` |
| `TXn` | both | Lowest daily max temp | `min_d(TX_d)` |
| `TNn` | both | Lowest daily min temp | `min_d(TN_d)` |
| `DTR` | both | Mean daily temperature range | `(1/N) · Σ_d (TX_d − TN_d)` |
| `ETR` | both | Extreme temperature range | `max_d(TX_d) − min_d(TN_d)` (= `TXx − TNn`) |
| `TMm` | both | Mean daily mean temp | `(1/N) · Σ_d TM_d` |
| `TXm` | both | Mean daily max temp | `(1/N) · Σ_d TX_d` |
| `TNm` | both | Mean daily min temp | `(1/N) · Σ_d TN_d` |

**Group C – day-of-year-percentile-based temperature indices**

| Name | Category | Description | Formula |
|---|---|---|---|
| `TN10p` | both | Fraction of days below the local 10th-pct min temp | `(1/N) · \|{d : TN_d < TN10th(transect, doy(d))}\|` |
| `TN90p` | both | Fraction of days above the local 90th-pct min temp | `(1/N) · \|{d : TN_d > TN90th(transect, doy(d))}\|` |
| `TX10p` | both | Fraction of days below the local 10th-pct max temp | `(1/N) · \|{d : TX_d < TX10th(transect, doy(d))}\|` |
| `TX90p` | both | Fraction of days above the local 90th-pct max temp | `(1/N) · \|{d : TX_d > TX90th(transect, doy(d))}\|` |
| `TXgt50p` | both | Fraction of days at/above the local median max temp | `(1/N) · \|{d : TX_d ≥ TX50th(transect, doy(d))}\|` |
| `WSDI` | summer | Warm-spell duration: total days in runs (≥6 days) above the local 90th-pct max temp | `Σ over runs r (length(r) ≥ 6, TX above threshold throughout r) of length(r)` |
| `CSDI` | winter | Cold-spell duration: total days in runs (≥6 days) below the local 10th-pct min temp | `Σ over runs r (length(r) ≥ 6, TN below threshold throughout r) of length(r)` |

**Group D – growing degree days**

| Name | Category | Description | Formula |
|---|---|---|---|
| `GDDgrown` | summer | Growing-degree-day sum (base = `n`, 5 °C) | `Σ_d max(TM_d − n, 0)` |

**Group E – precipitation: absolute threshold & summary**

| Name | Category | Description | Formula |
|---|---|---|---|
| `Rx1day` | both | Wettest single day | `max_d(RR_d)` |
| `SDII` | both | Mean wet-day precipitation intensity | `mean_{d : RR_d ≥ minRR}(RR_d)` |
| `R10mm` | both | Days with ≥10mm precipitation | `\|{d : RR_d ≥ 10}\|` |
| `R20mm` | both | Days with ≥20mm precipitation | `\|{d : RR_d ≥ 20}\|` |
| `Rnnmm` | both | Days with ≥`nn` (5mm) precipitation | `\|{d : RR_d ≥ nn}\|` |
| `CDD` | both | Longest dry spell | `max` run length of consecutive `d` with `RR_d < minRR` (`0` if none) |
| `CWD` | both | Longest wet spell | `max` run length of consecutive `d` with `RR_d ≥ minRR` (`0` if none) |
| `PRCPTOT` | both | Total wet-day precipitation | `Σ_{d : RR_d ≥ minRR} RR_d` |

**Group F – precipitation: percentile-based**

| Name | Category | Description | Formula |
|---|---|---|---|
| `R95p` | both | Total precip from very-wet days | `Σ_{d : RR_d ≥ minRR, RR_d > RR95th(transect, doy(d))} RR_d` |
| `R99p` | both | Total precip from extremely-wet days | `Σ_{d : RR_d ≥ minRR, RR_d > RR99th(transect, doy(d))} RR_d` |
| `R95pTOT` | both | % of total precip from very-wet days | `R95p / PRCPTOT` |
| `R99pTOT` | both | % of total precip from extremely-wet days | `R99p / PRCPTOT` |

**Group G – heatwave (EHF-based; see §12.5 for `EHF_d`/`heatwave_d`)**

| Name | Category | Description | Formula |
|---|---|---|---|
| `HWN` | summer | Number of heatwave events | count of maximal runs where `heatwave_d = TRUE` |
| `HWF` | summer | Heatwave frequency (days) | `Σ_d 1[heatwave_d]` |
| `HWM` | summer | Mean heatwave magnitude | `mean_{d : heatwave_d}(EHF_d)`, or `0` if no heatwave days |
| `HWA` | summer | Heatwave amplitude (peak intensity) | `max_{d : heatwave_d}(EHF_d)`, or `0` if no heatwave days |

**Group H – snow**

| Name | Category | Description | Formula (as written) |
|---|---|---|---|
| `SNOWTOT` | winter | Total accumulated snow | `Σ_d SNOW_d` |
| `SNOWm` | winter | Mean snow cover | `(1/N) · Σ_d SNOW_d` |
| `SNOWx` | winter | Maximum snow cover | `max_d(SNOW_d)` |
| `SNOW10pTOT` | winter | Contribution from extremely little snow cover | `Σ_{d : SNOW_d > SNOW10th(doy(d))} SNOW_d / SNOWTOT` |
| `SNOW90pTOT` | winter | Contribution from extremely snowy days | `Σ_{d : SNOW_d > SNOW90th(doy(d))} SNOW_d / SNOWTOT` |

---

## 13. Not-yet-implemented sections & further ideas

**Not yet implemented:**
* Regression modelling pipeline.

**Ideas noted for future work:**
* Fine-tuning the site-year effort filtering to account for how many peaks were actually detectable, rather than discarding site-years purely on visit-count thresholds before detection is even attempted.
* February 29th observations are removed from the weather data (and the following days' day-of-year re-numbered so the year still runs 1–365 – §12) but not from the REC dataset (§4.1) (a discrepancy that hasn't been resolved yet). In practice this means, in leap years, a given calendar date's `doy` is one higher on the REC/peaks side than on the weather side from March onward.
* Parallelizing the intensive computations using e.g. Bodo library 

# polycdcat 0.5.1 (CRAN pretest follow-up)

## Fixes required by the CRAN incoming check

- `inst/CITATION` no longer calls `utils::packageDescription()`. That call
  fails while the package is being checked but not yet installed, and produced
  "Problems when reading CITATION file: no package 'polycdcat' was found".
  The file now uses the `meta` object that `utils::readCitationFile()` supplies,
  so `citation("polycdcat")` works in both situations.
- The `Description` field was rewritten in plain words so that the CRAN
  incoming spell check (`aspell`, en_US + en_GB) reports no unknown words.
  The method acronyms and the author names it used to list now appear only in
  the help pages, where each is defined.

No code, no examples and no tests changed; the checks were re-run in full.

# polycdcat 0.5.0 (polytomous nonparametric module npoly; audit revisions for ppoly)

## New in this version

- `n01_gen_Q()` and `p01_gen_Q()` gained a **probability mode**: `p_attr`
  draws each item's attribute set with `K` independent Bernoulli trials, the
  same construction the polytomous modules use for `Qc`, instead of the fixed
  counts of `prop_att`. `p_attr = NULL` (default) keeps the old behaviour bit
  for bit, so no existing result changes. `max_attempts` bounds the redraws for
  empty draws and the number of fallbacks is stored in the `"n_fallback"`
  attribute. At `K = 5`, `p_attr = 0.2` produces about 61% single-attribute
  items; `p_attr = 0.42` reproduces the density of the default count design.
  The two dichotomous modules share the construction, so the same arguments and
  seed give the same matrix.
- Code comments in the core files (`*-run.R`, `*-bank.R`, `*-select.R`,
  `*-utils.R`) were expanded from 20% to 40% of the code lines, so the
  implementation can be read without reverse engineering the formulas; no
  executable line changed.

## New module

**Polytomous scoring x nonparametric** (prefix `npoly_`), using seq-GNPED as the
classification framework and MD-NDI (Li, Zheng, Kang & Zeng, 2023) with its
generalized version GMD-NDI for item selection. Fully isolated from p01 / n01 /
ppoly; only `R/00-common.R` is shared.

## Naming convention (established in this version)

Two **orthogonal** dimensions, with the old names for reference:

| Dimension | Value | Meaning | Old name |
|---|---|---|---|
| `frame` | **`"ed"`** | Reference quantity `IRP = sum_h eta^(c)` (integer) | `"md"` |
| `frame` | **`"ged"`** | Reference quantity `esc = sum_h eta^(w)` (continuous, needs calibration) | `"gmd"` |
| `level` | **`"score"`** | Sum over h first, then compare scores | -- |
| `level` | **`"category"`** | Compare category responses step by step (same level as Eq. 15) | -- |

- The old values `"md"` / `"gmd"` are retired; passing them raises
  `'arg' should be one of "ed", "ged"`.
- `npoly_md()` is renamed **`npoly_ed()`**; `R/npoly-select-md.R` is renamed
  `R/npoly-select-ed.R`; the internal `.npoly_md_score_scale()` becomes
  `.npoly_ed_score_scale()`.
- The method names `MD_NDI` / `GMD_NDI` are unchanged (they follow the paper).

### The four combinations

| `frame` | `level` | Use |
|---|---|---|
| `ed` | `score` | MD-NDI (the MDD classification of paper 2) |
| `ed` | `category` | uncalibrated version of Eq. (15) |
| `ged` | `score` | **GMD-NDI default** |
| `ged` | `category` | **seq-GNPED version** |

Under `ed` the two levels are **identical**; they differ only under `ged`.

### Three quantities from one source

Distance, weights and the pattern estimate must all use the same `level`.
`npoly_run()` controls all three with a single `dist_level`; the reference used
for classification is controlled separately by `estimate_frame`
(`"auto"` / `"ed"` / `"ged"`), and `"auto"` picks `ged` when the bank is
calibrated and `ed` otherwise.

## Main features

- `npoly_gen_Qc()`: category-level Qc; with `restricted = TRUE` the step
  attribute sets are **disjoint and non-empty** (the form of Table 1 in the
  paper); `n_categories` accepts `c("1:50" = 2, "51:100" = 3)`, `c(2, 2, 3)`
  and `c("2" = 10, "3" = 20)`.
- `npoly_gen_data()`: delegates to `GDINA::simGDINA(sequential = TRUE)` with the
  same interface as `ppoly_gen_data()`; `att.dist` supports uniform /
  higher.order / mvnorm / an external `attribute` matrix.
- `npoly_bank()`: only Qc is needed; `eta^(c)`, `eta^(d)`, `IRP` and the
  collapsed classes are all derived from Qc. `eta_w` comes from
  `npoly_calibrate()` (`NULL` means uncalibrated, so GMD is unavailable).
- `npoly_calibrate()`: the seq-GNPED weight iteration (Eqs. 14-16); empty
  collapsed classes and zero denominators take `w_hat = 1`, out-of-range values
  are truncated to `[0, 1]`.
- Item selection: `MD_NDI` / `GMD_NDI` / `RANDOM`; indices `npoly_index()`,
  `npoly_ed()`.
- Termination: `npoly_stop_fixed/mdrm/drdsm/ndbi()` (NDBI uses scheme B:
  `p_j = sum_c w_c * 1{IRP_j(c) >= 1}`).
- Quota `quota`: for fixed-length tests, how many items of each category to
  administer; `sum(quota)` must equal the fixed length.
- Main loop `npoly_run()`: `estimate_frame` / `dist_level` / `quota` / `curve`.
- Indices `npoly_indices()` (12 + K), `npoly_precision_curve()`,
  `npoly_score_accuracy()` (score accuracy paired with the selection method:
  MD -> `IRP`, GMD -> `esc`).

## Issues fixed during development

1. **Qc row order**: if the input matrix rows were not in category order, the
   `eta` values accumulated in the wrong order. The validator now always sorts
   by `(item id, category id)`.
2. **Non-integer ids**: item/category ids such as 1.5 passed validation and
   misaligned `items` with the internal `1..J` indices. Integer validation added.
3. **Ties**: with few items ties are very common (about 37% at L = 10), and
   always taking the first one biases the estimate **systematically low**
   (mean mastered attributes 1.03 at L = 2 against a true 1.81). Ties are now
   broken at random by default, and `npoly_run(seed =)` makes it reproducible.
4. **`est` disagreeing with the last point of the curve**: the main loop called
   `npoly_estimate()` a second time, which could return a different answer when
   ties are broken at random. It now reuses the last estimate of the loop.
5. **Quota and the first item**: when the first item fell in a category not
   covered by the quota, the error was an obscure dimension mismatch. It is now
   an explicit error.

## Audit round: ppoly / npoly fixes (2026-12)

Both polytomous modules were reviewed file by file: 24 + 24 exported functions
across 9 + 9 source files, with boundary and consistency checks added on top of
the existing 2 000+ assertions. Changes are listed per module.

### ppoly (polytomous parametric)

| Issue | Consequence | Fix |
|---|---|---|
| `first_item` was not range-checked | `J+5` raised `subscript out of bounds`; `0` raised a length error | 1..J validation added, with the same wording as npoly |
| Qc rows were not sorted | the IRP accumulated in row order, so a reversed order **silently produced wrong values** | the validator sorts by `(item, step)` |
| `restricted` only guaranteed "not all identical" | steps of one item could **share attributes** (14 of 20 items overlapped) | changed to a **partition**: steps disjoint and non-empty, so the step cap tightens from `2^K-1` to `K` |
| `n_categories` only accepted the "item count" form | inconsistent with npoly | all three forms added (vector / `"1:50"` ranges / item counts) |
| `ppoly_gen_data` lacked parameters and return fields | inconsistent with npoly | added `higher.order.parm`, `mvnorm.parm`, `attribute`; returns `irp` and `p_step` |
| `ppoly_bank_from_parms` called `set.seed(1)` internally | silently reset the caller's random stream | new `.ppoly_preserve_seed()` restores the stream on entry and exit |
| `ppoly_run` had no `quota` | inconsistent with npoly | added `quota` (same semantics, validation and wording), and `allowed` in `ppoly_index()` |
| `K` disagreeing with the attribute columns of Qc | raised `subscript out of bounds` | consistency check added |
| `probs` given as a data.frame | raised `default method not implemented for type 'list'` | converted to a matrix; non-numeric input raises an explicit error |
| `over` changed the number but the name stayed `over_02` | a 0.3 threshold was still called `over_02` | 0.2 keeps `over_02`; other thresholds use `over_XX` |
| `as.data.frame` lacked the label columns | inconsistent with npoly | added `selection`, `estimator` |
| Results carried `bank$fit` | 411 KB per result | the copy inside the result drops `fit` (65 KB); the bank itself is untouched |
| Generating data for a single-item Qc | GDINA crashed on a dropped dimension | explicit guard added |

### npoly (polytomous nonparametric)

| Issue | Consequence | Fix |
|---|---|---|
| `eta_w` did not check "constant within a collapsed class" | a hand-supplied `eta_w` that violates the model was silently accepted, distorting distances and item selection | validation added: a within-class range above 1e-8 raises an error naming the item, the step and the attributes measured |
| No warning when calibration did not converge | `converged = FALSE` was only stored in `$calibration` | `warning()` now issued, suggesting a larger `max_iter` |
| `npoly_weights()` accepted `+/-Inf` | returned `NaN` | now raises an error: `d` must not contain `+/-Inf` |
| `quota` with a random first item | when the first item's category was outside the quota, `quota_left[cl] <- ...` lengthened the vector and raised a "replacement length" error | with a quota, the first item is drawn **only from categories the quota covers** |
| Results carried the calibration by-product `weights` | oversized results | the copy inside the result drops `weights`; the bank itself is untouched |

### Consistency between the two modules now

| Item | Status |
|---|---|
| The three `n_categories` forms | consistent |
| `restricted` = partition (disjoint + non-empty) | consistent |
| Signature, defaults and return fields of `*_gen_data` | **identical character by character and element by element** |
| Data generated from the same parameters and seed | bit-identical |
| Names of the 12 + K indices | consistent |
| `first_item` validation | consistent |
| `quota` semantics and error wording | consistent |
| `over` naming rule | consistent |

### Verification

| Item | Result |
|---|---|
| Unit tests | 2 456 assertions (45 files), 0 failures |
| Feature coverage `scripts/coverage-npoly.R` | 91 checks, 0 failures |
| End-to-end acceptance `scripts/acceptance-npoly.R` | 57 checks, 0 failures |
| Module isolation | passed |
| `R CMD check` | 0 ERROR, 1 non-ASCII warning |

### New documentation

- the npoly prerequisite note (`docs/npoly-prerequisites.md` in the source repository): the three thresholds (data model / `in_between` /
  `N0`) and the decision flow.
- the polytomous parametric vs nonparametric comparison (`docs/poly-vs-npoly.md` in the source repository): 8 methods x 4 conditions under seq-GDINA data.
- `vignettes/npoly.Rmd` (10 sections), the npoly replication report,
  the npoly development notes.
- `scripts/bank-quota-234.R`: builds a bank with one third each of 2/3/4-category
  items (by default from **fitted** parameters).


## Wrap-up round: interface alignment across the four modules (2026-12)

Following the previous audit round, `p01` and `n01` were reviewed as well and
the interfaces of all four modules were aligned. These changes **do not alter
any random result** (except where noted); they add validation and parameters,
fix boundaries and speed things up.

### p01 / n01 (0/1 scoring)

| Issue | Consequence | Fix |
|---|---|---|
| 20 of the 33 `p01` exports had no `@examples` (60%) | documentation density clearly below the other three modules | all filled in; 33/33 now have examples |
| `p01_run` / `n01_run` had no `first_item` | the first item could not be fixed when comparing methods | parameter added; when supplied it **overrides** `start` |
| `first_item` conflicted with `start = "Q"/"R"` | the fixed first item consumed the `t = 1` start-up slot, so there was one start-up step fewer and one attribute left untargeted | new `k_rule` counter that counts **only rule-chosen items**, so the K start-up steps are no longer reduced |
| `p01_run` could only pass the start-up matrix via `args = list(R = ...)` | two different spellings vs `n01_run(R =)` | `p01_run` gained `R =`, resolved as "`R` first, then `args$R`"; the old form still works |
| `p01_indices` / `n01_indices` had no `over` parameter | the over-exposure threshold was fixed at 0.2 | `over` added; 0.2 is still called `over_02`, other thresholds use `over_XX` (consistent with the polytomous modules) |
| Results only had `elapsed` | inconsistent with `time` in the polytomous modules | `time` is now also provided; `elapsed` is kept |
| The argument order of `p01_run` differs from the polytomous modules | positional calls pass the termination object to the estimator | a warning in `@section` only; the order is **not** changed (breaking) |

### Fixes common to all four modules

| Issue | Consequence | Fix |
|---|---|---|
| The TOR guard in `ppoly` / `npoly` read "return NA when `N < 2` or `J < 2`" | wrongly returned `NA` at `N = 1` (`var(er)` only needs `J >= 2`) | changed to test `J < 2L` only |
| `as.data.frame` column structure differed across modules | `p01` had only 4 columns (`A1..AK + test_length`), `n01` lacked `selection`/`estimator` | unified to 13 columns: `id, test_length, pattern, true_pattern, correct, est_A*, true_A*, selection, estimator`; `npoly` adds `estimate_frame`/`dist_level` |
| `attribute` was transposed at `N = 1` | GDINA drops `attribute` to a vector for a single examinee, `as.matrix()` gives `K x 1`, and `run(truth = )` raised a dimension error | all four generators now return `1 x K` |
| `ppoly` / `npoly` crashed when generating data at `N = 1` | `att.Prob` lost a dimension when GDINA drew attributes | generate with 2 examinees, then keep row 1 |
| `test_length_sd = NA` at `N = 1` | inconsistent with `0` in the polytomous modules | changed to `if (N > 1) sd else 0` |

### Performance: registry caching

In all four modules `*_index()` rebuilt the method registry `data.frame` on
every item selection (about 0.39 ms). Over 30 000 selections that wasted 12
seconds. The registry is now cached per module (`.p01_registry()` etc.), while
every call still returns a fresh table.

| Module | Before | After | Speed-up |
|---|---|---|---|
| p01 (J=300, N=1000, L=30) | 57.3 s | **27.6 s** | **2.07x** |
| n01 | 54.4 s | **22.8 s** | **2.39x** |
| ppoly | 27.2 s | **15.2 s** | **1.79x** |
| npoly | 59.1 s | **40.2 s** | **1.47x** |

### Verification

| Item | Result |
|---|---|
| Unit tests | **2 520 assertions (46 files), 0 failures** |
| Module isolation `tools/check-modules.R` | passed |
| `R CMD check` | 0 ERROR, 0 NOTE, 1 non-ASCII warning |
| Large-bank benchmark | `scripts/perf-*`, J=300, K=6, N=1000, L=30, peak memory 115 MB |

### Documentation and formula corrections

- the n01 formula manual (`docs/n01-formulas.md` in the source repository): the `HD_NDI` formula had been written as a sum of squares;
  it is actually a **mean absolute deviation**. Three table rows also had
  unescaped pipes (`|eta_w|` -> `abs(eta_w)`). Two known deviations were added:
  the `HD_NDI` definition, and the non-reproducibility of `n01_sel_gdwir()`
  without `est`.
- the ppoly replication report: after the restricted definition of `ppoly_gen_Qc()`
  became a **partition**, every number in sections 2.2, 4.1, 4.2 and 5 was
  recomputed (GDI no longer wins; MPWKL is first in 7 of 8 conditions).
- the polytomous parametric vs nonparametric comparison (`docs/poly-vs-npoly.md` in the source repository): new section 4bis, "boundary conditions: when
  the nonparametric method really wins" -- it records the cell where GMD_NDI
  scored 0.8500 against GDI 0.8300 at N=100, L=10, and explains why the later,
  larger-bank experiments did not reproduce it (the difference lies in the
  **total number of steps** at L=10: 20 steps against 39-50).
- Six paper-2 experiment reports and the corresponding `scripts/12`-`scripts/16`
  were added, see the paper-2 reports; the paper-2 score-accuracy summary separately
  explains the definition gap between the two `*_score_accuracy()` functions
  (`npoly` uses administered items only, `ppoly` uses the whole bank).

# 0.4.0 (polytomous parametric module ppoly)

## New module

**Polytomous scoring x parametric** (prefix `ppoly_`), implementing the PCD-CAT
framework of Gao, Wang, Cai & Tu (2019, *Journal of Classification*). Fully
isolated from p01 / n01; only `R/00-common.R` is shared.

- **`ppoly_gen_Qc()`**: category-level Qc matrix (`(item id, step id,
  attributes...)`, K+2 columns).
  - `mode = "restricted"`: each step has at least one attribute and the step
    attribute sets are **pairwise distinct**
  - `mode = "unrestricted"`: the union of the restricted steps, so all steps are
    identical
  - `p_attr` controls the attribute inclusion probability (default 0.2,
    user-adjustable)
  - `n_categories` controls how many items fall in each category (default: all
    three-category)
- **Parameters must be supplied from outside** (the same convention as p01), in
  one of three forms: `gs.parm` (`sum(m_j) x 2`, or a length-2 vector),
  `delta.parm` (`2^Kj` per step), `catprob.parm` (`2^Kj` success probabilities
  per step). All are indexed by **step**, not by item.
- **`ppoly_gen_data()`** generates responses from external parameters;
  **`ppoly_bank_from_parms()`** builds a bank from the same parameters directly,
  with no fitting and no data.
- **`ppoly_make_parms()`**: convenience helper that builds a `catprob.parm` for
  simulation at a chosen "high/low" quality (optional).
- **`ppoly_fit()`**: delegates to `GDINA` with `sequential = TRUE`; the
  probability tensor is stored as a list (`(m_j+1) x 2^K` per item), so items
  may have different category counts.
- **Five selection methods**: `KL`, `PWKL`, `HKL`, `MPWKL`, `GDI` (sharing one
  KL kernel).
- **Three estimators**: `MLE` (errors when there is no solution), `MAP`, `EAP`.
- **Four termination rules**: `fixed`, `mdrm`, `drdsm`, `ndbi` (same thresholds
  as p01).
- **Indices**: the same **12 + K** as p01, rewritten independently.

## Two formula corrections recorded

1. **GDI must be squared**. Taking Eq. (14) of the paper literally gives
   identically 0 (`sum pi_c (A_c - A_bar) = 0`); the text says the **variance**
   of the success probability, hence the squared deviation.
2. **The log numerator of MPWKL uses `alpha_d`** (not `alpha_hat`); otherwise it
   degenerates into KL.

## Other

- `ppoly_` added to `MODULES` in `tools/check-modules.R`; `test-isolation.R`
  updated accordingly.
- **245** new assertions (8 test files + 1 hand-built fixture), 1 733 in total.
- the ppoly formula manual (`docs/poly-formulas.md` in the source repository): a 10-section formula manual with 6 known deviations and a
  troubleshooting order.

# 0.3.0 (dichotomous nonparametric module n01)

## New module: n01 (0/1 scoring x nonparametric)

Fully isolated from p01: `n01-*.R` contains no `p01_` symbol and vice versa;
only `00-common.R` is shared.

### Delivered (N0-N2)

- **N0 skeleton**: 14 files under `R/n01-*.R`; `tools/check-modules.R` rewritten
  as a **multi-module whitelist** (`p01_` / `n01_` / `seqg_`), checking code and
  roxygen lines while exempting ordinary comments.
- **N1 formula manual**: the n01 formula manual (`docs/n01-formulas.md` in the source repository) -- 12 formulas, each with its source
  in the paper and the corresponding code location, plus 4 deviations from the
  reference implementation.
- **N2 data -> bank -> calibration** (the order of actual practice):
  1. **Data generation**: `n01_gen_Q(K, J)` builds Q;
     `n01_gen_data(Q, N, model, gs.parm/...)` simulates responses from a
     **parametric model** whose parameters are supplied from outside and passed
     unchanged to `GDINA::simGDINA()`.
  2. **Bank**: `n01_bank(Q)` -- only Q is needed, `irp` is derived from Q, and
     this is the NPC framework; plus `n01_bank_details()`, `print.n01_bank`.
  3. **GNPC calibration**: `n01_gnpc_fit(dat_cal, Q, initiate = "AND")` computes
     `eta_w` from a calibration sample, then `n01_bank(Q, eta_w = ...)` yields a
     GNPC bank. `eta_w` is an **external input**, hard-validated for
     "dimensions / range / depends only on the measured attributes"; users
     without `cdmTools` can compute it themselves and pass it in.

- **N3 estimators**: `n01_distance()` (NPC Hamming / GNPC squared),
  `n01_weights()` (normalized and unnormalized), `n01_estimate()`
  (`"npc"` / `"gnpc"` / `"boltzmann"`).
- **N4 DWIR / GDWIR**: `D_W(j) = sum_a d_w(a) * |r_j(alpha_hat) - r_j(a)|`.
- **N5 NPS / GNPS**: NPS finds the item that separates the two most likely
  patterns (0/1 criterion); GNPS ranks by the size of the `eta_w` difference.
- **N6 NDBS / GNDBS**: minimize `|E_w[irp] - 0.5|`.
- **N7 HD_NDI / GHD_NDI**: maximize `Var_w[r_j]`.
  Note: under the NPC framework `Var = p(1-p)`, so the rankings of NDBS and
  HD_NDI are **exactly equivalent** (covered by a test).
- **N8 termination**: `n01_stop_fixed/mdrm/drdsm/ndbi()` + `n01_shares()` +
  `n01_should_stop()`. `d_2nd` uses the normalized definition of the paper;
  `n01_stop_ndbi(0, tau)` is pure NDBI.
- **N9 start-up**: `n01_startup_target()` / `n01_startup_score()` with
  random / Q / R.
- **N10 main loop**: `n01_methods()` (8 methods, framework pairing),
  `n01_index()`, `n01_select()`, `n01_run()`, `print`/`summary`/`as.data.frame`.
- **N11 indices and curves**: `n01_indices()` (same names and meanings as p01),
  `n01_precision_curve()`.
- **N12 replication scripts**: `scripts/05-replicate-2026-hdndi.R` (K=5, J=300,
  L=25, N0 = 100/300, HD-HV g,s ~ U(0.05,0.15), DINA/DINO) and
  `scripts/06-replicate-2021-gnps.R`. Smoke tests pass.

### Known definition gaps (for troubleshooting replications)

1. `d_2nd`: the code does not normalize, this package follows the paper and does.
2. GNPC distance: the reference CD-CAT code uses `abs()`, this package follows
   Eq. (6) of the paper and uses squares.
3. **The numerator of GNDBS**: fixed at `IRP` (the 2024 implementation). The
   2026 paper writes `eta^(w)`, treated here as a typo.
4. **HD_NDI uses the mean absolute deviation** (the paper's
   `sum w|eta - eta_bar|`), not squares. For a 0/1 `irp` it equals `2p(1-p)`,
   hence the equivalence with NDBS (see section 1.3).

### Fixes and verification (n01)

- **Bug fix**: when `eta_w` carried column names (as `cdmTools` output does), the
  result of `n01_distance()` inherited them, so `n01_shares()` returned names
  such as `first.000` and `sh[["first"]]` failed --
  **all four termination rules were broken under the GNPC framework**. `unname()`
  is now applied in all four layers (`.n01_check_eta_w()`, `n01_distance()`,
  `n01_weights()`, `n01_shares()`), with a regression test.
- **Verification**: 8 selection methods x 3 start-up rules (random / Q / R) = 24
  combinations all run; the test length of the four termination rules moves
  monotonically with the threshold; all 8 methods work with MDRM / DRDSM / NDBI.
  `tests/testthat/test-n01-combinations.R` pins this matrix down.
- **Decision**: GNPC uniformly uses the **squared** distance, GNDBS included. The
  author's code uses `abs()` for GNDBS, so replications run about 0.08 high --
  a **known deviation**, deliberately not changed.

### Wrap-up (n01)

- **Version**: 0.2.0 -> **0.3.0** (one complete module added).
- **`vignettes/n01.Rmd`**: eight sections covering the whole pipeline
  "data -> bank -> calibration -> administration" and the two known deviations.
- **`n01_methods()`** regains the `requires` column (empty strings in the first
  version), matching section 4.7 of the plan.
- **`.n01_check_Q()`** now also calls `unname()`, so row names cannot pollute the
  downstream `rowSums/colSums`.
- **README** module table: n01 marked "0.3.0 available".

# 0.2.0

## Structure

- The package was reorganized as "one package, four modules that never call each
  other"; this version implements only the first one: **0/1 scoring x
  parametric** (prefix `p01_`, bank class `p01_bank`, result class
  `p01_result`, termination class `p01_stop`).
- Modules share no item selection, estimation or main loop; the only shared code
  is the five small helpers in `R/00-common.R`: `%||%`, `.cdcat_abort()`,
  `.cdcat_pattern_key()`, `cdcat_patterns()`, `cdcat_pattern_id()`.
- Adding `n01` (nonparametric) or `ppoly` / `npoly` (polytomous) later only
  means adding `R/n01-*.R`, `R/ppoly-*.R` and their tests, without touching the
  `p01` files.

## What the 0/1 parametric module provides

- **Bank**: `p01_bank()` validates `Q`, `p1` (`J x 2^K`) and the ideal responses,
  and precomputes the logarithms and the entropy terms; `p01_as_bank()` imports
  from a GDINA fit or from `cdcatR::gen.itembank()`.
- **Estimation**: `p01_update()` updates the posterior; `p01_estimate()` returns
  MAP / EAP / MLE.
- **Item selection**: `KL`, `PWKL`, `MPWKL`, `GDI` (variance form), `MDGDI`,
  `MLGDI`, `MMGDI`, `SWDGDI`, `CP_SWDGDI`, plus a `random` baseline.
- **Termination**: `p01_stop_fixed()`, `p01_stop_dual()`, `p01_stop_mdrm()`,
  `p01_stop_drdsm()`, `p01_stop_ndbi()`, `p01_stop_minmax()`.
- **Start-up**: the `random` / `Q` / `R` rules.
- **Indices**: `p01_indices()` returns PMR, AMR, per-attribute ACCR, exposure
  diagnostics, TOR and chi-square.
- **Generation**: `p01_gen_Q()`, `p01_gen_bank()`, `p01_gen_data()`,
  `p01_gen_data_from_p1()`.

## Important conventions

- The row order of attribute patterns is always that of
  `GDINA::attributepattern(K)` (for K=2: 00, 10, 01, 11), provided uniformly by
  `cdcat_patterns()`.
- The KL direction is `KL(estimate || pattern)`: weights from the estimate,
  logarithms from the pattern. KL is asymmetric, so reversing it changes the item
  ranking.
- The attribute weights `W` of `SWDGDI` / `CP_SWDGDI` must be supplied by the
  researcher (length = K); there is no scalar default. `devdir` selects whether
  the lower-bound term is `max(LB - c, 0)` or `max(c - LB, 0)`.
- `TOR` uses the approximation `(J/L) * S_r^2 + L/J`; chi-square is computed from
  exposure rates with `rbar = L/J`.

## Data generation interface (important change)

The order of real work is: **collect responses -> fit item parameters -> import
the parameters into a bank -> run CD-CAT**. Generating responses therefore no
longer reads the bank; Q, the model and the parameters are supplied directly.

- `p01_gen_data(Q, N, model, gs.parm =, delta.parm =, catprob.parm =,
  gs.args =, att.dist =, ..., seed =)`: the single data-generation entry point.
  Parameters are passed unchanged to `GDINA::simGDINA()`, so DINA / DINO /
  G-DINA / A-CDM / LLM / R-RUM and all three parameter forms are supported. It
  returns `dat`, `attribute` and GDINA's `fit`.
- `p01_gen_bank()` takes the **same** parameters: GDINA first folds them into
  per-item pattern probabilities, which are then spread over the `2^K` patterns
  to form `p1`. Data and bank therefore share one set of parameters but do not
  depend on each other.
- `p01_bank()` no longer stores `gs`; `p01_gen_data()` no longer accepts a bank.
- `p01_gen_data_from_p1()` was removed: deriving responses from a bank reverses
  the order above.

Migration:

| Old | New |
|---|---|
| `p01_gen_bank(K = 3, J = 12, gs = c(0.15, 0.10))` | `p01_gen_bank(K = 3, J = 12, gs.parm = c(0.15, 0.10))` |
| `p01_gen_data(bank, N = 100)` | `p01_gen_data(Q, N = 100, gs.parm = gs)` |

One documentation error is corrected as well: the row order of
`GDINA::attributepattern(K)` is **grouped by the number of mastered attributes,
lexicographic within groups** (for K=3: 000; 100,010,001; 110,101,011; 111), and
coincides with 00,10,01,11 only when K=2. The earlier claim that "the first
attribute varies fastest" holds only for K=2.

## New: per-item accuracy curve

- `p01_run(..., curve = TRUE)`: the main loop also records "after each item,
  was the provisional estimate correct", stored in `n_steps`, `hit_pattern` and
  `hit_attr` (on by default; `curve = FALSE` turns it off to save memory).
- `p01_precision_curve(out)`: returns a `p01_curve` data frame, one row per test
  length: `test_length` (items answered), `n_at_length` (examinees reaching that
  length), `n_end` (examinees stopping exactly there), `PMR`, `AMR`.
  - Fixed length: every point is computed over all examinees, so `n_at_length`
    equals N throughout.
  - Variable length: the j-th point is computed only over examinees who answered
    at least k items, so `n_at_length` decreases. Without this restriction the
    tail would be systematically inflated by examinees who were already correct
    and stopped early.
- For fixed-length tests the last row equals the `PMR` / `AMR` of
  `p01_indices()` exactly (pinned by a test).

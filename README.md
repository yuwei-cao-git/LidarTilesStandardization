# 3DTrees: skip cropped plots with fewer than 2,000 points

This is a **small overlay patch** for the previously supplied `3dtrees-raw-plots-fix` extension to [3dTrees-earth/3dtrees-pc-standard](https://github.com/3dTrees-earth/3dtrees-pc-standard). It does not replace the full repository.

## New behavior

In either `--raw-plots` or `--pre-normalized-plots` mode, after `lidR::readLAS()` and **before** SOR, CSF, height normalization, or PLY export, the runner counts the **input** points:

| Input points | Behavior |
|---|---|
| 0–1,999 | **Skip** the plot, without running preprocessing or writing LAZ/PLY |
| 2,000 or more | Process normally |

The default threshold is `--min-points 2000`. Change it using `--min-points N`, or disable the rule using `--min-points 0`. It affects **plot modes only**; regular upstream tile workflows are unchanged. A plot with 2,000 points **before** SOR may fall below 2,000 **after** noise removal and will still be processed; this is an input-size filter, not a minimum output-size guarantee.

When a plot is skipped, the runner writes `standardized/<plot_stem>.skip.json` containing the filename, original number of points, threshold, and reason `too_few_input_points`. No LAZ, PLY, or normal processing JSON is generated. The parallel scheduler recognizes the skip as **nonfatal** and does not mistake it for a missing output file.

`collection_processing_summary.json` now reports `processed_files`, `skipped_files`, and `failed_files` separately; skipped files appear in its `files` list. Existing worker logs in `worker_logs/` are retained.

## Install

Copy these **three files** over the corresponding files in your current project directory:

```text
run_local.R
local/cli.R
local/parallel.R
```

Keep your original `src/`, `geodata/`, `local/processing.R`, and `local/ply.R`. This patch builds on the **raw-plot mode** from the previous update. It is not intended to be applied to a much older extension that lacks `--raw-plots`.

## Command — raw, unnormalized plots

```bash
Rscript run_local.R \
  --method collection \
  --collection-action standardize \
  --dataset-path "D:/Data/Whistler_Tiles/processed/plots_original" \
  --output-dir "D:/Data/Whistler_Tiles/processed/plots_original_export_min2000" \
  --workers 4 \
  --raw-plots \
  --min-points 2000 \
  --sor \
  --sor-k 20 \
  --sor-m 0.9995 \
  --normalize ground \
  --export-ply \
  --continue-on-error
```

The existing SOR (k=20, m=0.9995, quantile=TRUE) → CSF → KNN-IDW (k=10,p=2) pipeline is unchanged for eligible plots. The PLY remains binary float32 XYZ with shared X/Y centre and untouched normalized Z.

For already-normalized plots, use `--pre-normalized-plots --normalize none` instead of `--raw-plots --normalize ground`. The same 2,000-point input threshold applies.

## Example output

```text
plots_original_export_min2000/
  collection_processing_summary.json
  worker_logs/
    plot_001.txt
    plot_002.txt
  standardized/
    plot_001.laz
    plot_001.ply
    plot_001.json
    plot_002.skip.json
```

Example skip record:

```json
{
  "status": "skipped",
  "reason": "too_few_input_points",
  "input_file": "plot_002.laz",
  "input_points": 1530,
  "min_points": 2000,
  "preprocessing_applied": false,
  "laz_ply_created": false
}
```

### Rerunning

Use a **new output directory**, or add `--overwrite` to explicitly replace previous outputs and `.skip.json` records. If an already processed file now falls below the threshold, `--overwrite` removes stale LAZ/PLY before recording the skip. The input data are never changed.

## Tests

From your project's root:

```bash
Rscript run_local.R --help
Rscript tests/test_min_points_cli.R
Rscript tests/test_min_points_skip.R
```

The second test uses only base R to check CLI validation. The third uses a small synthetic LAS file and needs `lidR` and the extension's dependencies. R is unavailable in the build environment, so **these R tests have not been run here**; run them before processing the entire collection.

## Notes

- The skip filter applies **only** to `--raw-plots` and `--pre-normalized-plots` mode, in single-file or collection standardization.
- `--continue-on-error` continues on real worker errors; skipped plots do not count as errors.
- The XY collection centre continues to use the headers from *all input plots*, including skipped plots, so its reference is stable across threshold changes. Files should share the same projected XY system for meaningful centring.
- This change does not fix missing or inconsistent CRS metadata and does not guarantee CSF accuracy for eligible plots.

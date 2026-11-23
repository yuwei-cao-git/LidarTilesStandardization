# 3DTrees LAS/LAZ Standardization — Local R Extension

**Statistical Outlier Removal (SOR), height normalization, parallel collection standardization, and XYZ-only binary `float32` PLY export — without Docker.**

> **Relationship to the original project.** This is a **non-Docker extension** for [3dTrees-earth/3dtrees-pc-standard](https://github.com/3dTrees-earth/3dtrees-pc-standard), not a standalone reimplementation and not an official upstream release. It runs the original project's R validation/standardization scripts and then optionally applies SOR, normalization, and downstream PLY export; collection standardization can run in parallel. To use it, place these extension files **inside a checkout of that repository**. The original code is not bundled here. Check the upstream repository's license and obtain permission where required before redistributing a combined derivative.

## Contents

- [What's new](#whats-new)
- [How this relates to the upstream tool](#how-this-relates-to-the-upstream-tool)
- [Requirements and installation](#requirements-and-installation)
- [Quick start](#quick-start)
- [Single-file mode](#single-file-mode)
- [Collection mode](#collection-mode)
- [Parallel collection processing](#parallel-collection-processing)
- [XYZ-only float32 PLY export](#xyz-only-float32-ply-export)
- [Parameters](#parameters)
- [SOR: algorithm and interpretation](#sor-algorithm-and-interpretation)
- [Normalization: algorithm and interpretation](#normalization-algorithm-and-interpretation)
- [Outputs and provenance](#outputs-and-provenance)
- [Important cautions and limitations](#important-cautions-and-limitations)
- [Testing and validation](#testing-and-validation)
- [Why R rather than Python](#why-r-rather-than-python)
- [Acknowledgments and references](#acknowledgments-and-references)

## What's new

| Feature | This extension | Default |
| --- | --- | --- |
| Existing single-file LAS/LAZ standardization | Calls original `src/run_single.R` | Enabled in `single_file` mode |
| Existing collection checks | Calls original `src/run_collection.R` | Enabled in `collection` mode |
| Statistical Outlier Removal | 3D k-nearest-neighbor distance filter | Off |
| Ground-height normalization | `lidR::normalize_height(..., tin())` using LAS class 2 ground points | Off |
| Minimum-Z shifting | Subtract the file's minimum Z | Off |
| Process all files in a collection | Standardize, optionally denoise/normalize, each LAS/LAZ independently | Off (`check` only) |
| Parallel collection standardization | Independent Rscript processes (`parallel` PSOCK scheduler) | One worker |
| XYZ-only PLY output | Binary little-endian `float32` x/y/z; spatial origin handling | Off |
| Common XY origin across collection | Subtract global minimum input X/Y from all exported tiles | On when exporting a collection |
| Docker-free command-line runner | `Rscript run_local.R` | Available |
| Provenance | Appends post-processing information to per-file JSON and writes batch manifest | Enabled |
| Outlier-removal safety limit | Aborts when estimated removal exceeds configurable fraction | 50% |
| Existing-output protection | Does not overwrite results unless explicitly requested | On |

**Processing order for each file:**

```
Input .las/.laz
    |
    v
Original 3DTrees single-file standardization (validation, metadata, CRS checks,
Extra Bytes checks, point format handling, LAZ output)
    |
    v
Optional 3D Statistical Outlier Removal (SOR)
    |
    v
Optional height normalization (ground-TIN or minimum-Z shift)
    |
    v
Final .laz + optional XYZ float32 .ply + updated .json + JSONL log
```

The original collection check runs **before** modifying individual files. Its collection-wide statistics therefore describe the input collection, not the post-SOR output. A separate `collection_processing_summary.json` records processed counts and individual results.

## How this relates to the upstream tool

The original [3DTrees LAS/LAZ Validation and Standardization Tool](https://github.com/3dTrees-earth/3dtrees-pc-standard) uses R (`lidR`, `sf`, `jsonlite`) and, in single-file mode, offers checks for the LAS header, point density, CRS plausibility, attribute data types, and Extra Bytes, and produces a standardized LAZ, metadata JSON, JSONL log, and (where appropriate) a WGS84 convex-hull GeoJSON. The original collection mode evaluates consistency across tiles, including CRS, attribute names/types, and geometry, and writes `collection_summary.json`. It **does not modify** collection files [1].

This extension does **not** reproduce or replace those algorithms. It runs the existing scripts and adds optional processing afterward. The original R code has Docker-specific references to `/src/geodata/`; `run_local.R` substitutes the corresponding local `geodata/` path **in memory** while executing the existing script. No changes are written to the upstream source files.

### Project layout

After downloading the original repository and adding the files from this extension:

```text
3dtrees-pc-standard/
├── README.md                   # This new README, if you choose to replace upstream README
├── run_local.R                 # New local entry point
├── install_packages.R         # New CRAN package installation helper
├── local/
│   ├── cli.R                  # New base-R command-line parser (no argparse)
│   ├── processing.R           # SOR and normalization routines
│   ├── parallel.R             # PSOCK scheduler + subprocess workers
│   └── ply.R                  # Binary little-endian XYZ-only float32 PLY writer
├── tests/
│   ├── test_cli.R             # Command-line parser tests
│   ├── test_processing.R      # SOR/normalization unit tests
│   ├── test_ply.R             # Byte-level PLY tests (base R only)
│   └── test_parallel.R        # PSOCK/subprocess scheduler tests (base R only)
├── scripts/
│   └── verify_ply_numpy.py    # Optional NumPy verification helper
├── src/                        # Original project; do not remove
│   ├── run.R
│   ├── run_single.R
│   ├── run_collection.R
│   ├── parameters.R
│   └── helper_functions.R
├── geodata/                    # Original shapefiles; required by original CRS checks
└── Dockerfile                  # Original file; not used by local runner
```

**Do not upload only the extension directory as a complete replacement for the original repository.** `run_local.R` expects the upstream `src/` and `geodata/` directories to exist alongside it.

## Requirements and installation

- R **4.5** recommended (the original Docker image uses R 4.5); a compatible supported R version may also work.
- Windows, macOS, or Linux with R and the required package system libraries.
- R libraries: `lidR`, `sf`, `jsonlite`, `logger`, `data.table`, `dbscan`, and `Rcpp` (plus dependencies installed by CRAN).
- **No Docker, Python, GPU, or external point-cloud executable** is required for standardization or PLY writing. The optional `scripts/verify_ply_numpy.py` checker requires Python and NumPy.
- Enough system RAM for a complete LAS/LAZ file and the SOR k-nearest-neighbor search.

### 1. Obtain the original project

```bash
git clone https://github.com/3dTrees-earth/3dtrees-pc-standard.git
cd 3dtrees-pc-standard
```

Then copy `run_local.R`, `install_packages.R`, the four files in `local/`, both existing test files plus the two new files in `tests/`, and optionally the NumPy verifier in `scripts/` from this extension into the matching paths. You can also use this README as your project's root `README.md` once the files are installed. All commands below should run from the **repository root**.

### 2. Install R dependencies

```bash
Rscript install_packages.R
```

Or, in an R console:

```r
install.packages(c(
  "lidR", "sf", "jsonlite", "logger",
  "data.table", "dbscan", "Rcpp"
))
```

**OS-specific guidance:** On Windows, use current CRAN binaries and install Rtools if a package must compile from source. On macOS, install any required command-line developer tools; on Linux, `sf` may require GDAL, GEOS, and PROJ development libraries. Follow the official [sf installation notes](https://r-spatial.github.io/sf/#installing) if installation fails.

**Upstream rlas patch:** The original Dockerfile installs a **patched build of `rlas`** to address reading Extra Bytes. A standard local installation from CRAN will not automatically apply that upstream patch. If your input LAS/LAZ contains unusual or vector-valued Extra Bytes, compare local output with the original Docker output on representative data before using it in production. See the original [`Dockerfile`](https://github.com/3dTrees-earth/3dtrees-pc-standard/blob/main/Dockerfile) and [`patches/` directory](https://github.com/3dTrees-earth/3dtrees-pc-standard/tree/main/patches). This extension deliberately does not silently change your installed R packages.

### 3. View the help

```bash
Rscript run_local.R --help
```

The local runner uses **base-R argument parsing** (`local/cli.R`), not the
`argparse` package or its Python bridge. `--help` works before loading `lidR`,
`sf`, or other external packages. Options accept `--option value` and
`--option=value` formats (and underscore spellings such as `--dataset_path`).

**Fix for earlier releases:** If `Rscript run_local.R --help` prints
`Error in if (grepl("^\\{|^\\[", output)) : the condition has length > 1`,
replace *both* `run_local.R` and `local/cli.R` with the files in this version.
That error comes from the `argparse` parser and is separate from package
built-under-R-version warnings. The R warnings normally do not stop execution
if packages load; for persistent compatibility problems, reinstall packages
under your active R version.


To invoke from another working directory, pass an absolute or relative path to `run_local.R`. Input and output paths may also be absolute.

## Quick start

**Standardize a single file without extra filtering:**

```bash
Rscript run_local.R \
  --method single_file \
  --dataset-path data/plot01.laz \
  --output-dir results/single
```

**Standardize + SOR + ground-height normalization:**

```bash
Rscript run_local.R \
  --method single_file \
  --dataset-path data/plot01.laz \
  --output-dir results/plot01 \
  --sor --sor-k 20 --sor-sd-multiplier 2 \
  --normalize ground
```

**Check a collection without changing any file (original behavior):**

```bash
Rscript run_local.R \
  --method collection \
  --dataset-path data/tiles \
  --output-dir results/checks
```

**Check a collection and process every LAS/LAZ file:**

```bash
Rscript run_local.R \
  --method collection \
  --collection-action standardize \
  --dataset-path data/tiles \
  --output-dir results/batch \
  --sor --sor-k 20 --sor-sd-multiplier 2 \
  --normalize ground
```

**Parallel collection standardization with XYZ-only PLY output:**

```bash
Rscript run_local.R \
  --method collection \
  --collection-action standardize \
  --dataset-path data/tiles \
  --output-dir results/parallel \
  --sor --sor-k 20 --sor-sd-multiplier 2 \
  --normalize ground \
  --workers 4 \
  --export-ply
```

**Single-file PLY with Z-minimum shifting (no ground classification required):**

```bash
Rscript run_local.R \
  --method single_file \
  --dataset-path data/plot01.laz \
  --output-dir results/single_ply \
  --export-ply
```

On Windows PowerShell, place these commands on one line or use PowerShell's backtick continuation character instead of `\`.

## Single-file mode

Use `--method single_file` and provide one `.las` or `.laz`. The original standardizer runs first. Optional additional operations are then performed on the standardized LAZ. For example, to remove likely isolated points but retain original heights:

```bash
Rscript run_local.R \
  --method single_file \
  --dataset-path data/siteA.las \
  --output-dir results/siteA \
  --sor --sor-k 25 --sor-sd-multiplier 1.5 \
  --normalize none
```

To re-run into an existing output directory, add `--overwrite`. This is explicit because filtering and normalization can irreversibly change point coordinates or remove points from the **output** file. Always retain the raw input separately.

## Collection mode

The collection input is a **flat directory** containing `.las` and/or `.laz` files. Subdirectories are not traversed.

### A. Check-only (default)

`--method collection` without `--collection-action standardize` calls the original collection validator. It produces `collection_summary.json` and does **not** modify point clouds. Additional SOR/normalization flags are rejected in check-only mode to prevent a misleading no-op.

### B. Check, standardize, and post-process

`--method collection --collection-action standardize` runs the original collection validation, then processes every file through the **original single-file standardizer**, SOR if enabled, and normalization if enabled. Each file is processed independently; the tool does not merge LAS/LAZ files, fit a shared terrain model, or harmonize attributes across all tiles. Files are written to `OUTPUT/standardized/`.

Example with batch processing but no terrain normalization:

```bash
Rscript run_local.R \
  --method collection \
  --collection-action standardize \
  --dataset-path data/collection \
  --output-dir results/collection \
  --sor --sor-k 30 --sor-sd-multiplier 2.5 \
  --normalize none \
  --continue-on-error
```

The batch report records successful and failed files. The program exits with an error if any file fails, even with `--continue-on-error` (which means *continue processing*, not *ignore failure*). Filenames that differ only by case, or have identical stems such as `plot01.las` and `plot01.laz`, are rejected to prevent output collisions.

**For adjacent tiles:** The SOR distance distribution is computed separately for each file, so edge effects can differ across tile boundaries. Similarly, a ground TIN built independently for each file may produce small boundary discontinuities. Use overlapping buffered tiles or a common external terrain model when tile-border consistency is scientifically important. This extension does not implement cross-tile neighborhoods or a shared DTM.

## Parallel collection processing

Add `--workers N` to `--method collection --collection-action standardize` to run at most *N* independent **R processes concurrently**. The scheduler uses base R's `parallel::makePSOCKcluster()` and `parLapplyLB()`; it works on **Windows, macOS, and Linux** without Docker or a Python runtime. Each file is processed by the same local R pipeline, launched as a separate `Rscript` process, rather than sharing mutable LAS objects across workers.

```bash
Rscript run_local.R \
  --method collection --collection-action standardize \
  --dataset-path data/tiles --output-dir results/parallel \
  --workers 4 --continue-on-error --export-ply
```

- `--workers 1` (default): original sequential behavior. Set e.g. `--workers 2` or `--workers 4` for concurrent standardization. The actual worker count is capped at the number of files.
- **The upstream collection consistency check is still serial** and runs before any parallel jobs. Only *per-file* standardization, SOR, normalization and PLY generation are parallelized. The collection summary refers to **input** tiles, not the final outputs.
- A worker's console messages are captured in `OUTPUT/worker_logs/<stem>.txt`; each standardized file also has its normal upstream `.log.jsonl` and metadata `.json`.
- With `--continue-on-error`, the scheduler processes all requested files and reports failures. Without it, workers finish the current wave before any further wave is scheduled; already running jobs cannot be instantly cancelled.
- Use a conservative worker count: peak memory grows approximately with the number of simultaneous large point clouds and their SOR neighborhood calculations. **Four processes do not guarantee 4x speedup** (I/O and memory bandwidth can be bottlenecks).
- Separate Rscript processes are intentionally used instead of forking a running `lidR`/`sf` process; this avoids sharing native geospatial library state and works cross-platform.
- `--workers > 1` is rejected in single-file mode or collection check-only mode.

## XYZ-only float32 PLY export

Use `--export-ply` to write a matching `.ply` file after all optional SOR and normalization stages. PLY is **binary little-endian 1.0**, with **exactly three vertex attributes**:

```text
ply
format binary_little_endian 1.0
comment 3DTrees XYZ export; coordinates are translated/normalized
element vertex 100000
property float x
property float y
property float z
end_header
[binary vertex records: X(float32), Y(float32), Z(float32), ...]
```

Each vertex occupies **12 bytes** (`3 × 4` bytes), with values interleaved XYZXYZ... . The PLY `float` type is IEEE-754 32-bit and reads as `numpy.float32` (`'<f4'` for little-endian) in Python. There are **no** normals, RGB, intensity, classification, faces, or other attributes in the `.ply`; those remain in the matching `.laz` output. The writer uses a fixed-size chunk to avoid creating an entire second XYZ float32 array in memory. A temporary file is verified for its expected byte count before being moved into place.

### XY translation (file or shared collection origin)

Let \(x_0\) and \(y_0\) be the chosen origin. Every exported point has:

\[
x' = x - x_0, \qquad y' = y - y_0
\]

- `--ply-xy-origin auto` (**default**): `file` for a single LAS/LAZ, `collection` when standardizing a collection.
- `--ply-xy-origin file`: each output file's own min X and min Y become zero. Suitable for individually trained models, **but adjacent tiles lose relative alignment** if later combined without their offsets.
- `--ply-xy-origin collection`: a **single** global minimum X and Y (computed from the input collection's actual point-cloud convex hulls) is subtracted from **every** file. This preserves the relative placement of tiles when coordinates share the same CRS and units. The runner rejects mixed-CRS collections for shared-origin PLY; reproject first or choose `--ply-xy-origin file`. The common offset is saved in `collection_processing_summary.json`, and per-file offsets are in `<stem>.json` under `ply_export`.

**Warning:** even with a nominally homogeneous CRS, if the upstream tool repairs invalid CRS by shifting points individually, the shared origin from the *input* collection will no longer guarantee exact post-processing alignment. Use valid, homogeneous, projected/local metric XYZ coordinates for spatially coherent PLY output. This feature **does not reproject** point clouds or merge tiles. With float32 output, extremely large *remaining* translated ranges will have less absolute precision than a small localized cloud.

### Z normalization

If `--normalize ground` is selected, PLY Z is the LAS output's **height above the interpolated ground TIN**, based on existing class-2 ground points. This requires valid ground classifications in **every** input tile; independent tile interpolation can create boundary differences. Negative normalized heights may occur and are **not** force-clipped to zero.

If `--normalize z-min` is selected, both LAZ and PLY use `Z - min(Z)` **per file**, so the file's minimum Z is zero. This is a minimum-height shift, **not** terrain normalization.

If `--normalize none` (default) is selected, **only the PLY** receives a Z-minimum shift, leaving the matching LAZ's original Z untouched. This ensures the PLY has locally normalized Z without unexpectedly modifying the standardized LAZ. The JSON's `ply_export.z_method` is `ply_z_min` in this case.

### Downstream verification with NumPy (optional)

```bash
python -m pip install numpy
python scripts/verify_ply_numpy.py results/parallel/standardized/tile01.ply
```

The verifier checks that the header contains **only float x/y/z**, that all coordinates are finite, and that the payload is exactly the declared number of 12-byte records. For use in Python code:

```python
import numpy as np
with open("results/parallel/standardized/tile01.ply", "rb") as f:
    while f.readline().strip() != b"end_header":
        pass
    xyz = np.fromfile(f, dtype=np.dtype([("x", "<f4"), ("y", "<f4"), ("z", "<f4")]))
print(xyz.dtype)  # each of x, y, z is float32
```

**Important:** PLY does not store CRS or LAS-scale provenance as a standard geospatial format. Retain the companion `.json`, the original `.las/.laz`, and the collection summary if tile alignment or spatial recovery matters. These PLY files are not guaranteed to have a *collection-wide* ground model or identical per-tile Z origins.

## Parameters

| Flag | Meaning | Default |
| --- | --- | --- |
| `--dataset-path PATH` | One `.las`/`.laz` file or a folder | Required |
| `--output-dir PATH` | Output directory; created if missing | Required |
| `--method single_file\|collection` | Execution mode | `single_file` |
| `--collection-action check\|standardize` | Validate collection only or process all files | `check` |
| `--sor` | Enable Statistical Outlier Removal | Disabled |
| `--sor-k INT` | Number of nearest **other** points | `20` |
| `--sor-sd-multiplier FLOAT` | Number of SDs above the global mean neighbor distance | `2.0` |
| `--max-sor-removed FLOAT` | Abort if SOR discards more than this fraction | `0.5` |
| `--normalize none\|ground\|z-min` | Height-processing mode | `none` |
| `--min-density INT` | Upstream minimum density warning threshold, points/m² | `10` |
| `--removeable-attributes NAME ...` | Pass columns to remove to original standardizer | None |
| `--approx-lon FLOAT` | Override collection centroid longitude | Not set |
| `--approx-lat FLOAT` | Override collection centroid latitude | Not set |
| `--overwrite` | Permit replacement of existing output | Disabled |
| `--continue-on-error` | Attempt remaining collection files after failure | Disabled |
| `--workers INT` | Maximum concurrent file-standardization R processes | `1` |
| `--export-ply` | Write XYZ-only binary little-endian float32 PLY beside LAZ | Disabled |
| `--ply-xy-origin auto\|file\|collection` | PLY XY translation origin | `auto` (file in single; common in collection) |
| `--help` | Show CLI help | — |

The CLI uses hyphenated flags. The `removeable` spelling intentionally follows the original upstream parameter spelling; the new CLI form is `--removeable-attributes`.

## SOR: algorithm and interpretation

**Statistical Outlier Removal (SOR)** identifies points with unusually high average 3D distance to neighboring points. For every point \(p_i\), find its \(k\) nearest *other* points in the input file and compute:

\[d_i = \frac{1}{k}\sum_{j=1}^{k}\|p_i - q_{ij}\|_2.\]

Calculate the global mean \(\mu_d\) and sample standard deviation \(\sigma_d\) of these \(d_i\). Remove a point if:

\[d_i > \mu_d + \alpha\sigma_d,\]

where \(\alpha\) is `--sor-sd-multiplier` and `k` is `--sor-k`. This follows the standard neighborhood-distance criterion described by the Point Cloud Library (PCL) [2]; the extension uses R's `dbscan::kNN()` to find neighbors [3].

**Parameter guidance (starting points, not universal rules):**

- `--sor-k 20` and `--sor-sd-multiplier 2`: fairly conservative starting point for isolated noise.
- Lower `--sor-sd-multiplier` removes more points; higher values remove fewer.
- Higher `--sor-k` averages over a larger neighborhood and may remove legitimately sparse branches, crown edges, or understory returns.
- Use a visual before/after comparison and record the final parameters used in a study.

**Important:** The coordinates must be comparable metric XYZ measurements. Geographic longitude/latitude degrees are not suitable for 3D Euclidean SOR. Do not apply the filter to geographic CRS coordinates without first converting to a suitable projected/local metric CRS. This extension does not automatically reproject data. The operation is in-memory and requires `number_of_points > sor_k`; filtering very large files may require significant RAM. `--max-sor-removed` is an extra safeguard but not a substitute for QC.

## Normalization: algorithm and interpretation

Use `--normalize` to select *one* of the following:

### `none` — preserve original elevations

No Z normalization. This is the default and safest setting for preserving surveyed absolute elevation.

### `ground` — height above local terrain (recommended for forest canopy analyses)

`--normalize ground` calls:

```r
lidR::normalize_height(las, lidR::tin(), use_class = 2L)
```

It estimates a local ground surface from LAS points with `Classification == 2` using a triangulated irregular network (TIN) and subtracts interpolated terrain elevation from point Z. The resulting Z represents **height above the estimated terrain surface**, not survey elevation [4, 5].

**Prerequisites:** Sufficient, correctly classified class-2 ground points (at least three noncollinear XY points), and adequate ground coverage for the TIN. If a file is not ground-classified, this extension raises an error instead of silently treating the minimum Z as terrain. It does **not** automatically classify ground or build a shared DTM across tiles. SOR runs **before** this normalization, which can remove ground points if SOR settings are too aggressive; compare ground coverage before/after when necessary.

**Caution:** The LAS header may still contain a source CRS that refers to the original vertical coordinate system while Z now expresses relative height above ground. The JSON processing report makes the change explicit. Do not interpret normalized Z as geodetic elevation. Keep original scans for geospatial integration or inverse transformations.

### `z-min` — subtract the minimum Z

`--normalize z-min` performs:

```r
Z_new <- Z_original - min(Z_original)
```

The minimum resulting Z is 0. This **is not ground normalization**: one global shift cannot represent sloping or uneven terrain. It can be useful for simple local coordinate conventions or exploratory single-file analyses when no reliable ground classes exist.

### What is not implemented

This extension does not use min-max normalization to `[0, 1]`, z-score normalization of XYZ, unit-sphere normalization, or automatic ground-classification algorithms. These would change the physical meaning or scale of coordinates and should be added only for a clearly defined downstream use (e.g. deep learning).

## Outputs and provenance

### Single-file example

```text
results/plot01/
├── plot01.laz
├── plot01.ply        # if --export-ply
├── plot01.json
├── plot01.log.jsonl
└── plot01_convex_hull_wgs84.GeoJSON  # only if upstream CRS/geometry allows
```

- `plot01.laz`: original standardization followed by any requested processing; retains supported LAS dimensions and unaffected per-point attributes for points that remain.
- `plot01.ply`: optional XYZ-only float32 binary PLY; translated XY and normalized Z as described above.
- `plot01.json`: original `before_standardization` and `after_standardization` sections, plus this extension's `after_processing` and `processing` sections, including counts and chosen methods. **The existing `after_standardization` section is measured before SOR/normalization**.
- `plot01.log.jsonl`: original validator log (pre-postprocessing). The additional operations are recorded in JSON metadata, not retrospectively inserted into the upstream log.
- GeoJSON hull: generated by the upstream tool only when it can transform the geometry to WGS84. If SOR is run, the extension recalculates its XY convex hull from the retained points, when the upstream WGS84 hull exists.

Example abbreviated processing metadata (illustrative, not a real run):

```json
{
  "after_processing": { "point_count": 99500 },
  "processing": {
    "points_before": 100000,
    "points_after": 99500,
    "sor": {
      "enabled": true,
      "neighbours": 20,
      "std_multiplier": 2,
      "points_removed": 500
    },
    "normalization": {
      "method": "ground",
      "applied": true,
      "algorithm": "lidR::tin()"
    },
    "upstream_project": "https://github.com/3dTrees-earth/3dtrees-pc-standard",
    "runner": "run_local.R"
  }
}
```

### Collection example

```text
results/batch/
├── collection_summary.json                # upstream check of input collection
├── collection_processing_summary.json     # extension summary of batch outputs
├── worker_logs/                           # if --workers > 1
│   ├── tile01.txt
│   └── tile02.txt
└── standardized/
    ├── tile01.laz
    ├── tile01.ply                         # if --export-ply
    ├── tile01.json
    ├── tile01.log.jsonl
    ├── tile02.laz
    ├── tile02.ply                         # if --export-ply
    ├── tile02.json
    └── ...
```

The per-file JSON contains a `ply_export` object recording the PLY filename, vertex count, three float32 attributes, XY offset values, and Z normalization method. With `--workers > 1`, the collection summary also stores the worker count and worker log paths.

**Reproducibility guidance:** Record the original dataset IDs, software versions (`R.version.string`, `packageVersion("lidR")`, `packageVersion("dbscan")`), CRS/units, processing flags, tile boundaries, ground-classification method, and whether the project was run in check-only or standardize collection mode.

## Important cautions and limitations

1. **Source code dependency:** This extension requires the original upstream `src/` and `geodata/` files. If they change substantially in a future release, the local wrapper may need updating. Pin a tested upstream commit for reproducibility.
2. **Not scientifically validated on your data:** SOR can remove sparse legitimate forest returns; height normalization can fail or introduce artifacts where ground observations are sparse. Inspect before/after outputs.
3. **In-memory processing:** Original `lidR::readLAS()` loads files into memory. SOR also constructs k-nearest-neighbor information; consider tiling extremely large clouds before running, but assess tile-edge effects.
4. **Upstream CRS behavior is retained:** The original standardizer may assign a *placeholder/fake EPSG:4978* to coordinate data when its CRS is invalid. This is **not a true reprojection** and must not be interpreted as genuine Earth-centered coordinates. Review metadata and restore correct CRS from authoritative source metadata when available.
5. **Unusual Extra Bytes:** Upstream uses a custom `rlas` patch in Docker. Local CRAN `rlas` does not automatically include it. Do an Extra Bytes fidelity comparison before relying on local outputs containing unusual dimensions.
6. **Geometry and units:** This extension assumes finite XYZ data in consistent units, ideally projected metres or local metres. It does not reproject XY, merge tiles, or create globally consistent ground surfaces. **Collection shared XY** assumes input files use the same meaningful coordinate frame; invalid/upstream-shifted CRS or different tile-local coordinate systems can break alignment.
7. **Output file safety:** Existing outputs are protected unless `--overwrite` is specified; source inputs are not intentionally overwritten. However, failures late in the upstream process or post-processing can leave intermediate output files. Inspect and clean the output directory before rerunning failed jobs.
8. **Collection-level report semantics:** `collection_summary.json` is a **pre-processing** quality check; it must not be treated as a QA report for the final filtered collection.
9. **File naming:** The original runner derives output stems from its input filenames; use lowercase `.las`/`.laz` suffixes for best compatibility with the upstream script.
10. **Parallel memory use:** Multiple workers multiply peak RAM and disk I/O. The original collection checker remains serial and may dominate runtime on small input sets.
11. **Lossy PLY precision:** float32 PLY truncates XYZ precision; the PLY excludes all non-XYZ attributes and geospatial CRS metadata. Retain `.laz` and `.json` for provenance.
12. **LAZ compression:** `lidR`/`rlas` must be able to read and write LAZ on the local OS; validate on a small file after installation.

## Testing and validation

Run the included unit tests from the repository root:

```bash
Rscript tests/test_cli.R
Rscript tests/test_processing.R
Rscript tests/test_ply.R
Rscript tests/test_parallel.R
```

The CLI tests check argument defaults, values, flags, aliases and expected errors without loading LiDAR dependencies. The processing tests check SOR on a synthetic cloud, minimum-Z shifting, and argument validation. The PLY test reads back binary little-endian float32 records and checks their XYZ-only layout and coordinate offsets. The parallel test schedules mock Rscript workers to verify cross-process execution without requiring LAS files or third-party R packages. They do **not** exercise the full original standardizer. This extension was prepared against the GitHub source and **has not been end-to-end executed on a machine with R, lidR, and LAZ I/O available**; please run the integration checks below before a scientific or production deployment.

Recommended integration checks with real LAS/LAZ test data:

1. Standardize one small known-good LAS file with no extra flags and compare output counts, CRS, attributes, and JSON with the upstream tool.
2. Add a known isolated XYZ outlier; check that SOR removes it and logs the correct count, with point classification and Extra Bytes preserved on all remaining points.
3. Use a ground-classified terrain scan with non-flat ground. Confirm the `ground` result is height above terrain and not merely min-Z shifted.
4. Run collection check-only and confirm no LAZ output is written.
5. Run collection standardization with two files; verify per-file output, batch summary, tile attributes, and coordinates near shared boundaries.
6. Re-run without `--overwrite` and confirm existing files are protected.
7. Compare results containing uncommon Extra Bytes against the original patched-`rlas` Docker reference and use only after verifying fidelity.
8. Export two adjacent tiles with `--workers 1` and `--workers 2`; confirm equal PLY values and point counts, and confirm shared XY placement against the original CRS.
9. Verify binary PLY files with `python scripts/verify_ply_numpy.py OUTPUT/standardized/tile01.ply`. Confirm `np.float32` and exactly three coordinates per point.

## Why R rather than Python

For **this particular repository**, extending R is the lowest-risk starting point: existing validation, CRS checking, Extra Bytes handling, and collection metadata are already implemented in R. A Python rewrite would be a **new implementation**, not merely a change in programming language, and would require validating that all upstream checks and outputs remain equivalent.

Python would become attractive if you plan substantial later development around Open3D, PDAL, machine-learning preprocessing, or integration into a primarily Python project. Docker and programming language are separate decisions: R runs locally without Docker, as shown here.

## Acknowledgments and references

This extension builds on the original **3DTrees LAS/LAZ Validation and Standardization Tool** maintained by the [3Dtrees.earth](https://3dtrees.earth/) project. The original source provides the validation/standardization pipeline, CRS checks, metadata and per-collection consistency checks. The new SOR, normalization, parallel scheduling and XYZ-only PLY writer are implemented in separate files; they should not be attributed to the original upstream project unless merged by its maintainers.

1. **3Dtrees.earth.** *3dtrees-pc-standard: LAS/LAZ file checks and standardization*. GitHub repository. https://github.com/3dTrees-earth/3dtrees-pc-standard (accessed 23 November 2026).
2. **Point Cloud Library (PCL).** *Removing outliers using a StatisticalOutlierRemoval filter*. https://pcl.readthedocs.io/projects/tutorials/en/master/statistical_outlier.html (accessed 23 November 2026).
3. **Hahsler, M., Piekenbrock, M., and Doran, D.** `dbscan` R package, `kNN()` documentation. https://michael.hahsler.net/dbscan/reference/kNN.html (accessed 23 November 2026).
4. **Roussel, J.-R. et al.** `lidR` R package documentation, `normalize_height()` and terrain interpolation. https://cran.r-project.org/web/packages/lidR/refman/lidR.html (accessed 23 November 2026).
5. **lidR book.** *Height normalization*. https://r-lidar.github.io/lidRbook/normalization.html (accessed 23 November 2026).
6. **R-spatial.** `sf` package and installation information. https://r-spatial.github.io/sf/ (accessed 23 November 2026).

For scholarly citation, use the published software/method references recommended by the upstream projects and record a release tag/commit hash for your reproducible analysis. This README cites the directly inspected original repository and relevant method documentation; it is **not** a claim that this extension has been released by the original maintainers.

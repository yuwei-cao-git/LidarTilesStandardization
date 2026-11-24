# 3DTrees LAS/LAZ Standardization — Local R Extension

**Non-Docker LAS/LAZ validation and standardization, quantile-based Statistical Outlier Removal (SOR), Cloth Simulation Filter (CSF) ground classification, KNN–inverse-distance-weighted (KNN-IDW) height normalization, parallel collection processing, and XYZ-only binary `float32` PLY export.**

> **Upstream attribution:** This extension builds on [3dTrees-earth/3dtrees-pc-standard](https://github.com/3dTrees-earth/3dtrees-pc-standard), using its original `src/run_single.R`, `src/run_collection.R`, and `src/helper_functions.R` scripts. The original repository is **not bundled** in this ZIP. This extension is not presented as an official upstream release. Check the upstream project's licensing terms before redistributing combined code.

## 1. Processing overview

When explicitly enabled, the preprocessing pipeline is:

1. **SOR classification**: `lidR::classify_noise(las, lidR::sor(k = 20, m = 0.9995, quantile = TRUE))` assigns class **18** to detected noise.
2. **Noise removal**: remove class-18 points, recording the number and fraction removed. Pre-existing class-18 points are also removed if SOR is enabled.
3. **CSF ground classification**: `lidR::classify_ground(las, lidR::csf())` with `lidR`'s default CSF parameters; new ground points receive class **2**.
4. **KNN-IDW terrain normalization**: `lidR::normalize_height(las, lidR::knnidw(k = 10L, p = 2), use_class = 2L)` replaces elevation with height relative to the interpolated ground.
5. **Optional PLY export**: emit binary little-endian, XYZ-only `float32` values. X/Y are **centre-shifted**; Z is **never shifted, clipped, or filtered by the PLY writer**.

The pipeline runs after the original 3DTrees single-file validation/standardization phase. It is the same in single-file mode and **collection standardization** mode, including within parallel workers.

### Key changes from the earlier extension

| Feature | Old extension | This version |
|---|---|---|
| SOR | Custom nearest-neighbor + standard-deviation cutoff (`--sor-sd-multiplier 2`) | `lidR::sor(k=20, m=0.9995, quantile=TRUE)` (`--sor-m`) |
| Noise classification | Removed points directly using a custom mask | Mark class 18 in `lidR`, then remove class 18 |
| Ground classification | Relied on existing class-2 points | Always run CSF before `--normalize ground` |
| Ground interpolation | `lidR::tin()` | `lidR::knnidw(k=10, p=2)` |
| Z minimum shifting | Supported `--normalize z-min`, and PLY Z-min shift when unnormalized | **Removed**; PLY always preserves current Z |
| XY translation | File/collection minimum XY | File/collection bounding-box **centre** XY |

**Important:** The preprocessing steps are opt-in to avoid changing the behavior of older commands. Use **both `--sor` and `--normalize ground`** for the full four-stage pipeline (ground classification runs automatically). `--ground-classify` separately runs CSF without normalizing Z.

## 2. Requirements and installation

- R with access to CRAN, preferably a current release compatible with your packages.
- System dependencies needed for `lidR` and `sf` (e.g. on Linux: GDAL, GEOS, PROJ, development tools).
- R packages: `lidR`, `sf`, `jsonlite`, `logger`, `data.table`, `Rcpp`, and **`RCSF`** (required for CSF).
- The *upstream repository checkout*, including `src/` and `geodata/`.
- Python is **not required** for processing. NumPy is optional only for a PLY validation utility.

```bash
# 1. Clone the original project
 git clone https://github.com/3dTrees-earth/3dtrees-pc-standard.git
 cd 3dtrees-pc-standard

# 2. Unzip this extension into the repository root, retaining its folder structure.
#    Back up the original README.md before replacing it if you want to keep it.

# 3. Install required R packages (including RCSF)
Rscript install_packages.R

# 4. Confirm the CLI works without Docker or Python argparse
Rscript run_local.R --help
```

The runner resolves the repository's `geodata` path locally. The upstream original source files are not edited, and the original Docker workflow remains separate. The upstream Docker build uses a **patched `rlas`** dependency for certain Extra Bytes handling; an ordinary local CRAN installation may not have that patch. If an unusual LAS/LAZ fails during the *upstream* validation phase, consult the upstream `Dockerfile` and `patches/` directory before attributing the failure to SOR/CSF/normalization.

## 3. Quick start

### Single LAS/LAZ file: full pipeline + PLY

```bash
Rscript run_local.R \
  --method single_file \
  --dataset-path data/tree.laz \
  --output-dir results_single \
  --sor \
  --sor-k 20 \
  --sor-m 0.9995 \
  --normalize ground \
  --export-ply
```

Equivalent key calls inside `local/processing.R`:

```r
las <- lidR::classify_noise(
  las, lidR::sor(k = 20L, m = 0.9995, quantile = TRUE)
)
las@data <- las@data[las@data$Classification != 18L, ]
las <- lidR::las_update(las)
las <- lidR::classify_ground(las, lidR::csf())
las <- lidR::normalize_height(
  las, lidR::knnidw(k = 10L, p = 2), use_class = 2L
)
```

The actual function additionally validates inputs, enforces a removal safety limit, and produces metadata.

### Process an entire collection with 4 parallel workers

```bash
Rscript run_local.R \
  --method collection \
  --collection-action standardize \
  --dataset-path data/tiles \
  --output-dir results_batch \
  --workers 4 \
  --sor \
  --sor-k 20 \
  --sor-m 0.9995 \
  --normalize ground \
  --export-ply
```

This first performs the upstream, **serial and read-only collection consistency check**; then each file is independently standardized, classified, filtered, normalized, and exported. The standardization/export phase can run in parallel with separate Rscript subprocesses. Workers do **not** share terrain points across tile boundaries; see [Limitations](#9-limitations-and-quality-control).

### Collection checks only (no changes to the point clouds)

```bash
Rscript run_local.R \
  --method collection \
  --dataset-path data/tiles \
  --output-dir results_checks
```

This retains the upstream's `--collection-action check` default and writes `collection_summary.json` without preprocessing. To process the tiles, explicitly add `--collection-action standardize`.

### CSF ground classification without height normalization

```bash
Rscript run_local.R \
  --method single_file \
  --dataset-path data/tree.laz \
  --output-dir results_classification \
  --sor --ground-classify
```

This writes a LAZ with class-2 ground points but preserves source elevation Z (unless the upstream standardization has separately adjusted coordinate offsets).

## 4. Parameters

| Option | Default | Meaning |
|---|---|---|
| `--method single_file\|collection` | `single_file` | File or directory |
| `--collection-action check\|standardize` | `check` | Validate only, or process each tile |
| `--dataset-path PATH` | required | LAS/LAZ file or directory |
| `--output-dir DIR` | required | Output directory (created as needed) |
| `--sor` | off | Run `lidR` quantile SOR, mark noise class 18, remove it |
| `--sor-k INTEGER` | `20` | Number of 3D nearest neighbours |
| `--sor-m NUMBER` | `0.9995` | Quantile cutoff; strictly between 0 and 1 |
| `--max-sor-removed NUMBER` | `0.5` | Abort if removed noise fraction exceeds 50% |
| `--ground-classify` | off | Run CSF with defaults even without normalization |
| `--normalize none\|ground` | `none` | `ground` automatically runs CSF, then KNN-IDW |
| `--export-ply` | off | Also save XYZ-only binary little-endian PLY |
| `--ply-xy-origin auto\|file\|collection` | `auto` | Use per-file centre or one shared collection centre |
| `--workers INTEGER` | `1` | Concurrent collection standardization processes |
| `--continue-on-error` | off | Continue batch even if a tile fails |
| `--overwrite` | off | Replace generated outputs; never input files |
| `--min-density INTEGER` | `10` | Upstream density plausibility threshold |
| `--removeable-attributes [NAMES ...]` | empty | Upstream attribute removal |
| `--approx-lon`, `--approx-lat` | absent | Upstream collection approximate location |
| `--help` | — | Display CLI help without loading LiDAR packages |

`--sor-sd-multiplier` and `--normalize z-min` are **no longer accepted**. Replace previous invocations with `--sor-m 0.9995 --normalize ground` and review the different statistical meaning.

## 5. SOR: why `m=0.9995` and `quantile=TRUE` matter

`lidR::sor()` computes each point's mean distance to its `k` nearest neighbours. When `quantile=TRUE`, the threshold is the **quantile of these mean distances** at probability `m`. With `m=0.9995`, points with unusually high distances beyond the 99.95th percentile are classified as noise (ASPRS class 18).

This is **not** the original SOR form `mean + m × standard deviation`. It tends to identify a small tail of distance outliers; the exact count can be affected by tied distances and any pre-existing class-18 classifications. Both LAS/LAZ collection members and single-file input use this same method when `--sor` is present.

Noise is removed **after** classification, not before. The JSON processing metadata records `k`, `m`, `quantile`, removed point count, and removal fraction. The removed class-18 points do not remain in the standardized LAZ; retain source data for auditing.

## 6. CSF ground classification + KNN-IDW normalization

`--normalize ground` automatically performs:

```r
las <- lidR::classify_ground(las, lidR::csf())
las <- lidR::normalize_height(las, lidR::knnidw(k = 10L, p = 2), use_class = 2L)
```

- **CSF** identifies ground using a simulated cloth surface (via the `RCSF` backend) and labels selected points with class 2. All arguments to `csf()` use package defaults.
- **KNN-IDW** interpolates ground elevation from the nearest `k=10` ground points using inverse-distance weights with power `p=2`; it subtracts the modelled ground height from each input Z.
- Ground points must be present: this runner fails explicitly if fewer than 10 class-2 points exist for `k=10` rather than silently substituting a different method.
- The algorithm's other `lidR` default settings (including its search-radius limit) apply.
- These methods assume appropriate linear coordinate units and reasonably classified terrain. Geographic longitude/latitude coordinates are not suitable for metre-based neighborhood and terrain operations without a suitable projection.

The normalized Z values may still be slightly or substantially negative. **No points are automatically dropped or clipped solely because `Z < 0`.** The per-file `processing.negative_heights` JSON field records count, fraction, minimum, and maximum. A warning is emitted when minimum normalized Z is below -0.5 units; a value such as -20 m deserves checking the CSF ground surface and tile-boundary context. It is not repaired by shifting all heights to zero.

## 7. XYZ-only float32 PLY format and coordinate transforms

Each `.ply` includes exactly three per-vertex properties:

```text
ply
format binary_little_endian 1.0
element vertex N
property float x
property float y
property float z
end_header
```

Each vertex is encoded as 12 bytes: little-endian IEEE-754 32-bit floats for `x`, `y`, then `z`, compatible with NumPy `np.float32`. There are no vertex colours, normals, classifications, faces, or Extra Bytes in the PLY payload.

**XY centre shift** is computed using the bounding-box midpoint:

\[
C_x = X_{min} + \frac{X_{max} - X_{min}}{2}, \quad
C_y = Y_{min} + \frac{Y_{max} - Y_{min}}{2}
\]

\[
x' = X - C_x,\qquad y' = Y - C_y,\qquad z' = Z
\]

- **Single-file mode**: compute `(C_x, C_y)` from that processed file's current XY extents.
- **Collection mode with `--ply-xy-origin auto` (default)**: compute **one shared centre** from the original collection's per-tile convex hull XY extents and use it for every tile. This retains the relative positions of the tile data. The upstream collection summary and batch manifest record how the tiles were analysed.
- **`--ply-xy-origin file`**: centre each tile independently. Useful for independent per-tree models, **not** for later spatially joining tiles.
- **Z**: write the current LAS Z **unchanged**. If `--normalize ground` was used, this is KNN-IDW ground-relative height; if `--normalize none` was used, this is unnormalized Z.
- The writer does **not** subtract `min_z`, clip negative heights, or re-run normalization.

PLY itself does not carry a geospatial reference system or the original XY centre. The accompanying JSON metadata includes `x_origin`, `y_origin`, `xy_transform`, `z_method`, and `negative_z_points` so coordinates can be reconstructed. The exported `float32` cannot exactly represent every original high-precision double value; centre-shifting limits loss of precision for large UTM-like coordinates.

## 8. Outputs and tests

For a two-tile collection with `--collection-action standardize --export-ply`, typical output is:

```text
results_batch/
├── collection_summary.json                 # original pre-processing consistency check
├── collection_processing_summary.json      # processed file list and worker outcomes
├── worker_logs/                            # parallel run logs (if workers > 1)
└── standardized/
    ├── tile01.laz                           # upstream validation + new processing
    ├── tile01.json                          # before/after metadata and processing QC
    ├── tile01.ply                           # XY-centred XYZ float32
    ├── tile02.laz
    ├── tile02.json
    └── tile02.ply
```

The original standardizer may additionally write `.log.jsonl` and convex-hull GeoJSON files.

Run all tests in the repository root:

```bash
Rscript run_local.R --help
Rscript tests/test_cli.R
Rscript tests/test_processing.R
Rscript tests/test_ply.R
Rscript tests/test_parallel.R
Rscript tests/test_pipeline.R           # integration, requires lidR + RCSF
```

Optionally inspect a generated PLY with NumPy:

```bash
python -m pip install numpy
python scripts/verify_ply_numpy.py results_batch/standardized/tile01.ply
```

The verifier checks the header, vertex count, payload byte length, XYZ names, and `np.float32` dtype. It prints Z range and the count of negative Z values; **negative values are not treated as a binary format error**.

## 9. Limitations and quality control

- **Not an official 3DTrees release.** Keep the upstream checkout intact and review the original project's licensing information.
- **Local R installation differs from Docker.** The upstream `Dockerfile` installs a patched `rlas` build; atypical Extra Bytes may require its modifications on your host.
- **Each tile is normalized independently.** CSF/IDW run on each LAS/LAZ file, not a stitched collection. Points close to a boundary may be inaccurately modelled if neighbouring terrain points are absent. For rigorous seamless terrain normalization, consider buffered tiles or a shared DTM in a follow-up implementation.
- **Ground labels may change.** `--normalize ground` deliberately reruns CSF; it does not merely trust existing class-2 points.
- **No implicit noise or ground processing.** You must pass `--sor` and `--normalize ground` to request the full pipeline. The defaults preserve the prior local standardizer behavior.
- **Possible negative normalized Z.** A minimum around -20 m indicates a serious ground-model/outlier concern. Check how many points are negative, whether the negative values cluster at tile edges, whether wrong points were classed as ground, and whether SOR was run. Do not mask this by shifting Z or automatically dropping these points.
- **XY coordinate systems:** for shared collection centring, all tiles must have the same valid planar CRS. The upstream standardizer has a fallback for invalid CRS that can change XY coordinates; any such repair should be audited before relying on a shared origin.
- **Memory:** the upstream collection check runs serially, then each worker holds a LAS/LAZ in RAM and may use additional memory during CSF/IDW. Begin with `--workers 2`; raise it only with sufficient memory.
- **Safety:** existing generated outputs are not overwritten without `--overwrite`. Keep the raw LAS/LAZ sources unchanged.
- **Runtime validation:** the code, package layout, and PLY format were reviewed, but the full R/lidR/CSF pipeline must still be tested on your local R installation and representative LiDAR files.

## 10. References and attribution

1. **Original repository:** 3dTrees-earth. [*3dtrees-pc-standard: LAS/LAZ file checks and standardization*](https://github.com/3dTrees-earth/3dtrees-pc-standard). Original validation, CRS checks, standardization, and collection QC.
2. **SOR:** `lidR` package documentation, [Noise Segmentation Algorithm: `sor()`](https://search.r-project.org/CRAN/refmans/lidR/html/noise_sor.html). Defines `k`, `m` and `quantile=TRUE` threshold behavior; references the Point Cloud Library SOR method.
3. **CSF:** `lidR` documentation, [Ground Segmentation Algorithm: `csf()`](https://rdrr.io/cran/lidR/man/gnd_csf.html); underlying implementation [RCSF](https://cran.r-project.org/package=RCSF).
4. **KNN-IDW:** `lidR` documentation, [Spatial Interpolation Algorithm: `knnidw()`](https://rdrr.io/cran/lidR/man/dtm_idw.html), with defaults `k=10`, `p=2`; [Normalize point cloud](https://rdrr.io/cran/lidR/man/normalize.html).
5. **Conceptual background:** [The lidR book — Ground classification](https://r-lidar.github.io/lidRbook/gnd.html) and [Height normalization](https://r-lidar.github.io/lidRbook/normalization.html).
6. **PLY:** [Polygon File Format (PLY)](https://paulbourke.net/dataformats/ply/), binary little-endian and vertex property conventions.

The `local/` scripts and new CLI are extensions to upstream code, not replacements for the original repository's `src/` scripts.

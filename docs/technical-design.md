# antenna-r technical design

## 1. Overview

`antenna_r` evaluates far-field antenna gain (dBi) towards any direction. All models implement
`GainPattern`; constructors validate and precompute, evaluation is allocation-free `f64` math.
Architecture context: [arc42](arc42/architecture.md), [C4](c4/1-context.md),
decisions in [docs/adr](adr/).

## 2. Components

| Module | Main items | Depends on |
|---|---|---|
| `direction` | `Direction` (`from_theta_phi`, `from_uv`, `from_uv_back`, `from_vec3`, `from_tilts`, `from_el_over_az`, `from_el_and_az`, `from_az_over_el`, inverses, `is_nan`, `ScanAngles` interop) | `geometry_r::math`, `geometry_r::satellite` |
| `pattern` | `GainPattern`, `AnyPattern`, `Isotropic`, `CosineQ`, `DEFAULT_FLOOR_DBI` | `rf-r::db` |
| `parabolic` | `UniformAperture`, `TaperedAperture`, `GaussianBeam` | `math`, `rf-r::antenna`, `rf-r::fspl` |
| `parabolic::itu` | `ItuS465` (+ `S465Variant`), `ItuS580`, `ItuS1428`, `ItuF699`, `ItuF1245` (+ `F1245Model`), `ItuS672` (+ `S672SideLobe`), `ItuS1528` (+ `S1528SideLobe`), `ItuS1528Ngso` (+ `S1528Orbit`), `ItuS1528Taylor` (+ `S1528_TAYLOR_MAX_LOBES`), `ItuBo1213`, `ItuBo1295`, `Ap30EarthReceive` (+ `Ap30EarthKind`), `Ap30Satellite` (+ `Ap30SatelliteKind`), `Ap30aEarthTransmit` (+ `Ap30aPlan`), `PolarComponent` | `math`, `rf-r::db` |
| `grd` | `GridPattern`, `GridAxis`, `GridType`, `Interpolation`, `OutOfGrid` | `analysis` |
| `grd::ticra` | `GrdFile`, `GrdSet`, `FieldComponents`, `MAX_GRID_POINTS`, `MAX_SETS` | `grd`, `math` |
| `grd::table` | `parse_theta_phi_table`, `parse_symmetric_cut` | `grd` |
| `steer` | `Steered<P>`, `Mount`, `AxisRange` (private fields, always valid), `SteeringLimits`, `ScanLoss`, `pointing_loss_db` | `geometry_r::math` |
| `array` | `PhasedArray<E>` (incl. `with_excitation`, `power_efficiency`), `MultiBeamArray<E>`, `SteeringMode` | `math`, `rf-r` |
| `array::excitation` | `ExcitationLimits` (phase-only, attenuator range / bits), `quantise_phase` | — |
| `array::synthesis` | `synthesize` (alternating projections over `PatternBound`s, fixed or maximised coverage level), `place_nulls` (closed-form minimum-change nulls), `coverage_start` (matched start for wide coverages), `SynthesisOptions`, `Synthesis` | `array::excitation`, `math`, `rayon` (feature `parallel`) |
| `array::lattice` | `linear`, `rectangular`, `triangular`, `concentric_rings`, `circular_mask`, `polygon_mask` | — |
| `array::taper` | `uniform`, `cosine_on_pedestal`, `taylor`, `chebyshev`, `separable`, `taper_efficiency`, `power_efficiency` | `math` |
| `array::grating` | `grating_lobes`, `has_grating_lobe` | — |
| `array::kernel` | `ArrayKernel` (`PhasedArray::kernel`): shift-invariant array gain of a planar array, separable 1D tables or a 2D table, phasor-recurrence fill | `math`, `rayon` (feature `parallel`) |
| `frames` | `direction_from_satellite`, `gain_from_satellite`, `gains_from_satellite`, `direction_from_station`, `gain_from_station` | `geometry_r` |
| `analysis` | `cut`, `gain_map_theta_phi`, `gain_map_uv`, `beam_edge_rad`, `beamwidth_rad`, `cut_features`, `mean_gain_db(_piecewise)`, `directivity_dbi`, `find_peak`, `refine_peak` | `math` |
| `math` | `Complex`, `bessel_jn`, `lambda_n`, `gauss_legendre`, `ellipse_radius`, `chebyshev_t` | — |
| `batch` (feature `parallel`) | `par_gain_dbi_batch`, `par_array_gain_dbi_at` | `rayon` |
| `error` | `AntennaError`, `Result` | `thiserror` |

## 3. Data model

No persistence. Key in-memory structures:

- `Direction`: one `Vec3` (unit vector, antenna frame).
- `GridPattern`: grid type, two `GridAxis` (start, end, count), gains in dB in a `Vec<f64>`
  (X fastest; `NaN` = missing), interpolation and out-of-grid policy.
- `GrdFile`: header lines, `FieldComponents`, `GridType`, `Vec<GrdSet>` with two complex
  components per point.
- `PhasedArray<E>`: element pattern, positions as structure of arrays behind an `Arc` (shared by
  `MultiBeamArray` beams), taper, failure mask, amplitude/phase errors, steering, and derived
  amplitudes, projections `r_n·û0` and phases. `array_factor` sums the element terms in four
  partial sums over `as_chunks::<4>()` with `math::branch_free_sin_cos`, so the loop vectorises;
  a phase beyond 10⁶ rad redoes the sum in order with `f64::sin_cos` (ADR 0008).
  Every per-element list is behind an `Arc` too (ADR 0009): a copy costs no list, and steering it
  replaces its projection `r_n · û0` alone, or its phases as well with phase shifters. Changing the
  taper, failures or errors of a copy leaves the original as it was.
  Towards its own steering direction, a true-time-delay beam whose element phases are all zero
  returns the sum of its amplitudes (kept as the lanes of the sum would add them) without summing
  over the elements: the same value to the bit (ADR 0010).
- `Steered<P>`: pattern, mount, limits, axes, roll, bias and the combined rotation matrix.

## 4. Interfaces

Rust API only (see `cargo doc`). Text inputs:

**TICRA GRASP grid (`.grd`, ASCII)**: header lines up to `++++`; `KTYPE` (= 1);
`NSET ICOMP NCOMP IGRID`; `NSET` lines `IX IY`; per set `XS YS XE YE`, `NX NY KLIMIT`, then per
row optional `IS IN` and one line per point with `2·NCOMP` reals. Supported `ICOMP` 1–4,
`IGRID` 1, 4, 5, 6, 7, `NCOMP` 2 or 3 (third component ignored). Example:

```text
example beam
++++
1
1 3 2 7
0 0
0.0 0.0 90.0 10.0
2 2 0
3.16 0.0 0.0 0.0
3.16 0.0 0.0 0.0
1.0 0.0 0.0 0.0
1.0 0.0 0.0 0.0
```

**CSV tables**: `θ_deg, φ_deg, gain_dBi` (or `θ_deg, gain_dBi` for a symmetric cut), separated by
commas, semicolons or spaces; `#` comments; optional first header line; any record order, but the
samples must form a complete regular grid.

## 5. Key flows

- **Evaluate a pattern**: `Direction` → model closed form → floor. `NaN` in, `NaN` out: every
  model checks `Direction::is_nan` before clamping to its floor, because `f64::max` would turn a
  `NaN` gain into the floor. The contract (no `NaN` for finite input, no gain above
  `peak_gain_dbi`, `NaN` for non-finite input, batch equal to scalar) is checked on every model by
  `tests/contract.rs`.
- **Constructor validation**: parameters are checked one by one *and* in combination where a
  combination would break the contract (e.g. an ITU-R peak gain below the envelope at `φmin`, a
  `D/λ` so small that the first side lobe passes the far angle, a BO.1213 constant `C ≥ 0`).
- **Steered evaluation**: `d_ant = Rᵀ d_mount` → optional scan-plane compression
  (`a ← a·cos θs` along the scan plane) → inner pattern → `+ 10 n log10(cos θs)`.
- **Array evaluation**: `Σ a_n exp(j(k r_n·û + ψ_n − k_TTD r_n·û0))` → `|AF|²/Σa²` → plus element gain → floor.
- **GRD parse** error paths: every record checks its field count and values; counts are bounded
  before allocation; failures return `AntennaError::Parse { line, reason }`.

## 6. Configuration

None at runtime. Cargo feature `parallel` (off by default) enables `batch`.

## 7. Build, test and release

```bash
cargo build
cargo test --all-features          # unit + integration + README/doc tests
make check                         # fmt, clippy -D warnings, tests, rustdoc -D warnings,
                                   # 100 % line coverage, cargo audit, MSRV 1.88, docs checks
cargo bench                        # criterion: benches/antenna_bench.rs
bash scripts/docs/new_adr.sh "t"   # new ADR
```

Release: not published yet. Before a first release, switch the sibling crates to crates.io
versions, update `CHANGELOG.md`, tag, and only run `cargo publish` with the owner's go-ahead.

## 8. Operations

Library: no logging, metrics or health checks. Failure modes are returned as `AntennaError`.

## 9. Security

Pattern files are untrusted input. The GRD parser bounds the total number of points
(`MAX_GRID_POINTS` = 2²⁴) and sets (`MAX_SETS` = 4096), and also ties the points to the input
length (one per `MIN_BYTES_PER_POINT` = 2 bytes, at least `MIN_POINT_BUDGET` = 4096), so a few
header lines cannot make it allocate a huge grid: memory stays proportional to the input. It
rejects non-finite numbers and out-of-range counts, and never indexes with unchecked file values.
The CSV reader checks the grid size against the record count and `MAX_GRID_POINTS` before
allocating (a few records on the diagonal of a huge regular grid are rejected, not allocated), and
rejects tables and cuts in which a grid point has no record (records that round onto the same
point would otherwise replace each other silently). The GRD writer cannot be steered by its
input: header lines that would end the header are escaped and non-finite fields are written as
zero. `tests/untrusted_input.rs` feeds every truncation and thousands of garbled variants of
valid files to the readers.

Sizes computed from caller values (grid point counts, kernel table samples, lattice elements,
grating-lobe orders, peak-search grids) use checked or floating-point arithmetic against a cap
(`MAX_TABLE_SAMPLES`, `lattice::MAX_ELEMENTS`, `grating::MAX_SPACING_WAVELENGTHS`,
`analysis::MAX_PEAK_SEARCH_POINTS`), so no finite input overflows, allocates without bound or
starts an endless loop. Counts the caller gives directly (`samples`, `n_phi`, Gauss–Legendre
nodes) are taken as the amount of work asked for. `unsafe` is forbidden. `cargo audit` runs in
CI; Dependabot watches dependencies.

## 10. Known limitations

- ITU-R S.672-4 recommends 2 (shaped beams) is not modelled: it needs the coverage contour.
- ITU-R patterns follow the editions in force in 2026-11; new editions must be re-checked.
- GRD `ICOMP` 5–9 and `IGRID` 2, 3, 8+ are unsupported; only total power is computed (no
  co/cross-polar split yet).
- Analytic apertures are front-hemisphere models (back hemisphere = floor).
- No circular Taylor taper; no mutual coupling. The separable fast path exists as
  `array::kernel` (planar arrays without phase quantisation).
- `PhasedArray::peak_gain_dbi` is an upper bound (coherent sum at the element peak), not the
  pattern maximum; use `analysis::find_peak` for the true maximum.
- Field normalisation of GRD files follows GRASP's 4π W convention (confirmed by the owner).

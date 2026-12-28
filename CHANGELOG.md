# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses semantic versioning.

## [Unreleased]

### Added
- `GainPattern` trait, `AnyPattern`, `Direction` with TICRA and `ScanAngles` conventions.
- Parabolic models: uniform and tapered circular apertures, circular and elliptical Gaussian beams.
- ITU-R S.465-6 (with Notes 4 and 5), S.580-6 and S.672-4 (recommends 1) patterns.
- ITU-R S.1428-1, F.699-9, F.1245-3 (average and Annex 1 generalised), S.1528-1 (recommends 1.2,
  1.3 and 1.4), BO.1213-1 and BO.1295-0 patterns, and the Radio Regulations Appendix 30/30A
  (APS30) earth-station and satellite patterns, with `PolarComponent` for co/cross-polar gain.
- TICRA GRASP `.grd` reader and writer, CSV θ/φ tables and 1-D cuts, `GridPattern` interpolation.
- Steerable antennas: free, az/el and X-over-Y mounts, limits, roll, pointing error, scan loss.
- Phased arrays: lattices, uniform/cosine/Taylor/Chebyshev tapers, phase and TTD steering,
  phase quantisation, failures and errors, multi-beam, grating-lobe prediction.
- Frames integration with `geometry_r`, pattern analysis helpers, optional `parallel` feature.
- `array::kernel`: `PhasedArray::kernel` and `ArrayKernel` — the shift-invariant gain of a planar
  array without phase quantisation (natural or shaped beams, phase or true-time-delay steering,
  squint off the design frequency), tabulated once as two 1D tables (rectangular grid with
  row × column weights, the separable fast path) or one 2D table; a gain costs a few lookups
  (≈ 12 ns against ≈ 6 µs for 400 elements).
- Array excitation: `PhasedArray::with_excitation` (per-element amplitude and phase offset added
  to the steering phase), accessors (`excitation`, `positions`, `failed`, `phase_bits`,
  `steering_phases_rad`, `radiated_amplitudes`), `power_efficiency` (per-element amplifiers).
- `array::excitation`: `ExcitationLimits` (phase-only, attenuator range and resolution),
  `quantise_phase`.
- `array::synthesis`: `synthesize` (lower / upper gain bounds at sampled directions, coverage level
  fixed or maximised, hardware limits, warm start) and `place_nulls` (closed-form nulls).
- `array::synthesis::coverage_start`: matched start for a coverage far wider than the beam
  (least-squares fit of a flat, in-phase field over the lower-bounded samples).
- `analysis::find_peak` and `analysis::refine_peak` (true pattern maximum).
- `math::Complex`: `ZERO`, `conj`, `scale`, `abs`, subtraction.
- `Direction::is_nan`; `AxisRange::min_rad` and `AxisRange::max_rad`; `S1528_TAYLOR_MAX_LOBES`
  re-exported from `parabolic::itu` (it was cited in the docs but unreachable).
- `tests/contract.rs`: the `GainPattern` contract (NaN in → NaN out, never NaN or above the
  declared peak for finite input, seam continuity, batch = scalar) checked on every model,
  including wide-beam, low-gain and cross-polar variants.
- Runnable doc examples for the main entry points (`Steered`, `Mount`, `GrdFile`, tapers,
  lattices, multi-beam, steering and squint, Gaussian beams, parallel batches).

### Changed
- `PhasedArray::array_factor` (and every exact array gain) sums in four partial sums over
  fixed-size chunks with a branch-free sine and cosine (`math::branch_free_sin_cos`, fdlibm
  reduction and polynomials, within 1e-15 of `f64::sin_cos` up to 10⁶ rad), so the loop vectorises:
  `phased_array_1024_elements_1k_dirs` 12.7 → 3.2 ms, `array_400_exact_gain` 4.14 → 1.26 µs.
  Phases beyond 10⁶ rad fall back to `f64::sin_cos`. Results change by rounding only (ADR 0008).
- Steering a copy of a `PhasedArray` is 14 times faster (7.6 → 0.54 µs) for 1 024 elements by true time delay: copies share their
  per-element values, and steering replaces only what depends on the direction. Gains change by
  rounding only (ADR 0009).
- The gain of a true-time-delay beam towards its own steering direction no longer sums over the
  elements: every element is in phase there, and the factor is the sum of the amplitudes, kept when
  the array is built. The value is the same to the bit; 7.2 µs → 16 ns for 1 024 elements (ADR 0010).
- Synthesis with a maximised coverage level aims at the power mean of the coverage gains (was the
  median) and keeps shaping until the weakest sample reaches it: a coverage-only goal far wider
  than the start beam is now filled instead of being returned unchanged as "feasible".
- `PhasedArray::with_phase_bits` quantises the total phase (steering + excitation offset); with
  zero offsets the result is unchanged.
- **Breaking:** `AxisRange` fields are private (use `AxisRange::new` and the accessors), so a
  reversed range can no longer be built and make `Steered::point_at_clamped` panic.
- ITU-R constructors reject parameter combinations that broke the pattern: S.465 / S.580 with a
  peak gain below the envelope at `φmin` or with `φmin ≥ 48°`; F.699 and the F.1245 average model
  when the first side lobe would end beyond the far angle (e.g. F.699 with `D/λ ≤ 2.08` from 1 to
  70 GHz); BO.1213 without a main lobe (`Gmax ≤ G1`) or with `C ≥ 0`; RR Appendix 30
  earth-station and satellite patterns with a non-positive peak gain (Curve C is `−Gm`);
  S.1528 Taylor with a side-lobe ratio whose parameter `A` overflows.
- `lattice::polygon_mask` keeps points on the polygon boundary (like `circular_mask`).
- `excitation::quantise_phase` accepts every `bits` value (no shift overflow) and is shared with
  `PhasedArray`.
- `PhasedArray::kernel` rejects steps that would overflow the sample count or exceed
  `MAX_TABLE_SAMPLES`, for 1D tables too.

### Fixed
- ITU-R S.672-4 elliptical beams: Table 1 `a` now includes its square root
  (`2.58 √(1 − log z)`); circular beams were unaffected.
- `GaussianBeam`, and models that only checked `w` for `NaN` (`Isotropic`, `CosineQ`, apertures,
  `GridPattern`, `PhasedArray`, S.1528 Taylor), returned the floor or a finite gain for a direction
  with `NaN` components; they now return `NaN`. `PhasedArray::gain_dbi_at` returns `NaN` for a
  `NaN` frequency.
- S.672 / S.1528 envelope: the back-lobe level `LB` now applies beyond 90° for wide beams too
  (segments (2) and (3) ran into the back hemisphere).
- `peak_gain_dbi` of the BO.1213 and RR Appendix 30 earth-station cross-polar patterns is the true
  maximum (`max(Gmax − 17, 0)`; Curve B tops out at −19.93 dB, not −20 dB).
- `gain_at_deg` / `relative_gain_db` helpers of S.672, S.1528 and Appendix 30 return `NaN` for a
  non-positive beamwidth instead of an arbitrary value.
- Synthesis with true-time-delay steering quantised the steering phase with the offsets, unlike
  `PhasedArray`, so its predicted gains disagreed with the array built from its result.
- `grd::table::parse_theta_phi_table` could allocate `thetas × phis` values for a short file
  (records along a diagonal); `GridPattern::new` could overflow `x.count · y.count` and accepted
  invalid public `GridAxis` fields.
- `Steered::point_at_clamped` with a `NaN` target corrupted the pointing; it is now ignored.
- `Cargo.lock`: `pin-project-lite` 0.2.17 (yanked, via criterion) updated to 0.2.19.
- `GridPattern::normalised_to_directivity` panicked for fewer than two θ edges or a zero node or
  azimuth count; it now returns `InvalidParameter`.

### Security
- `GrdFile::parse` bounds the declared points by the input length (`MIN_BYTES_PER_POINT`,
  `MIN_POINT_BUDGET`) as well as by `MAX_GRID_POINTS`: a 54-byte file could make it allocate
  about 0.5 GiB.
- `grd::table::parse_symmetric_cut` rejects a cut with a θ sample no record fills, as the θ/φ
  table already did: records closer than the regularity tolerance silently replaced each other.
- `GrdFile::parse` row limits use checked addition (`IS + IN` could overflow on 32-bit targets).
- `GrdFile::to_grd_string` escapes header lines that would end the header (`++++`, embedded line
  breaks) and writes non-finite fields as zero, so its output always reads back.
- Counts derived from finite caller values are capped instead of overflowing, aborting on a
  failed allocation or looping without end: `grating_lobes` (`MAX_SPACING_WAVELENGTHS`),
  `find_peak` (`MAX_PEAK_SEARCH_POINTS`), `linear` / `rectangular` / `triangular` /
  `concentric_rings` (`lattice::MAX_ELEMENTS`).
- `tests/untrusted_input.rs`: every truncation and 9 000 garbled variants of valid GRD and CSV
  files are rejected or read into patterns that honour the `GainPattern` contract.

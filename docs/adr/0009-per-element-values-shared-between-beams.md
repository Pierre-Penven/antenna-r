# 0009. Per-element values shared between beams

Date: 2026-12-28
Status: Accepted

## Context

A multi-beam payload steers one array into many beams, again at every instant: each beam is a copy
of a `PhasedArray` steered to its direction. Positions were shared, but a copy duplicated eight
per-element lists (taper, excitation phases, failures, two error lists, amplitudes, projections,
phases) to replace two of them, and with true time delay only the projection `r_n · û0` depends on
the direction. The projection was computed with `f64::mul_add`, a function call per operation on
targets without a fused multiply-add, the x86-64 baseline among them.

## Options considered

1. A separate type for a steered beam that borrows its array: a lifetime in every caller that
   keeps beams, and a second type with the gain methods.
2. Every per-element list behind an `Arc<[_]>`, replaced and never written in place.
3. Computing the projection within the array factor: no list per beam, but more work in the inner
   loop, which runs far more often than steering.

## Decision

Option 2, and plain products for the projection.

- Setters and `steer` replace a list; copies keep the one they had.
- From true time delay to true time delay, the phases hold and are not computed again.
- The projection is `x·u0 + y·v0 + z·w0`, as in the array factor, so that it vectorises.

## Consequences

- Steering a copy of 1 024 elements: 14 times faster (7.6 → 0.54 µs) (`steer_a_copy_of_1024_elements`).
- The public API does not change; `PhasedArray` stays `Clone`, `Send` and `Sync`.
- Results change by rounding only: the projection in its last digits, gains within about 1e-12 dB
  away from nulls.
- `with_*` setters each still make their own lists: they are for building an array, not for beams.

# 0010. The array factor towards the steering direction without a sum

Date: 2026-12-28
Status: Accepted

## Context

A payload model asks each beam for its gain towards the station it serves, which is most often the
very point the beam is steered at. The array factor there was summed over the elements like any
other, about 4 to 7 ns per element, although every element is then in phase.

Two faster sums were measured first and set aside. A closed form along the rows of a lattice
(`sin(n·h) / sin(h)`) is 4 to 12 times faster, but only for elements in exactly regular rows: arrays
described by positions rounded to the micrometre, on a lattice turned by an angle, do not qualify,
and fitting a lattice to them moves far sidelobes by 0.01 to 0.03 dB. The sum itself is vectorised
and near what its operations cost.

## Options considered

1. Leave it to the callers to know the peak gain: each caller repeats the rule and its conditions.
2. In `PhasedArray::array_factor`: when the direction is the steering direction and no element has
   a phase, return the sum of the amplitudes.

## Decision

Option 2, only where it is exact.

- With true time delay, element `n` has phase `k·(r_n·û) − k·(r_n·û₀)`, both products computed
  by the same expression: towards `û = û₀` (the same bits) it is zero at every finite frequency.
- The condition: true time delay, every element phase zero (no excitation phase, no phase error),
  the three components of the direction equal to the steering's to the bit, a finite frequency.
- The value is the sum of the amplitudes added in the order of the lanes of the element sum, kept
  when the amplitudes are set, so the result is that of the sum to the bit.
- Phase shifters are left out: their phases cancel at the design frequency only.

## Consequences

- A gain towards the steering direction: 7.2 µs → 16 ns for 1 024 elements
  (`gain_of_1024_elements_at_the_steering_direction` against `gain_of_1024_elements_next_to_it`).
- No result changes, and no public API.
- A direction that differs by one bit takes the sum: callers that want the shortcut pass the very
  direction they steered to.

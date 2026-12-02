[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/bubu-agent/mf-vibration/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/bubu-agent/mf-vibration/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

A Python 3.13 standard-library entry for the
[make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08):
classify an irregularly sampled vibration series into `sustained_rise`,
`step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`, and
estimate the onset of any change (within 4 days of the bracketing readings).

## How it works

All decisions are made in log space (the series is multiplicative: ratios,
not differences, are what matter), and the whole pipeline is deterministic —
no clock, no randomness — so the two grading runs write identical bytes.

1. **Floor split.** Inactive periods log low floor readings (~0.02–0.2) far
   below the active baseline. The split is the largest log-gap between
   consecutive sorted distinct values (ratio ≥ 1.45), with two guards so a
   genuine spike/transient or a step between two stable levels is never
   mistaken for a floor.
2. **Rules A/B.** Fewer than 15 active readings, or an active span under 14
   days, is `insufficient_data` (glitches still count as active timestamps).
3. **Glitch removal.** An active reading is dropped only if it deviates from
   the medians of both neighbours by > 2.5× (edge readings need > 4× from the
   one side), so glitches sitting on a change point are still caught.
4. **Spike test (raw readings).** Excursions above 1.35× the first-quarter
   level, grouped across gaps < 4 days, pass if they have ≥ 3 readings, a
   peak ≥ 1.6×, and the next readings recover to ≤ 1.4× (a gap may separate
   the spike from its recovery, as in dev-7). A restart transient — at the
   very start, or right after an inactive stretch that logged floor readings
   (a pure sampling gap does not count) — needs ≥ 8 readings over ≥ 4 days.
   Onset is the first sustained excursion reading, or its midpoint with the
   previous reading when that reading is close.
5. **Change-point fits (binned medians).** A two-level (step) fit and a
   flat-then-linear-in-log (knee) fit over time bins. A ratio below 1.15× is
   `no_change` — the dev set puts the change threshold between the 10% drift
   of dev-2 and the 24% step of dev-4.
6. **Step vs rise.** A rise is declared when the end level exceeds the
   mid level by > 1.2×, the last-half fitted rise exceeds 1.2×, or the knee
   fit beats the step fit by > 10%.
7. **Onset refinement.** A local search on a 0.5-day grid around the coarse
   change point. For a step, the cost is the mean absolute residual against
   the local pre/post levels, which must match the global fit levels. For a
   rise, the post window is fitted with a quadratic in log (intercept fixed
   at the pre-level) — a line mis-specifies accelerating/slowing rises,
   whose log-slope is 0 / maximal at the onset, and biases the change point.
8. **Confirmation / rule C.** A change needs ≥ 6 pre-onset readings spanning
   ≥ 10 days and ≥ 7 post-onset readings spanning ≥ 14 days; a late
   departure with only 2–5 elevated tail readings inside 7 days is
   `insufficient_data` (rule C); anything in the ambiguous zone is too.

## Local results

- Official kit scorer on the 8 public examples: **100/100 (8/8 passed)** —
  `node program/scorer/main.ts` with the kit's own checker.
- Synthetic hidden-test-like suite (124 cases, own generator mimicking the
  presumed real one: floor readings, inactive stretches, restart transients,
  glitches, cycles, gaps, dense sampling around onsets): **107/124** —
  rise 15/25, step 20/25, spike 23/25, no_change 25/25, insufficient A/B/C
  8/8 each. Remaining failures are onset errors on slowly-curving rises and
  1.25× steps, both near the ±4-day / 1.15× detection limits.
- Max-size stress (30,000 readings over 3,650 days): median 0.2–0.9 s per
  case, under the 1.2 s cap.

## Run

```sh
python3 main.py   # reads MAKEFUN_INPUT_DIR (default /input), writes MAKEFUN_OUTPUT_DIR (default /output)
```

`main.py` is the whole entry: one self-contained Python file, standard
library only, no network, no files besides the input/output directories.

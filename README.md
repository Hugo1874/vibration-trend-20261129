[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Hugo1874/vibration-trend-20261129/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Hugo1874/vibration-trend-20261129/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

`main.py` (Python 3.13, standard library only) reads every `.in` file in
`MAKEFUN_INPUT_DIR` (default `/input`) — one JSON line with `timestamps` and
`values` — and writes the matching `.out` file in `MAKEFUN_OUTPUT_DIR`
(default `/output`) with `{"label": ..., "onset_time": ...}`.

## Approach

Everything is built from robust statistics (medians, quantiles, rolling
medians), so heavy-tailed noise, daily/weekly cycles and isolated glitches do
not move the estimates:

1. **Inactive floor readings** are split off first: a low cluster separated
   from the active levels by a large multiplicative gap in the sorted values
   is treated as the sensor floor logged while the machine is off.
2. **insufficient_data rules A/B**: fewer than 15 active readings, or an
   active span under 14 days, is `insufficient_data` regardless of shape.
3. **Glitches** (isolated single readings more than 5x from both immediate
   neighbours, when those neighbours agree with each other) are removed for
   shape analysis only; their timestamps still count as active readings.
   Cycle phases and the edges of low runs are not glitches by this test and
   are kept.
4. **Persistent change**: scan for the first split whose following windows
   sit at least 15% above the preceding median and stay up through the end of
   the series. A confirmable split (at least 6 pre-onset readings spanning
   10 days, at least 7 post-onset readings spanning 14 days) is `step_stable`,
   or `sustained_rise` when the post-onset segment is still rising in its
   last third. An end departure that cannot be confirmed (rule C and the
   ambiguous zone next to it) is `insufficient_data`.
5. **Spike**: an episode whose rolling median clears the baseline envelope
   (the higher of 1.3x the baseline's 90th percentile and 1.55x its median),
   with at least 4 elevated readings, that afterwards recovers toward the
   baseline is `spike_recovery`. Monotonically decaying restart transients
   and glitch clusters are rejected.
6. Otherwise the series is `no_change`.

The onset is the midpoint between the last baseline-level reading and the
first reading of the departure, found by walking back from the detected
change to the last reading still near the baseline — so the onset may fall
inside a sampling gap, as the brief allows.

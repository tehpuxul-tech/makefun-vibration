# makefun-vibration

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/tehpuxul-tech/makefun-vibration/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/tehpuxul-tech/makefun-vibration/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

## Vibration trend classification and onset estimation

A deterministic program for the make.fun competition
**"Vibration Trend Classification and Onset Estimation"**
(`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`).
It reads one irregularly sampled vibration series, identifies the
underlying trend, and estimates the start of any lasting or temporary
change.

Bounty: https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08

## Method

All work is done in log space, where multiplicative changes are additive.

- **Floor split:** inactive periods log a low "floor" level. The floor is
  split off at the largest log-gap in the sorted values, with guards so a
  genuine level shift (a step) is not mistaken for a floor.
- **Glitch removal:** isolated outliers far from the 7-reading rolling
  median are dropped. A spike peak has a spike-mate nearby and a step edge
  has elevated post-step readings, so both survive; low outliers are
  always dropped.
- **Insufficient data (rules A/B/C):** fewer than 15 active readings, an
  active span under 14 days, or a departure only in the last 2–5 readings.
- **Change detection:** a smoothed rise (max 7-day rise, end-vs-start
  level) gates the smoothed branch; a raw run of ≥ 2 consecutive elevated
  readings with a confirmed recovery catches narrow spikes the smoothing
  would dilute.
- **Spike vs step vs rise:** a spike peaks well above its end level and
  recovers; a rise keeps climbing (hockey fit beats the step fit, or a
  strong post-kink slope); otherwise it is a step.
- **Onsets:** spike = midpoint between the last pre-run reading and the
  first run reading; step = the step-fit changepoint; rise = the kink of a
  continuous two-line fit on the 21-reading smoothed series (the pre-onset
  baseline is allowed its own slope, so a cycle upswing or gentle drift is
  not mistaken for the rise).
- **Confirmation:** a detected change needs enough readings spanning
  enough days on both sides of the onset; an unconfirmed tail departure
  is `insufficient_data`, an unconfirmed mid-series bump is `no_change`.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Reads each `*.in` file (one UTF-8 JSON line with `timestamps` and
`values`) from the input dir and writes the matching `*.out` file (one
UTF-8 JSON line with exactly `label` and `onset_time`) to the output
dir. Python 3.13 standard library only, no dependencies.

## Verification

- Kit dev examples: **8/8 accepted** by the kit's own checker
  (`examples/reference/checker/main.ts`), labels and onsets within the
  4-day tolerance.
- Synthetic stress test (200 generated series, 40 per label, mimicking
  the observed generator with its confirmed-change guarantees):
  **183/200** — insufficient_data 40/40, no_change 36/40,
  spike_recovery 37/40, step_stable 37/40, sustained_rise 33/40.
- Deterministic: byte-identical outputs on repeated runs.
- Performance: 0.38 s end-to-end (including Python startup) at n = 30,000,
  against a 1.2 s per-case cap.

## Referral

Built for make.fun — referral code `3zpa4ve3`
(https://make.fun/r/3zpa4ve3).

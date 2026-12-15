# crack-128-big-numbers-python

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/firehorse20/crack-128-big-numbers-python/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/firehorse20/crack-128-big-numbers-python/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fast prime factorization of up to 128 integers below 2^62 in pure Python 3.13: batch small-factor stripping with chunked primorial gcds, deterministic Miller-Rabin for 64-bit inputs, perfect-square and cube shortcuts, a short Fermat probe, Pollard p-1 stage 1 for hard cases, and Pollard-Brent rho with batched gcds and deterministic restarts.

## Run it

```sh
python3 -P -s main.py
```

The program reads the single case file in `/input` (or `$MAKEFUN_INPUT_DIR`) and writes prime factors, one line per input in non-decreasing order, to the matching file in `/output` (or `$MAKEFUN_OUTPUT_DIR`).

---
<sub>Entered on [make.fun](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>

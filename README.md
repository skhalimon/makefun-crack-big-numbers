# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/skhalimon/makefun-crack-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/skhalimon/makefun-crack-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun free bounty "Crack 128 Big Numbers: Fastest Python
Factorer": factor batches of up to 128 integers below 2^62 into primes,
pure Python, least CPU time wins.

## Approach

- Small factors (primes up to 97) are stripped with one gcd against their
  primorial, computed in C.
- Primality is deterministic Miller-Rabin: bases (2, 7, 61) below
  4,759,123,141, (2, 3, 5, 7, 11) below 2,152,302,898,747, and the
  known seven-base set for everything below 2^64, so strong pseudoprimes
  and Carmichael numbers are judged correctly.
- Perfect squares split by integer square root.
- Remaining hard residuals from the whole batch share Brent's Pollard rho
  searches four at a time: one sequence modulo the product of the four
  residuals advances all four searches at once (CRT), and a gcd against
  the product reveals whichever factor collided first.

## Run

```sh
python3 main.py
```

Reads the batch from `/input/<id>.in` and writes one line of prime
factors per number to `/output/<id>.out`. With no `/input` file it falls
back to stdin/stdout for local sample checks.

## License

MIT — see `LICENSE`.

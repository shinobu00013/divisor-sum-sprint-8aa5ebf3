# divisor-sum-sprint-8aa5ebf3

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/shinobu00013/divisor-sum-sprint-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/shinobu00013/divisor-sum-sprint-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest-Python entry for the [Divisor Sum Sprint](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) competition on make.fun: print sigma(X), the sum of all positive divisors, for up to 128 integers X below 2^62.

The program strips prime factors below 1000 with gcd calls against chunked primorial products, takes perfect squares and cubes apart with integer roots, decides primality with the seven Miller-Rabin bases exact below 2^64, and factors the remaining hard composites six at a time with one Pollard-Brent walk modulo their product (a CRT packing), falling back to a plain Brent walk when a packed walk cannot split a number.

## Run it

```sh
python3 main.py
```

It reads the case from `/input/<id>.in` (first line N, then N lines each holding one X) and writes one sigma(X) per line to `/output/<id>.out`. With no `/input` case present it reads standard input and writes standard output instead.

## License

[MIT](https://opensource.org/license/mit) — see [LICENSE](LICENSE).

---

<sub>Entered on [make.fun](https://make.fun/?ref=w642jqgx&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>

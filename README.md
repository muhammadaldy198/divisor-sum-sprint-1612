# divisor-sum-sprint-1612

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/muhammadaldy198/divisor-sum-sprint-1612/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/muhammadaldy198/divisor-sum-sprint-1612/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest-Python divisor sums for up to 128 integers below 2^62.
Small factors are stripped with C-speed gcd against primorial
chunks (primes to 1000), primes finish in deterministic
Miller-Rabin for <2^64, perfect powers peel to their base, and
the hard remainder (balanced semiprimes) goes to Brent's Pollard
rho with a deferred-product batched gcd, seeded deterministically
from the input. Sigma is assembled multiplicatively. Pure
standard library.

Local proof: sigma matches brute force for every n < 2000,
sigma(2^61-1) = 2^61 (Mersenne prime), sigma(2^61) = 2^62-1,
and a 31-bit-factor semiprime factors correctly; 128-number
batches of primes, smooth composites, and prime powers each run
in well under a tenth of a second locally, semiprimes dominate
the remaining CPU.

## Run it

```sh
printf '3\n36\n97\n4611686018427387903\n' | python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zieelemental/makefun-crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zieelemental/makefun-crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

Entry for the Make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

`main.py` (Python 3.13, standard library only) reads the single
`/input/<id>.in` file — a count N (1 to 128) followed by N integers
between 2 and 2^62 - 1 — and writes `/output/<id>.out` with one line per
integer: its prime factors in non-decreasing order, each repeated as
often as it divides the number. The input/output directories can be
overridden with the `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`
environment variables, as the kit's grade-local driver does.

## Approach

1. **Small factors by primorial gcd.** One `math.gcd` against the
   product of all primes below 1000 reveals every distinct small prime
   factor at once; those are divided out with multiplicity.
2. **Prime powers.** Perfect-square (`math.isqrt`) and perfect-cube
   checks split prime powers immediately, where Pollard rho would need
   about sqrt(p) steps.
3. **Primality.** Deterministic Miller-Rabin exact below 2^64 (the known
   seven bases, with fewer bases below proven thresholds), which also
   rejects the strong pseudoprimes and Carmichael numbers in the tests.
4. **Batched Pollard-Brent rho.** Composite remainders from all numbers
   are grouped (a few hundred bits per group) and split by a single rho
   sequence modulo the group's product: by the Chinese remainder
   theorem that is a rho sequence modulo each member simultaneously, so
   a group costs little more than its hardest member instead of the
   sum. Differences are accumulated into a product reduced every fourth
   step, with one gcd per batch; members that have collided leave the
   group, and the rest continue with the smaller product.
5. **Pollard p-1 stage.** After the first 1024 batched rho steps, each
   unsolved remainder gets a p-1 stage (raising 2 to lcm(1..B) for
   growing B via the built-in `pow`, gcd at each checkpoint, with a
   replay that separates the factors when both are killed together).
   Smooth p-1 values — including the Mersenne-like factors near the top
   of the range — are found far faster than rho would find them; if the
   stage fails, batched rho resumes exactly where it paused.

Everything is deterministic: fixed starting values and polynomials, so
repeated runs write identical bytes. Duplicate inputs are factored once.

---

<sub>Entered on [make.fun](https://make.fun/?ref=yxvetxp5&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>

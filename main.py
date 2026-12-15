# Crack 128 Big Numbers: Fastest Python Factorer
#
# Approach:
#   1. Strip every prime factor below 1000 with a single gcd against the
#      primorial (product of those primes); math.gcd does the work in C
#      and the gcd itself reveals which small primes divide the number.
#   2. Perfect-square and perfect-cube checks split prime powers at
#      once, where Pollard rho would need ~sqrt(p) steps.
#   3. Deterministic Miller-Rabin for < 2^64 (the known seven bases;
#      fewer bases below proven thresholds) decides primality.
#   4. Composite remainders from all numbers are split together by
#      Pollard's rho with Brent's cycle search, run modulo the product
#      of a group of them (a few hundred bits in total).  By the Chinese
#      remainder theorem one rho sequence modulo the product is a rho
#      sequence modulo each member at once, so a group costs little more
#      than its hardest member instead of the sum; a gcd against the
#      product reveals which members have collided, and those leave the
#      group.  Differences are multiplied into an accumulator, reduced
#      modulo the product every fourth step, with one gcd per batch.
#   5. After the first 1024 batched rho steps (which already catch any
#      factor up to roughly a million) a Pollard p-1 stage runs on each
#      unsolved remainder: raising 2 to lcm(1..B) for growing B (up to
#      1200, then 2000 for large remainders) via the built-in pow, with
#      a gcd at each checkpoint.  That finds a factor whenever p-1 is
#      smooth for either prime factor, often enough to beat rho's
#      remaining steps; if it fails, batched rho resumes where it paused.
# Everything is deterministic: fixed starting values and polynomials,
# with rho restarts stepping the polynomial constant upward.

import os
from math import gcd, isqrt, prod

_RHO_FIRST_BUDGET = 1024
_BATCH_BIT_CAP = 384


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    primes = []
    for i in range(2, limit):
        if sieve[i]:
            primes.append(i)
            if i * i < limit:
                sieve[i * i:limit:i] = b"\x00" * ((limit - 1) // i - i + 1)
    return primes


PRIMES = _primes_below(1000)
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Pollard p-1 stages, built lazily on first use.  Each stage raises the
# running value to a multiplier so that after it the value is
# 2**lcm(1..bound) mod n, for bound in the list below; checking the gcd
# at every bound lets a smooth p-1 stop the stage early at no extra cost
# when it does not.  Each stage also keeps the multiplier's prime-power
# factors, for the gcd == n recovery in pollard_pm1.
_PM1_STAGES = None


def _pm1_stages():
    global _PM1_STAGES
    if _PM1_STAGES is None:
        primes = _primes_below(2001)
        stages = []
        prev_exp = 1
        prev_bound = 1
        for bound in (30, 80, 200, 500, 1200, 2000):
            exp = 1
            factors = []
            for p in primes:
                if p > bound:
                    break
                q = p
                while q * p <= bound:
                    q *= p
                exp *= q
                if p > prev_bound:
                    factors.append((p, q))
                else:
                    qp = p
                    while qp * p <= prev_bound:
                        qp *= p
                    if q > qp:
                        factors.append((p, q // qp))
            stages.append((exp // prev_exp, tuple(factors), bound))
            prev_exp = exp
            prev_bound = bound
        _PM1_STAGES = tuple(stages)
    return _PM1_STAGES


def is_prime(n):
    """Deterministic Miller-Rabin, exact for n < 2^64."""
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    if n < 4294967296:  # 2^32
        bases = (2, 7, 61)
    elif n < 2152302898747:  # smallest strong pseudoprime to 2,3,5,7,11
        bases = (2, 3, 5, 7, 11)
    else:  # seven bases deciding every n < 2^64
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho_one(n):
    """A proper factor of odd composite n, by Brent's Pollard rho.

    This is the single-number fallback for the rare batched-rho member
    whose polynomial cycles modulo n itself; it restarts with the next
    polynomial constant whenever that happens.
    """
    c = 1
    while True:
        x = y = 2
        q = 1
        g = 1
        r = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = r - k
                batch = 32 if r < 2048 else 64 if r < 16384 else 128
                if step > batch:
                    step = batch
                whole = step >> 2
                for _ in range(whole):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(step & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1
        if c == n - 2:
            c += 1


def batch_rho(ms, state, budget):
    """Split odd composites ms by batched Brent rho.

    Runs each group at most `budget` polynomial steps (unlimited if
    budget is None) and returns (results, state): results maps an index
    into ms to a proper factor, and state resumes the groups that still
    hold unsolved members.  A group state is
    [indices, c, x, y, q, r, phase, left] with the same meaning as in a
    single rho, except x, y and q are taken modulo the product of the
    group's remaining members.  Passing a state whose index lists have
    had members removed (solved another way) is fine: the product is
    rebuilt and x, y, q reduced modulo it, which preserves each
    remaining member's own rho sequence.
    """
    results = {}
    if state is None:
        order = sorted(range(len(ms)), key=lambda i: -ms[i].bit_length())
        state = []
        group = []
        bits = 0
        for i in order:
            b = ms[i].bit_length()
            if group and (bits + b > _BATCH_BIT_CAP or len(group) >= 8):
                state.append([group, 1, 2, 2, 1, 1, 0, 1])
                group = []
                bits = 0
            group.append(i)
            bits += b
        if group:
            state.append([group, 1, 2, 2, 1, 1, 0, 1])
    new_state = []
    for indices, c, x, y, q, r, phase, left in state:
        indices = list(indices)
        if not indices:
            continue
        modulus = prod(ms[i] for i in indices)
        x %= modulus
        y %= modulus
        q %= modulus
        steps_left = budget
        while indices and (steps_left is None or steps_left > 0):
            step = left
            if steps_left is not None and step > steps_left:
                step = steps_left
            if phase == 0:
                for _ in range(step):
                    y = (y * y + c) % modulus
                left -= step
                if steps_left is not None:
                    steps_left -= step
                if left == 0:
                    phase = 1
                    left = r
                continue
            batch = 32 if r < 2048 else 64 if r < 16384 else 128
            if step > batch:
                step = batch
            ys = y
            whole = step >> 2
            for _ in range(whole):
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            for _ in range(step & 3):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            left -= step
            if steps_left is not None:
                steps_left -= step
            g = gcd(q, modulus)
            if g > 1:
                solved = []
                for i in indices:
                    m = ms[i]
                    gi = gcd(g, m)
                    if 1 < gi < m:
                        results[i] = gi
                        solved.append(i)
                    elif gi == m:
                        # Both factors collided in this batch; replay it
                        # modulo m alone to isolate one of them.
                        xi = x % m
                        ysi = ys % m
                        gg = 1
                        while gg == 1:
                            ysi = (ysi * ysi + c) % m
                            gg = gcd(xi - ysi, m)
                        results[i] = gg if gg < m else rho_one(m)
                        solved.append(i)
                if solved:
                    done = set(solved)
                    indices = [i for i in indices if i not in done]
                    if indices:
                        modulus = prod(ms[i] for i in indices)
                        x %= modulus
                        y %= modulus
                        q %= modulus
            if left == 0 and indices:
                r <<= 1
                x = y
                phase = 0
                left = r
        if indices:
            new_state.append([indices, c, x, y, q, r, phase, left])
    return results, new_state


def pollard_pm1(n):
    """Pollard p-1 stage; a proper factor of n, or None."""
    for base in (2, 3, 5):
        factor, killed_both = _pm1_try(n, base)
        if factor is not None:
            return factor
        if not killed_both:
            return None
        # Both prime factors have smooth p-1 but this base's orders were
        # killed together and could not be separated; another base
        # usually separates them.  This rerun only happens in that case.
    return None


def _pm1_try(n, base):
    """One p-1 run; (factor, whether gcd hit n unrecoverably)."""
    a = base
    all_factors = []
    for ratio, factors, bound in _pm1_stages():
        if bound > 1200 and n.bit_length() < 56:
            break  # rho is cheaper than the last stage at this size
        all_factors.extend(factors)
        a = pow(a, ratio, n)
        g = gcd(a - 1, n)
        if 1 < g < n:
            return g, False
        if g == n:
            factor = _pm1_recover(n, base, all_factors)
            return factor, factor is None
    return None, False


def _pm1_recover(n, base, factors):
    """Both prime factors were killed by one p-1 exponent.  Replay from
    the base, applying the exponent's prime-power multipliers one at a
    time, largest prime first: an intermediate exponent is often a
    multiple of one factor's order but not the other's, and then the
    gcd separates them."""
    a = base
    for p, q in sorted(factors, reverse=True):
        b = pow(a, q, n)
        g = gcd(b - 1, n)
        if 1 < g < n:
            return g
        if g == n:
            while q > 1:
                a = pow(a, p, n)
                q //= p
                g = gcd(a - 1, n)
                if 1 < g < n:
                    return g
                if g == n:
                    return None
            return None
        a = b
    return None


def split_all(ms):
    """A proper factor of each odd composite in ms (no factor < 1000)."""
    results, state = batch_rho(ms, None, _RHO_FIRST_BUDGET)
    if len(results) < len(ms):
        for i, m in enumerate(ms):
            if i not in results:
                d = pollard_pm1(m)
                if d is not None:
                    results[i] = d
        if len(results) < len(ms):
            state = [
                [[i for i in group[0] if i not in results]] + group[1:]
                for group in state
            ]
            more, _ = batch_rho(ms, state, None)
            results.update(more)
    return [results[i] for i in range(len(ms))]


def factor_all(xs):
    """Prime factors of each x in xs: a list of non-decreasing lists,
    each factor repeated as often as it divides its number."""
    outs = [[] for _ in xs]
    queue = []  # (index into xs, part still to classify)
    for idx, x in enumerate(xs):
        rem = x
        g = gcd(rem, PRIMORIAL)
        if g > 1:
            # g is the product of the distinct prime factors of x below
            # 1000; walk it to learn which ones they are.
            gg = g
            for p in PRIMES:
                if p * p > gg:
                    break
                if gg % p == 0:
                    gg //= p
                    while rem % p == 0:
                        outs[idx].append(p)
                        rem //= p
                    if gg == 1:
                        break
            if gg > 1:  # one last prime factor below 1000
                while rem % gg == 0:
                    outs[idx].append(gg)
                    rem //= gg
        if rem > 1:
            queue.append((idx, rem))
    while queue:
        pending = []
        while queue:
            idx, m = queue.pop()
            if m == 1:
                continue
            # m has no prime factor below 1000 (nor does any part split
            # from it), so below 1000**2 it is prime outright.
            if m < 1000000:
                outs[idx].append(m)
                continue
            root = isqrt(m)
            if root * root == m:
                queue.append((idx, root))
                queue.append((idx, root))
                continue
            root = round(m ** (1.0 / 3.0))
            if root * root * root == m:
                queue.append((idx, root))
                queue.append((idx, root))
                queue.append((idx, root))
                continue
            if is_prime(m):
                outs[idx].append(m)
                continue
            pending.append((idx, m))
        if not pending:
            break
        factors = split_all([m for _, m in pending])
        for (idx, m), d in zip(pending, factors):
            queue.append((idx, d))
            queue.append((idx, m // d))
    for out in outs:
        out.sort()
    return outs


def factor(x):
    """All prime factors of x, non-decreasing, with multiplicity."""
    return factor_all([x])[0]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    xs = [int(token) for token in data[1:1 + count]]
    unique = list(dict.fromkeys(xs))
    lines_by_x = {
        x: " ".join(map(str, factors))
        for x, factors in zip(unique, factor_all(unique))
    }
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines_by_x[x] for x in xs))
        fh.write("\n")


if __name__ == "__main__":
    main()

import os
from math import gcd, isqrt

# Deterministic Miller-Rabin base sets, tiered by size.  The last set
# decides every n < 2^64; the smaller tiers use the well-known published
# thresholds for their base sets, so small inputs skip most powmods.
_MR_TIERS = (
    (2047, (2,)),
    (1373653, (2, 3)),
    (9080191, (31, 73)),
    (25326001, (2, 3, 5)),
    (3215031751, (2, 3, 5, 7)),
    (4759123141, (2, 7, 61)),
    (1152302898747, (2, 3, 5, 7, 11)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
    (18446744073709551616, (2, 325, 9375, 28178, 450775, 9780504, 1795265022)),
)


def _small_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = 0
    sieve[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


_SMALL = _small_primes(1000)
_SMALL_SET = frozenset(_SMALL)


def is_prime(n):
    if n < 2:
        return False
    if n in _SMALL_SET:
        return True
    if n % 2 == 0 or n % 3 == 0 or n % 5 == 0 or n % 7 == 0:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for limit, bases in _MR_TIERS:
        if n < limit:
            break
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho(n):
    # Brent's cycle search with batched gcd.  The polynomial constant
    # walks 1, 2, 3, ... so a cycle that closes without a factor for
    # one constant is retried with the next; the walk is fully
    # deterministic, hence two runs write identical bytes.
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    _gcd = gcd
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        m = 128
        ys = y
        x = y
        while g == 1 and r <= 1 << 22:
            x = y
            i = r
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                prod = 1
                take = r - k
                if take > m:
                    take = m
                while take:
                    y = (y * y + c) % n
                    diff = x - y
                    if diff < 0:
                        diff = -diff
                    prod = (prod * diff) % n
                    take -= 1
                g = _gcd(prod, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                diff = x - ys
                if diff < 0:
                    diff = -diff
                g = _gcd(diff, n)
        if 1 < g < n:
            return g
        c += 1


_FCACHE = {}


def _merge(out, part):
    for p, e in part.items():
        out[p] = out.get(p, 0) + e


def _factor_into(n, out):
    # n is coprime to every small prime (trial division already ran),
    # so each piece only needs the square shortcut, a primality test,
    # or one rho split.  Results are cached per value: repeated inputs
    # and repeated subproblems factor only once.
    if n == 1:
        return
    cached = _FCACHE.get(n)
    if cached is not None:
        _merge(out, cached)
        return
    root = isqrt(n)
    if root * root == n:
        inner = {}
        _factor_into(root, inner)
        doubled = {p: e * 2 for p, e in inner.items()}
        _FCACHE[n] = doubled
        _merge(out, doubled)
        return
    if is_prime(n):
        prime_part = {n: 1}
        _FCACHE[n] = prime_part
        _merge(out, prime_part)
        return
    d = _rho(n)
    part = {}
    _factor_into(d, part)
    _factor_into(n // d, part)
    _FCACHE[n] = part
    _merge(out, part)


def sigma(n):
    factors = {}
    rest = n
    exhausted = False
    for p in _SMALL:
        if p * p > rest:
            exhausted = True
            break
        while rest % p == 0:
            factors[p] = factors.get(p, 0) + 1
            rest //= p
        if rest == 1:
            break
    if rest > 1:
        if exhausted:
            # Trial division passed sqrt(rest): rest is prime.
            factors[rest] = factors.get(rest, 0) + 1
        else:
            _factor_into(rest, factors)
    total = 1
    for p, e in factors.items():
        term = 1
        run = 1
        for _ in range(e):
            run *= p
            term += run
        total *= term
    return total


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
    numbers = [int(tok) for tok in data[1:]]
    cache = {}
    lines = []
    for value in numbers:
        got = cache.get(value)
        if got is None:
            got = sigma(value)
            cache[value] = got
        lines.append(str(got))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")


if __name__ == "__main__":
    main()

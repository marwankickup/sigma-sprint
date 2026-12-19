import os
from math import gcd, isqrt

# Primes below 1000, grouped into chunks whose product stays below 2**128
# so one gcd per chunk tells whether any prime of the chunk divides n.
_PRIMES = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293,
    307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383,
    389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569,
    571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647,
    653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
    751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839,
    853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941,
    947, 953, 967, 971, 977, 983, 991, 997,
)

_CHUNKS = []
_prod = 1
_group = []
for _q in _PRIMES:
    if _prod * _q >= (1 << 128):
        _CHUNKS.append((_prod, tuple(_group)))
        _prod = _q
        _group = [_q]
    else:
        _prod *= _q
        _group.append(_q)
_CHUNKS.append((_prod, tuple(_group)))
del _prod, _group, _q


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64 (tiered base sets)."""
    if n < 2:
        return False
    if n & 1 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _fermat(n, cap):
    """Fermat factor search for two close factors; 0 when not found."""
    a = isqrt(n) + 1
    b2 = a * a - n
    for _ in range(cap):
        # squares mod 64 are 0, 1, 4, 9, 16, 17, 25, 33, 36, 41, 49, 57
        if (144680414395695635 >> (b2 & 63)) & 1:
            b = isqrt(b2)
            if b * b == b2:
                d = a - b
                if d > 1:
                    return d
                return 0
        b2 += 2 * a + 1
        a += 1
    return 0


def _brent(n, c, gcd=gcd):
    """One Brent Pollard-rho run, polynomial x*x + c from y = 2.

    Single pass: the tortoise x teleports to the hare y at powers of two
    and every hare step is compared against x through a batched product
    of differences, with a gcd every 128 steps (and at each teleport).
    The inner loop is unrolled by 8 and reduces the product mod n every
    4 steps, which measured fastest on hard semiprimes.
    """
    y = 2
    x = y
    r = 1
    w = 0
    g = 1
    m = 128
    ys = y
    while g == 1:
        ys = y
        lim = r - w
        if lim > m:
            lim = m
        q = 1
        full = lim & ~7
        for _ in range(0, full, 8):
            y = (y * y + c) % n
            q *= x - y
            y = (y * y + c) % n
            q *= x - y
            y = (y * y + c) % n
            q *= x - y
            y = (y * y + c) % n
            q = q * (x - y) % n
            y = (y * y + c) % n
            q *= x - y
            y = (y * y + c) % n
            q *= x - y
            y = (y * y + c) % n
            q *= x - y
            y = (y * y + c) % n
            q = q * (x - y) % n
        for _ in range(lim - full):
            y = (y * y + c) % n
            q = q * (x - y) % n
        g = gcd(q, n)
        w += lim
        if w == r:
            x = y
            r <<= 1
            w = 0
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
    return g


def _rho(n):
    """A nontrivial factor of composite n (no prime factor <= 997)."""
    if n.bit_length() > 50:
        # 256 Fermat steps catch factor pairs differing by up to about
        # 2 million near 2**31 (the close-prime cases), at a waste of
        # only a few ms per batch when the factors are not close.
        d = _fermat(n, 256)
        if d:
            return d
    c = 1
    while True:
        d = _brent(n, c)
        if 1 < d < n:
            return d
        c += 1


def _factor(m, fac):
    """Add the prime factorization of m (m > 1) into dict fac."""
    r = isqrt(m)
    if r * r == m:
        sub = {}
        _factor(r, sub)
        for p, e in sub.items():
            fac[p] = fac.get(p, 0) + 2 * e
        return
    # Perfect cubes (p**3 for p up to 2**20) would cost rho about
    # sqrt(p) steps; a float-seeded cube root, verified exactly, is
    # far cheaper. The verification makes the float seed safe.
    c = int(round(m ** (1.0 / 3.0)))
    while (c + 1) * (c + 1) * (c + 1) <= m:
        c += 1
    while c * c * c > m:
        c -= 1
    if c > 1 and c * c * c == m:
        sub = {}
        _factor(c, sub)
        for p, e in sub.items():
            fac[p] = fac.get(p, 0) + 3 * e
        return
    if _is_prime(m):
        fac[m] = fac.get(m, 0) + 1
        return
    d = _rho(m)
    _factor(d, fac)
    _factor(m // d, fac)


def _sigma(n):
    """Sum of all positive divisors of n (2 <= n < 2**62)."""
    result = 1
    if n & 1 == 0:
        e = (n & -n).bit_length() - 1
        n >>= e
        result = (1 << (e + 1)) - 1
        if n == 1:
            return result
    for prod, primes in _CHUNKS:
        p0 = primes[0]
        if p0 * p0 > n:
            return result * (n + 1)
        g = gcd(n, prod)
        if g > 1:
            for p in primes:
                if g % p == 0:
                    e = 1
                    n //= p
                    while n % p == 0:
                        n //= p
                        e += 1
                    result *= (pow(p, e + 1) - 1) // (p - 1)
                    if n == 1:
                        return result
    fac = {}
    _factor(n, fac)
    for p, e in fac.items():
        if e == 1:
            result *= p + 1
        else:
            result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_name = None
    for name in os.listdir(indir):
        if name.endswith(".in"):
            in_name = name
            break
    with open(os.path.join(indir, in_name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    out = []
    append = out.append
    for tok in data[1:1 + count]:
        x = int(tok)
        s = cache.get(x)
        if s is None:
            s = _sigma(x)
            cache[x] = s
        append(str(s))
    out_path = os.path.join(outdir, in_name[:-3] + ".out")
    with open(out_path, "w") as fh:
        fh.write("\n".join(out) + "\n")


main()

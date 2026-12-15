import os
import sys
import time
from math import gcd, isqrt

_START = time.monotonic()
_SOFT_DEADLINE = _START + 0.55


def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            step = i
            start = i * i
            bs[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(limit + 1) if bs[i]]


_SMALL_PRIMES = _sieve(1000)

# Chunk primorials (each < 2**64) with their prime lists, for batch small-factor stripping.
_CHUNKS = []
_prod = 1
_group = []
for _p in _SMALL_PRIMES:
    if _prod > (1 << 62) // _p:
        _CHUNKS.append((_prod, _group))
        _prod = 1
        _group = []
    _prod *= _p
    _group.append(_p)
if _group:
    _CHUNKS.append((_prod, _group))

# Deterministic Miller-Rabin base sets (proven ranges).
_BASES_TINY = (2,)
_BASES_1 = (2, 3)
_BASES_2 = (31, 73)
_BASES_3 = (2, 7, 61)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    if n < 1009 * 1009:
        # Caller guarantees n is coprime to every prime <= 1000 (or n itself is small);
        # handle small n directly here for safety.
        if n < 1009:
            return n in _SMALL_PRIME_SET
        return True
    if n < 2047:
        bases = _BASES_TINY
    elif n < 1373653:
        bases = _BASES_1
    elif n < 9080191:
        bases = _BASES_2
    elif n < 4759123141:
        bases = _BASES_3
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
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


_SMALL_PRIME_SET = frozenset(_SMALL_PRIMES)


def _fermat_probe(n, tries):
    a = isqrt(n)
    if a * a == n:
        return a
    for _ in range(tries):
        a += 1
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            return a - b
    return None


def _brent(n):
    """Pollard-Brent rho. Deterministic restart sequence over c = 1, 2, 3, ...

    Returns a nontrivial factor of composite n.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    batch = 128
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        steps = 0
        restart = False
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            steps += r
            k = 0
            while k < r:
                ys = y
                lim = batch if batch < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                steps += lim
                g = gcd(q, n)
                if g != 1:
                    break
                k += batch
            r <<= 1
            # Tail guard: an unlucky polynomial can crawl; restart with a new c.
            # Also widen the batch once the soft deadline passes so gcds get rarer.
            if steps > 400000:
                restart = True
                break
            if (r & 0xFFFF) == 0 and time.monotonic() > _SOFT_DEADLINE:
                batch = 1024
                if steps > 120000:
                    restart = True
                    break
        if restart:
            c += 1
            if c == n - 2:
                c += 1
            continue
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                if c == n - 2:
                    c += 1
                continue
        return g


_PM1_E = None


def _pm1_factor(n):
    """Pollard p-1 stage 1 with checkpoints at B=1000 then B=10000.

    Returns a nontrivial factor or None. The exponent products are built
    lazily so prime-heavy inputs never pay for them.
    """
    global _PM1_E
    if _PM1_E is None:
        def build(bound):
            e = 1
            for p in _sieve(bound):
                pe = p
                while pe * p <= bound:
                    pe *= p
                e *= pe
            return e

        e1 = build(1000)
        e2 = build(10000)
        _PM1_E = (e1, e2 // e1)
    e1, e_ratio = _PM1_E
    a = pow(2, e1, n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        return None
    a = pow(a, e_ratio, n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    return None


_REST_CACHE = {}


def _factor_rest(n, out):
    """Append prime factors of n (coprime to all primes <= 1000) to out, unsorted."""
    if n == 1:
        return
    hit = _REST_CACHE.get(n)
    if hit is not None:
        out.extend(hit)
        return
    start = len(out)
    if is_prime(n):
        out.append(n)
    else:
        r = isqrt(n)
        if r * r == n:
            sub = []
            _factor_rest(r, sub)
            out.extend(sub)
            out.extend(sub)
        else:
            # Cube check (cheap float seed, exact verification).
            cr = round(n ** (1.0 / 3.0))
            cube_root = None
            for cand in (cr - 1, cr, cr + 1):
                if cand > 1 and cand * cand * cand == n:
                    cube_root = cand
                    break
            if cube_root is not None:
                sub = []
                _factor_rest(cube_root, sub)
                out.extend(sub)
                out.extend(sub)
                out.extend(sub)
            else:
                d = _fermat_probe(n, 64)
                if d is None or d <= 1 or d >= n:
                    d = _pm1_factor(n) if n > (1 << 42) else None
                if d is None:
                    d = _brent(n)
                _factor_rest(d, out)
                _factor_rest(n // d, out)
    _REST_CACHE[n] = tuple(out[start:])


_CACHE = {}


def factorize(n):
    hit = _CACHE.get(n)
    if hit is not None:
        return hit
    orig = n
    small = []
    for chunk, primes in _CHUNKS:
        if n == 1:
            break
        if gcd(chunk, n) == 1:
            continue
        for p in primes:
            while n % p == 0:
                small.append(p)
                n //= p
            if n == 1:
                break
    rest = []
    if n > 1:
        _factor_rest(n, rest)
        rest.sort()
    result = tuple(small + rest)
    _CACHE[orig] = result
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
        name = None
    nums = data.split()
    if not nums:
        return
    count = int(nums[0])
    lines = []
    for tok in nums[1:1 + count]:
        x = int(tok)
        lines.append(" ".join(map(str, factorize(x))))
    text = "\n".join(lines) + "\n"
    if name is not None:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()

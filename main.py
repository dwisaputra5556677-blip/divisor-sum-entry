import os
from math import gcd, isqrt

# Small primes for cheap trial division.
def _primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]

SMALL = _primes()
# Deterministic Miller-Rabin bases for n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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

def pollard(n):
    """Brent's variant of Pollard's rho; n composite, odd, no small factors."""
    if n % 2 == 0:
        return 2
    r = isqrt(n)
    if r * r == n:
        return r
    seed = 1
    while True:
        y = (seed * 2654435761) % n
        c = seed
        m = 128
        g = 1
        q = 1
        r = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        seed += 1

_cache = {}

def factor(n, out):
    if n == 1:
        return
    hit = _cache.get(n)
    if hit is not None:
        out.extend(hit)
        return
    if is_prime(n):
        _cache[n] = (n,)
        out.append(n)
        return
    d = pollard(n)
    before = len(out)
    factor(d, out)
    factor(n // d, out)
    _cache[n] = tuple(out[before:])

def divisor_sum(n):
    facs = []
    x = n
    for p in SMALL:
        if p * p > x:
            break
        while x % p == 0:
            facs.append(p)
            x //= p
        if x == 1:
            break
    if x > 1:
        factor(x, facs)
    facs.sort()
    total = 1
    i = 0
    while i < len(facs):
        j = i
        term = 1
        power = 1
        while j < len(facs) and facs[j] == facs[i]:
            power *= facs[i]
            term += power
            j += 1
        total *= term
        i = j
    return total

def validate(nums):
    """Check the brief's gates: 1..128 values, each in [2, 2**62 - 1]."""
    if not nums:
        return []
    n = nums[0]
    vals = nums[1 : 1 + n]
    assert 1 <= n <= 128 and len(vals) == n
    assert all(2 <= v <= 4611686018427387903 for v in vals)
    return vals

def solve(data):
    vals = validate(list(map(int, data.split())))
    if not vals:
        return ""
    return "\n".join(str(divisor_sum(v)) for v in vals) + "\n"

def main():
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            result = solve(fh.read())
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(result)
    else:
        import sys
        sys.stdout.write(solve(sys.stdin.buffer.read()))

if __name__ == "__main__":
    main()

"""Sum of divisors sigma(X) for up to 128 integers X below 2**62.

Strategy, tuned for CPU time in pure Python:
  * strip prime factors below 1000 with a few gcd calls against chunked
    primorial products instead of a Python trial-division loop;
  * take perfect squares and cubes apart with integer roots, so prime
    powers never reach the rho search;
  * decide primality with the seven Miller-Rabin bases that are exact
    for every integer below 2**64;
  * factor the remaining hard composites six at a time with one
    Pollard-Brent walk modulo their product (a CRT packing: one big
    multiplication advances four rho sequences at once), falling back
    to a plain Brent walk whenever a packed walk cannot split a number.
"""

import os
import sys
from math import gcd, isqrt


def _small_prime_chunks():
    """Primes below 1000 grouped so each group's product stays small."""
    limit = 1000
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    chunks = []
    product = 1
    group = []
    for p in range(2, limit):
        if not sieve[p]:
            continue
        if product.bit_length() > 384 and group:
            chunks.append((product, group))
            product = 1
            group = []
        product *= p
        group.append(p)
    if group:
        chunks.append((product, group))
    return chunks


_CHUNKS = _small_prime_chunks()
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64 (n odd, no factor < 1000)."""
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n, c, y):
    """One Pollard-Brent attempt; a proper factor, or None if it collapsed."""
    g = 1
    r = 1
    q = 1
    x = y
    ys = y
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            block = 128 if r - k > 128 else r - k
            for _ in range(block):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += block
        r *= 2
        if r > 1 << 21:
            return None
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g == n:
            return None
    return g


def _split_one(n):
    """A proper factor of composite n, retrying with fresh constants."""
    c = 1
    while True:
        d = _brent(n, c, 2 + c)
        if d is not None and 1 < d < n:
            return d
        c += 1


def _split_packed(group):
    """Proper factors for a list of composites, one packed rho walk.

    The walk runs modulo the product of the group, so each step moves
    every member's sequence at once.  Returns a list parallel to group;
    entries are None where the packed walk failed to split that member
    (the caller then splits it on its own).
    """
    found = [None] * len(group)
    active = list(range(len(group)))
    modulus = 1
    for i in active:
        modulus *= group[i]
    c = 1234567
    y = 2
    r = 1
    q = 1
    x = y
    while active:
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        while k < r and active:
            block = 128 if r - k > 128 else r - k
            for _ in range(block):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            k += block
            g = gcd(q, modulus)
            if g > 1:
                q = 1
                still = []
                for i in active:
                    gi = gcd(g, group[i])
                    if gi == 1:
                        still.append(i)
                    elif gi < group[i]:
                        found[i] = gi
                if len(still) < len(active):
                    active = still
                    if not active:
                        break
                    modulus = 1
                    for i in active:
                        modulus *= group[i]
                    y %= modulus
                    x %= modulus
        r *= 2
        if r > 1 << 21:
            break
    return found


def _cube_root(n):
    """Exact cube root of n, or None when n is not a perfect cube."""
    r = round(n ** (1.0 / 3.0))
    while (r + 1) ** 3 <= n:
        r += 1
    while r ** 3 > n:
        r -= 1
    return r if r ** 3 == n else None


def _sigma_all(values):
    """sigma(x) for each x in values (values are distinct, >= 2)."""
    factors = []
    pending = []
    for index, value in enumerate(values):
        n = value
        own = []
        for product, primes in _CHUNKS:
            if n == 1:
                break
            if gcd(n, product) > 1:
                for p in primes:
                    while n % p == 0:
                        own.append(p)
                        n //= p
        factors.append(own)
        if n > 1:
            pending.append((index, n))

    while pending:
        hard = []
        nxt = []
        for index, m in pending:
            root = isqrt(m)
            if root * root == m:
                nxt.append((index, root))
                nxt.append((index, root))
                continue
            cube = _cube_root(m)
            if cube is not None:
                nxt.append((index, cube))
                nxt.append((index, cube))
                nxt.append((index, cube))
                continue
            if _is_prime(m):
                factors[index].append(m)
                continue
            hard.append((index, m))
        if hard:
            # Largest first, so packed groups hold similar difficulty.
            hard.sort(key=lambda item: item[1], reverse=True)
            for start in range(0, len(hard), 6):
                group = hard[start : start + 6]
                if len(group) == 1:
                    index, m = group[0]
                    d = _split_one(m)
                    nxt.append((index, d))
                    nxt.append((index, m // d))
                    continue
                splits = _split_packed([m for _, m in group])
                for (index, m), d in zip(group, splits):
                    if d is None:
                        d = _split_one(m)
                    nxt.append((index, d))
                    nxt.append((index, m // d))
        pending = nxt

    answers = []
    for own in factors:
        own.sort()
        total = 1
        i = 0
        while i < len(own):
            j = i
            while j < len(own) and own[j] == own[i]:
                j += 1
            p = own[i]
            total *= (p ** (j - i + 1) - 1) // (p - 1)
            i = j
        answers.append(total)
    return answers


def _solve(data):
    numbers = data.split()
    if not numbers:
        return b""
    count = int(numbers[0])
    values = [int(token) for token in numbers[1 : 1 + count]]
    unique = list(dict.fromkeys(values))
    solved = dict(zip(unique, _sigma_all(unique)))
    lines = [str(solved[value]) for value in values]
    return ("\n".join(lines) + "\n").encode()


def main():
    try:
        names = sorted(name for name in os.listdir("/input") if name.endswith(".in"))
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as handle:
            data = handle.read()
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join("/output", out_name), "wb") as handle:
            handle.write(_solve(data))
    else:
        sys.stdout.buffer.write(_solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()

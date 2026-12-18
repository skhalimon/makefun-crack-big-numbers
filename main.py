import os
import sys
from math import gcd, isqrt

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
          61, 67, 71, 73, 79, 83, 89, 97)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p


def is_prime(n):
    # Caller strips small factors first, so no base shares a factor with n.
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def _rho_one(n, c):
    """Brent's Pollard rho on a single composite n; nontrivial factor."""
    y = 2
    r = 1
    q = 1
    g = 1
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = 128 if r - k > 128 else r - k
            for _ in range(lim):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += 128
        r <<= 1
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
    return g


def _batch_rho(items, push):
    """Factor every residual in items [[m, factors], ...] (m composite,
    no small factors). One Brent sequence modulo the product of all
    residuals advances the search for every number at once (CRT), so a
    batch of hard semiprimes costs little more than one of them.
    push(m, factors) re-queues a subproblem."""
    c = 1
    y = 2
    while items:
        mod = 1
        for m, _ in items:
            mod *= m
        y %= mod
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % mod
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 64 if r - k > 64 else r - k
                for _ in range(lim):
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
                g = gcd(q, mod)
                k += 64
            r <<= 1
            if r > 1 << 23:  # pathological polynomial; restart fresh
                break
        if g == 1:
            c += 1
            y = 2
            continue
        remaining = []
        for m, factors in items:
            d = gcd(g, m)
            if d == 1:
                remaining.append([m, factors])
                continue
            if d == m:
                # Both factors collided in one batch (or q hit 0 mod m):
                # replay the last block modulo m alone.
                d = 1
                xm = x % m
                ym = ys % m
                for _ in range(64):
                    ym = (ym * ym + c) % m
                    d = gcd(xm - ym, m)
                    if 1 < d < m:
                        break
                if not 1 < d < m:
                    d = _rho_one(m, c + 1)
                    if d == m:
                        d = _rho_one(m, c + 2)
            push(d, factors)
            push(m // d, factors)
        items = remaining


def factor_batch(numbers):
    """Factor every number in the list; returns a list of sorted factor
    lists. Hard residuals from all numbers share one batch rho search."""
    results = [[] for _ in numbers]
    hard = []

    def push(m, fac):
        stack.append((m, fac))

    stack = [(n, results[i]) for i, n in enumerate(numbers)]
    while stack or hard:
        while stack:
            m, fac = stack.pop()
            if m == 1:
                continue
            g = gcd(m, _PRIMORIAL)
            if g > 1:
                for p in _SMALL:
                    if g % p == 0:
                        while m % p == 0:
                            fac.append(p)
                            m //= p
                        if m == 1:
                            break
                if m == 1:
                    continue
            if is_prime(m):
                fac.append(m)
                continue
            root = isqrt(m)
            if root * root == m:
                stack.append((root, fac))
                stack.append((root, fac))
                continue
            hard.append([m, fac])
        if hard:
            items, hard = hard, []
            # Batch four residuals at a time (largest first): wider batches
            # make the product modulus, and every multiply, too heavy.
            items.sort(key=lambda it: -it[0].bit_length())
            for i in range(0, len(items), 4):
                _batch_rho(items[i:i + 4], push)
    for fac in results:
        fac.sort()
    return results


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    wanted = nums[1:1 + count]
    unique = list(dict.fromkeys(wanted))
    factored = factor_batch(unique)
    cache = {n: " ".join(map(str, fac)) for n, fac in zip(unique, factored)}
    return "\n".join(cache[n] for n in wanted) + "\n"


def main():
    in_dir = "/input"
    name = None
    if os.path.isdir(in_dir):
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()

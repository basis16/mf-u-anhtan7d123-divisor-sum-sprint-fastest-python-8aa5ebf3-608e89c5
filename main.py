"""Divisor-sum sprint entry.

For each X (2 <= X < 2**62) print sigma(X), the sum of all positive
divisors of X.  The factorisation pipeline is:

* strip prime factors <= 1000 with one gcd against their primorial
  (the gcd tells us exactly which small primes occur, so the trial
  loop only walks until the last of them is found);
* perfect squares via isqrt, perfect cubes / fifth powers via a
  rounded float root verified exactly;
* primality by Baillie-PSW (strong Miller-Rabin base 2 plus a strong
  Lucas test with Selfridge parameters), which has no counterexample
  below 2**64;
* remaining composites by Pollard's rho with Brent's cycle search,
  packed: up to six numbers at once share one walk modulo the product
  of the numbers.  The walk reduced modulo each number is exactly
  that number's own rho walk, and a batched gcd of the accumulated
  differences against the product reveals a factor of whichever
  number collided.  Finished numbers are divided out of the modulus,
  so the packed walk cheapens as the group empties.  A number whose
  packed batch collides modulo both of its factors at once falls
  back to an individual Brent walk with backtracking, then to other
  polynomial constants.
"""

from math import gcd, isqrt, prod
from os import environ, listdir

PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
    211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277,
    281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
    367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433,
    439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
    521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677,
    683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769,
    773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859,
    863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953,
    967, 971, 977, 983, 991, 997,
)
PRIMORIAL = prod(PRIMES)


def jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a & 1 == 0:
            a >>= 1
            if n & 7 in (3, 5):
                r = -r
        a, n = n, a
        if a & 3 == 3 and n & 3 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def is_prime(n):
    """Baillie-PSW for odd n > 1000 with no prime factor <= 1000."""
    # Strong Miller-Rabin, base 2.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    # Strong Lucas test, Selfridge parameters (P = 1).
    D = 5
    while True:
        j = jacobi(D, n)
        if j == -1:
            break
        if j == 0:
            return False
        D = -(D + 2) if D > 0 else -(D - 2)
    Q = (1 - D) // 4
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    U = 1
    V = 1
    Qk = Q % n
    for bit in bin(d)[3:]:
        U = U * V % n
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if bit == "1":
            t = U + V
            V = D * U + V
            U = t
            if U & 1:
                U += n
            if V & 1:
                V += n
            U //= 2
            V //= 2
            Qk = Qk * Q % n
    if U % n == 0 or V % n == 0:
        return True
    for _ in range(s - 1):
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if V == 0:
            return True
    return False


def brent_one(n, c):
    """One Brent rho walk; a proper factor of n, or None if this
    polynomial's cycle closes without revealing one."""
    y = 2
    r = 1
    g = 1
    ys = 2
    x = 2
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = r - k
            if lim > 128:
                lim = 128
            q = 1
            for _ in range(lim):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += lim
        r *= 2
        if r > 1 << 21:
            return None
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
    return g if g < n else None


def packed_factors(ns):
    """A proper factor for each n in ns (2..6 composite values),
    via one shared Brent walk modulo prod(ns).  Values whose batch
    collides modulo the whole number get an individual walk."""
    out = {}
    rem = list(ns)
    M = prod(rem)
    c = 1
    Y = 2
    r = 1
    while rem:
        X = Y
        for _ in range(r):
            Y = (Y * Y + c) % M
        k = 0
        while k < r and rem:
            lim = r - k
            if lim > 128:
                lim = 128
            q = 1
            for _ in range(lim):
                Y = (Y * Y + c) % M
                q = q * (X - Y) % M
            g = gcd(q, M)
            if g > 1:
                still = []
                for n in rem:
                    gi = gcd(g, n)
                    if gi == 1:
                        still.append(n)
                    elif gi < n:
                        out[n] = gi
                    else:
                        out[n] = None
                if len(still) < len(rem):
                    rem = still
                    if not rem:
                        break
                    M = prod(rem)
                    Y %= M
                    X %= M
            k += lim
        r *= 2
        if r > 1 << 21:
            for n in rem:
                out[n] = None
            break
    for n, f in out.items():
        if f is None:
            for c in (1, 2, 3, 5, 7, 11, 13):
                f = brent_one(n, c)
                if f is not None:
                    break
            out[n] = f
    return out


def solve(xs):
    # Per distinct X: factor dict, plus a work stack of remainders
    # (owner index, value, exponent multiplier) still to classify.
    owners = []
    index = {}
    stack = []
    for x in xs:
        if x in index:
            continue
        index[x] = len(owners)
        factors = {}
        owners.append(factors)
        m = x
        g = gcd(m, PRIMORIAL)
        if g > 1:
            for p in PRIMES:
                if g % p == 0:
                    if p == 2:
                        e = (m & -m).bit_length() - 1
                        m >>= e
                    else:
                        e = 0
                        while m % p == 0:
                            m //= p
                            e += 1
                    factors[p] = e
                    g //= p
                    if g == 1:
                        break
        if m > 1:
            stack.append((len(owners) - 1, m, 1))

    prime_cache = {}
    composites = []  # (owner, value, multiplier) needing rho
    while True:
        while stack:
            owner, m, mult = stack.pop()
            if m == 1:
                continue
            r = isqrt(m)
            if r * r == m:
                stack.append((owner, r, mult * 2))
                continue
            prime = prime_cache.get(m)
            if prime is None:
                prime = is_prime(m)
                prime_cache[m] = prime
            if prime:
                f = owners[owner]
                f[m] = f.get(m, 0) + mult
            else:
                composites.append((owner, m, mult))
        if not composites:
            break
        # Perfect odd powers first: cheaper than rho for p**3 / p**5.
        rho = {}
        for owner, m, mult in composites:
            r = round(m ** (1 / 3))
            if r * r * r == m:
                stack.append((owner, r, mult * 3))
                continue
            r = round(m ** 0.2)
            if r ** 5 == m:
                stack.append((owner, r, mult * 5))
                continue
            rho.setdefault(m, []).append((owner, mult))
        composites = []
        if not rho:
            continue
        # Largest first, so numbers of similar difficulty pack together.
        values = sorted(rho, reverse=True)
        for i in range(0, len(values), 6):
            group = values[i:i + 6]
            if len(group) == 1:
                n = group[0]
                f = None
                for c in (1, 2, 3, 5, 7, 11, 13):
                    f = brent_one(n, c)
                    if f is not None:
                        break
                found = {n: f}
            else:
                found = packed_factors(group)
            for n in group:
                f = found[n]
                for owner, mult in rho[n]:
                    stack.append((owner, f, mult))
                    stack.append((owner, n // f, mult))

    answers = {}
    for x, i in index.items():
        ans = 1
        for p, e in owners[i].items():
            if e == 1:
                ans *= p + 1
            else:
                ans *= (pow(p, e + 1) - 1) // (p - 1)
        answers[x] = ans
    return [answers[x] for x in xs]


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()
    n = int(data[0])
    xs = [int(tok) for tok in data[1:1 + n]]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(out_dir + "/" + out_name, "w") as fh:
        fh.write("\n".join(map(str, solve(xs))) + "\n")


if __name__ == "__main__":
    main()

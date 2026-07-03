import argparse
import math
import random
import time

from small_primes import small_primes

try:
    from gmpy2 import powmod as _powmod  # type: ignore[no-redef]
    from gmpy2 import is_prime as _gmpy2_is_prime  # type: ignore[no-redef]
except ImportError:
    _powmod = pow


def main():
    parser = argparse.ArgumentParser(prog="prime-gen", usage="Generates prime numbers")
    parser.add_argument(
        "--method",
        "-m",
        nargs=1,
        choices=[
            "millers-test",
            "mt",
            "basic",
            "miller-rabin",
            "mr",
            "baillie-psw",
            "bpsw",
            "ballie-psw-others",
            "bpsw-o",
        ],
        required=True,
        dest="method",
        type=str,
    )
    parser.add_argument(
        "--rounds",
        "-r",
        help="Number of witness rounds for Miller-Rabin (default: 20).",
        type=int,
        nargs=1,
        default=[20],
        dest="rounds",
    )
    parser.add_argument(
        "--size",
        "-s",
        help="The size in bytes of the number to be generated.",
        type=int,
        nargs=1,
        required=True,
        dest="byteSize",
    )

    args = parser.parse_args()

    byteSize: int = int(args.byteSize[0])
    method: str = args.method[0]

    opt = ""
    print(f"Generating a {byteSize * 8}-bit prime number using the {method} method.")

    start = time.process_time_ns()
    val = 0
    if method == "basic":
        while True:
            val = genRandomNumber(byteSize)
            if is_prime_basic(val):
                break
    if method == "millers-test" or method == "mt":
        while True:
            val = genRandomNumber(byteSize)
            if is_prime_millers_test(val):
                break
    if method == "miller-rabin" or method == "mr":
        while True:
            val = genRandomNumber(byteSize)
            if is_prime_miller_rabin(val, rounds=args.rounds[0]):
                opt = f"({args.rounds[0]} rounds, ~{(1 - pow(0.25, int(args.rounds[0]))) * 100:.25f}% chance number is prime)"
                break
    if method == "baillie-psw" or method == "bpsw":
        while True:
            val = genRandomNumber(byteSize)
            if is_prime_ballie_psw(val):
                break
    if method == "ballie-psw-prod" or method == "bpsw-p":
        while True:
            val = genRandomNumber(byteSize)
            if is_prime_someone_elses(val):
                break
    print(val)
    duration = math.floor(time.process_time_ns() - start)
    print(f"Took {math.floor(duration / 1_000_000)} ms {opt}")


def gcd(a, b):
    """Euclid's algorithm. The greatest common divisor of (a, b) is the the GCD of (b, a mod b). Keep shrinking until second value reaches zero.

    I.e. (18,12) -> (12,6) -> (6,0) = answer is 6.
    Two numbers are coprime if gcd(a,b) = 1. Meaning they share no prime factors.
    """

    while b != 0:
        a, b = b, a % b
    return a


def eulers_totient(a, b):
    return (a - 1) * (b - 1)


def genRandomNumber(byteSize: int):
    return (
        int.from_bytes(random.randbytes(byteSize), byteorder="big")
        | 1
        | (1 << (byteSize * 8 - 1))
    )


def is_prime_basic(p):
    if p < 2:
        return False
    divisor = 2
    while divisor * divisor <= p:
        if p % divisor == 0:
            return False
        divisor += 1
    return True


def is_prime_millers_test(candidate):
    if candidate < 2:
        return False
    if candidate == 2:
        return True
    if candidate % 2 == 0:
        return False

    # Write candidate - 1 = odd_part * 2^twos, with odd_part odd.
    # e.g. candidate=13: 12 = 3 * 2^2, so odd_part=3, twos=2.
    odd_part = candidate - 1
    twos = 0
    while odd_part % 2 == 0:
        odd_part //= 2
        twos += 1

    # Bach's theorem: under GRH, testing every witness from 2 to 2*(ln n)^2
    # is enough to decide primality deterministically (no randomness needed).
    witness_bound = min(candidate - 1, max(int(2 * math.log(candidate) ** 2), 3))

    for witness in range(2, witness_bound):
        current = pow(witness, odd_part, candidate)
        if current == 1 or current == candidate - 1:
            continue  # witness doesn't show candidate is composite

        for _ in range(twos - 1):
            current = pow(current, 2, candidate)
            if current == candidate - 1:
                break
        else:
            return False  # witness proved candidate is composite

    return True


def is_prime_miller_rabin(candidate, rounds=20):
    if candidate < 2:
        return False
    if candidate == 2:
        return True
    if candidate % 2 == 0:
        return False
    if not is_prime_small_primes_check(candidate):
        return False

    odd_part = candidate - 1
    twos = 0
    while odd_part % 2 == 0:
        odd_part //= 2
        twos += 1

    # random.sample can't handle ranges larger than C ssize_t (~9.2e18).
    # random.randrange works with arbitrary-precision Python ints.
    k = min(rounds, candidate - 3)
    witnesses = set()
    while len(witnesses) < k:
        witnesses.add(random.randrange(2, candidate - 1))

    for witness in witnesses:
        current = _powmod(witness, odd_part, candidate)
        if current == 1 or current == candidate - 1:
            continue

        for _ in range(twos - 1):
            current = _powmod(current, 2, candidate)
            if current == candidate - 1:
                break
        else:
            return False  # witness provded candidate is composite

    return True


def _jacobi(a, n):
    """Compute the Jacobi symbol (a/n). Returns -1, 0, or 1.

    Think of it as a generalisation of asking "is a a perfect square mod n?":
      -1  → a is definitely not a quadratic residue mod n
       0  → gcd(a, n) > 1, they share a factor (n is composite if n > a)
       1  → a might be a quadratic residue mod n
    """
    a = a % n
    result = 1
    while a != 0:
        # Factor out all 2s from a.
        # The rule for (2/n): flip sign when n ≡ ±3 (mod 8), i.e. n%8 in (3, 5).
        while a % 2 == 0:
            a >>= 1
            if n % 8 in (3, 5):
                result = -result
        # Both a and n are now odd. Swap them and apply quadratic reciprocity:
        # swapping flips the sign only when both ≡ 3 (mod 4).
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a = a % n
    # n==1 means we reduced cleanly; n>1 means gcd(original a, n) > 1.
    return result if n == 1 else 0


def _find_D_selfridge(n):
    """Find discriminant D using Selfridge's method.

    Tries D = 5, -7, 9, -11, 13, ... (alternating sign, |D| up by 2 each step)
    until jacobi(D, n) == -1. This D is needed to ensure the Lucas sequence
    behaves differently for primes vs composites.

    Returns D on success, or None if jacobi == 0 (n is definitely composite).
    """
    D_magnitude = 5
    sign = 1
    while True:
        D = sign * D_magnitude
        j = _jacobi(D, n)
        if j == -1:
            return D
        if j == 0:
            # gcd(|D|, n) > 1.
            # If n divides D_magnitude (only possible when n is tiny, e.g. n=5 and D=5),
            # we can't conclude composite — skip this D and try the next one.
            # Otherwise n has a proper factor smaller than itself: definitely composite.
            if D_magnitude % n == 0:
                D_magnitude += 2
                sign = -sign
                continue
            return None
        D_magnitude += 2
        sign = -sign  # alternate: 5, -7, 9, -11, ...


def _lucas_sequence(n, P, Q, D, k):
    """Compute (U_k mod n, V_k mod n, Q^k mod n) via fast doubling in O(log k) steps.

    Lucas sequences are defined by:
        U_0=0, U_1=1,  U_m = P*U_{m-1} - Q*U_{m-2}
        V_0=2, V_1=P,  V_m = P*V_{m-1} - Q*V_{m-2}

    Fast doubling avoids computing every term by jumping in powers of 2:

        Doubling (m → 2m):
            U_{2m} = U_m * V_m
            V_{2m} = V_m^2 - 2*Q^m

        Incrementing (m → m+1):
            U_{m+1} = (P*U_m + V_m) / 2  mod n
            V_{m+1} = (D*U_m + P*V_m) / 2  mod n

    "/ 2 mod n" means multiply by (n+1)//2, the modular inverse of 2 for odd n.
    """
    inv2 = (n + 1) >> 1  # modular inverse of 2, valid because n is always odd here

    U = 1  # U_1
    V = P  # V_1
    Qk = Q  # Q^1 mod n

    # Walk the binary representation of k from the second-highest bit down to bit 0.
    # We start at m=1 (already initialised above) and double+increment our way to m=k.
    for bit_index in range(k.bit_length() - 2, -1, -1):
        # Doubling step: advance from m to 2m.
        U = U * V % n
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n

        # If this bit of k is set, also advance from 2m to 2m+1.
        # Python evaluates the entire right-hand side before assigning, so both
        # expressions use the pre-update values of U and V — that's intentional.
        if (k >> bit_index) & 1:
            U, V = (P * U + V) * inv2 % n, (D * U + P * V) * inv2 % n
            Qk = Qk * Q % n

    return U, V, Qk


def _strong_lucas_check(n, P, Q, D):
    """Strong Lucas probable prime test.

    Mirrors Miller-Rabin's structure but works on n+1 (instead of n-1) and
    uses Lucas sequences (instead of modular exponentiation).

    Write n+1 = odd_part * 2^twos with odd_part odd.
    n is a strong Lucas probable prime if any of the following hold:
        U_{odd_part}         ≡ 0 (mod n)
        V_{odd_part}         ≡ 0 (mod n)
        V_{odd_part * 2^r}   ≡ 0 (mod n)  for any r in 1 .. twos-1
    """
    # Factor n+1 = odd_part * 2^twos  (same loop as the Miller-Rabin n-1 factoring)
    odd_part = n + 1
    twos = 0
    while odd_part % 2 == 0:
        odd_part //= 2
        twos += 1

    U, V, Qk = _lucas_sequence(n, P, Q, D, odd_part)

    if U % n == 0 or V % n == 0:
        return True

    # Square V up through the remaining powers of 2, checking for V ≡ 0 each time.
    for _ in range(twos - 1):
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if V == 0:
            return True

    return False


def is_prime_ballie_psw(candidate):
    if candidate < 2:
        return False
    if candidate == 2 or candidate == 3:
        return True
    if candidate % 2 == 0:
        return False

    # Stage 1: cheap trial division against known small primes.
    if not is_prime_small_primes_check(candidate):
        return False

    # Stage 2: Miller-Rabin with the fixed witness 2.
    # Baillie-PSW always uses exactly witness=2 here, not a random witness.
    odd_part = candidate - 1
    twos = 0
    while odd_part % 2 == 0:
        odd_part //= 2
        twos += 1

    current = _powmod(2, odd_part, candidate)
    if current != 1 and current != candidate - 1:
        # current didn't immediately pass — square it up to twos-1 times looking for candidate-1.
        for _ in range(twos - 1):
            current = _powmod(current, 2, candidate)
            if current == candidate - 1:
                break
        else:
            return False  # witness 2 proved composite

    # Stage 3: Strong Lucas test with Selfridge's parameter selection.
    D = _find_D_selfridge(candidate)
    if D is None:
        return False  # jacobi(D, candidate) == 0 means they share a factor

    # P=1 and Q are derived from D so the discriminant of the sequence is exactly D.
    P = 1
    Q = (1 - D) // 4

    return _strong_lucas_check(candidate, P, Q, D)


def is_prime_someone_elses(candidate):
    return bool(_gmpy2_is_prime(candidate))  # type: ignore


def is_prime_small_primes_check(val):
    for prime in small_primes:
        if val == prime:
            return True  # val is itself one of the known primes
        if val % prime == 0:
            return False
    return True


if __name__ == "__main__":
    main()

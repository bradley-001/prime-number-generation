import argparse
import math
import random
import time


def main():
    parser = argparse.ArgumentParser(prog="prime-gen", usage="Generates prime numbers")
    parser.add_argument(
        "--method",
        "-m",
        nargs=1,
        choices=["miller-rabin", "aks", "basic"],
        required=True,
        dest="method",
        type=str,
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

    print(f"Generating a {byteSize * 8}-bit prime number using the {method} method.")

    start = time.process_time_ns()
    val = 0
    if method == "miller-rabin":
        while True:
            val = genRandomNumber(byteSize)
            if is_prime_miller_rabin(val):
                break
    print(val)
    duration = math.floor(time.process_time_ns() - start)
    print(f"Took {math.floor(duration / 1_000_000)} ms")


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
    return int.from_bytes(random.randbytes(byteSize), byteorder="big")


def is_prime_basic(p):
    if p < 2:
        return False
    divisor = 2
    while divisor * divisor <= p:
        if p % divisor == 0:
            return False
        divisor += 1
    return True


def is_prime_miller_rabin(p):
    if p < 2:
        return False
    if p == 2:
        return True
    if p % 2 == 0:
        return False

    # p - 1 = d * 2^s, with d odd.
    d = p - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1

    # Bach's theorem: under GRH, testing every witness 2..2*(ln p)^2 is
    # enough to decide primality deterministically.
    witness_bound = min(p - 1, max(int(2 * math.log(p) ** 2), 3))

    for a in range(2, witness_bound):
        x = pow(a, d, p)
        if x == 1 or x == p - 1:
            continue  # a is not a witness to compositeness, try the next one

        for _ in range(s - 1):
            x = pow(x, 2, p)
            if x == p - 1:
                break
        else:
            return False  # a proved p is composite
    return True


if __name__ == "__main__":
    main()

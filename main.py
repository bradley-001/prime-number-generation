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
        choices=["millers-test", "mt", "aks", "basic"],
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
    if method == "millers-test" or method == "mt":
        while True:
            val = genRandomNumber(byteSize)
            if is_prime_millers_test(val):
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


if __name__ == "__main__":
    main()

# prime-number-tests

A CLI for generating large prime numbers, comparing different primality tests: trial division, Miller's test (deterministic, under GRH), Miller-Rabin (probabilistic, configurable rounds), and Baillie-PSW. The pre-requisite to my RSA implementation; all apart of the same learning/research effort as into the mathematics behind modern cryptography.

> [!CAUTION]
> This code is **not** suitable for production use! This is an educational exercise into primality testing. Use a vetted library for production or senitive applications

## Requirements

- [uv](https://docs.astral.sh/uv/)
- Python >=3.11 *(uv will fetch this automatically if not present; PyPy is used by default via `.python-version` for performance)*

## Setup

```sh
uv sync
```

## Usage

```sh
uv run python main.py --method mr --size 32 --rounds 20
```

`--method`/`-m` (required): `basic`, `millers-test`/`mt`, `miller-rabin`/`mr`, `baillie-psw`/`bpsw`.

`--size`/`-s` (required): size of the generated number in bytes.

`--rounds`/`-r`: witness rounds for Miller-Rabin (default 20).

Prints the generated prime and how long the search took.

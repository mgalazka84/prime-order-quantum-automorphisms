#!/usr/bin/env python3
"""Verify the degree-lowering construction in characteristic p."""

import argparse
from math import comb, isqrt


def is_prime(number):
    """Test primality by trial division."""
    return number >= 2 and all(number % d for d in range(2, isqrt(number) + 1))


def subgroup_orders(prime):
    """Return the orders of the proper subgroups containing minus one."""
    return [
        order
        for order in range(2, (prime - 1) // 2 + 1, 2)
        if (prime - 1) % order == 0
    ]


def subgroup(prime, order):
    """Return the unique multiplicative subgroup of the given order."""
    if not is_prime(prime) or order not in subgroup_orders(prime):
        raise ValueError(f"inadmissible pair (p, k) = ({prime}, {order})")
    return [point for point in range(1, prime) if pow(point, order, prime) == 1]


def degree_and_leading_coefficient(values, factorials, prime):
    """Read off degree and leading coefficient by forward differences."""
    row = list(values)
    degree = 0
    while row.count(row[0]) != len(row):
        row = [(right - left) % prime for left, right in zip(row, row[1:])]
        degree += 1
    if row[0] == 0:
        return -1, 0
    return degree, row[0] * pow(factorials[degree], -1, prime) % prime


def verify(prime, order):
    """Check all k + 1 vectors obtained by applying the operator to x^k."""
    steps = subgroup(prime, order)
    values = [pow(point, order, prime) for point in range(prime)]
    shifted = values[-1:] + values[:-1]
    weights = [(a - b) % prime for a, b in zip(values, shifted)]
    factorials = [1]
    for degree in range(1, prime):
        factorials.append(factorials[-1] * degree % prime)

    expected_leading = 1
    for degree in range(order, -1, -1):
        observed = degree_and_leading_coefficient(values, factorials, prime)
        if observed != (degree, expected_leading) or expected_leading == 0:
            raise ArithmeticError(
                f"p={prime}, k={order}: expected {(degree, expected_leading)}, "
                f"observed {observed}"
            )
        if degree:
            product = [value * weight % prime for value, weight in zip(values, weights)]
            extended = product + product
            values = [
                (sum(extended[point + step] for step in steps) - order * product[point])
                % prime
                for point in range(prime)
            ]
            expected_leading *= order**2 * comb(order + degree - 1, order)
            expected_leading %= prime


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-prime", type=int, default=101)
    parser.add_argument(
        "--paley", type=int, nargs="+", default=[], metavar="PRIME",
        help="also check the quadratic-residue subgroup at these primes",
    )
    args = parser.parse_args()
    if args.max_prime < 5:
        parser.error("--max-prime must be at least 5")
    for prime in args.paley:
        if not is_prime(prime) or prime % 4 != 1:
            parser.error(f"{prime} is not a prime congruent to 1 modulo 4")

    checked = 0
    for prime in range(5, args.max_prime + 1):
        if is_prime(prime):
            for order in subgroup_orders(prime):
                verify(prime, order)
                checked += 1
    print(f"Verified {checked} admissible (p, k) pairs with p <= {args.max_prime}.")
    for prime in args.paley:
        verify(prime, (prime - 1) // 2)
        print(f"Verified the quadratic-residue subgroup at p = {prime}.")


if __name__ == "__main__":
    main()

import unittest

from verify import degree_and_leading_coefficient, subgroup, subgroup_orders, verify


def rank_from_class_matrices(prime, order, a, b):
    """Independently close one basis vector under all class matrices and masks."""
    group = subgroup(prime, order)
    classes = [[0]]
    remaining = set(range(1, prime))
    while remaining:
        representative = min(remaining)
        coset = [representative * element % prime for element in group]
        classes.append(coset)
        remaining.difference_update(coset)

    masks = []
    for basepoint in (a, b):
        for coset in classes:
            support = {(basepoint + element) % prime for element in coset}
            masks.append([point in support for point in range(prime)])

    basis = {}
    pending = []

    def insert(vector):
        for pivot, row in sorted(basis.items()):
            factor = vector[pivot]
            if factor:
                vector = [(x - factor * y) % prime for x, y in zip(vector, row)]
        for pivot, entry in enumerate(vector):
            if entry:
                inverse = pow(entry, -1, prime)
                row = [x * inverse % prime for x in vector]
                basis[pivot] = row
                pending.append(row)
                break

    insert([int(point == a) for point in range(prime)])
    while pending and len(basis) < prime:
        row = pending.pop()
        for coset in classes:
            insert([
                sum(row[(point + step) % prime] for step in coset) % prime
                for point in range(prime)
            ])
        for mask in masks:
            insert([x * keep for x, keep in zip(row, mask)])
    return len(basis)


class VerificationTests(unittest.TestCase):
    def test_subgroups(self):
        self.assertEqual(subgroup_orders(41), [2, 4, 8, 10, 20])
        self.assertEqual(subgroup(13, 6), [1, 3, 4, 9, 10, 12])
        with self.assertRaises(ValueError):
            subgroup(13, 12)

    def test_forward_differences(self):
        prime = 7
        values = [(3 * x**6 - 2 * x**2 + 1) % prime for x in range(prime)]
        self.assertEqual(
            degree_and_leading_coefficient(values, [1, 1, 2, 6, 3, 1, 6], prime),
            (6, 3),
        )

    def test_operator(self):
        for prime in (5, 13, 17, 29, 41):
            for order in subgroup_orders(prime):
                with self.subTest(prime=prime, order=order):
                    verify(prime, order)

    def test_independent_saturation(self):
        for prime, order in ((5, 2), (13, 6), (17, 4), (29, 14), (41, 10)):
            for a, b in ((0, 1), (2, prime - 1)):
                with self.subTest(prime=prime, order=order, a=a, b=b):
                    self.assertEqual(rank_from_class_matrices(prime, order, a, b), prime)

    def test_affine_flip(self):
        for prime in (5, 13, 41):
            inverse_of_two = pow(2, -1, prime)
            for a in range(prime):
                for b in range(prime):
                    midpoint = (a + b) * inverse_of_two % prime
                    self.assertEqual(((2 * midpoint - a) % prime,
                                      (2 * midpoint - b) % prime), (b, a))


if __name__ == "__main__":
    unittest.main()

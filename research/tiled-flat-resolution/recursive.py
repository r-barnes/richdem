"""Check strict Monge inequalities and the recursive distance formula."""

from random import Random


def build(sizes, rng):
    # Public scale bounds depend only on dimensions.
    k, *rest = sizes
    levels = len(sizes)
    blocks = (levels + 1) * k
    d = rng.randrange(k)
    children = {
        (p, t): build(rest, rng) if rest else ([], [0], {0: rng.randrange(2)}, 1)
        for p in range(k)
        for t in range(k)
    }
    w = len(children[0, 0][1])
    n = blocks * w
    bound = w * w + children[0, 0][3]
    E = 8 * (bound + 1)
    D = 8 * (E * w + levels * bound + 1)
    cap = 4 * D * blocks**2

    def profile(x):
        a, u = divmod(x, w)
        return 2 * D * d * a + E * d * u

    def entry(s, x, y):
        a, u = divmod(x, w)
        b, v = divmod(y, w)
        p = b - a
        t = a - s * p
        z = (u - v) ** 2
        if (p, t) in children:
            matrices, f, out, _ = children[p, t]
            if s:
                z = matrices[s - 1][u][v]
            elif rest:
                z += f[v]
            else:
                z += out[0]
        assert abs(z) <= bound
        return D * p * p + E * p * (v - u) + z

    matrices = [
        [[entry(s, x, y) for y in range(n)] for x in range(n)] for s in range(levels)
    ]
    for matrix in matrices:
        assert all(abs(x) <= cap for row in matrix for x in row)
        for row, next_row in zip(matrix, matrix[1:]):
            assert all(
                row[i] + next_row[i + 1] < row[i + 1] + next_row[i]
                for i in range(n - 1)
            )

    expected = {}
    for t in range(k):
        for v, value in children[d, t][2].items():
            y = (t + levels * d) * w + v
            expected[y] = profile(y) - levels * D * d * d + value
    return matrices, list(map(profile, range(n))), expected, cap


if __name__ == "__main__":
    rng = Random(109)
    for sizes in [(2,), (4, 2), (2, 2, 2), (3, 2, 2)]:
        for trial in range(10):
            matrices, distances, expected, _ = build(sizes, rng)
            for matrix in matrices:
                distances = [
                    min(x + y for x, y in zip(distances, col)) for col in zip(*matrix)
                ]
            assert all(distances[i] == z for i, z in expected.items())
        print(sizes, len(distances), "passed")

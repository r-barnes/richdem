"""Check each terminal pair by BFS on explicit D8 cells."""

import random

from collections import deque
random.seed(109)

for n in [3, 5]:
    for trial in range(4):
        A = [
            [4 * (i - j) ** 2 + random.randrange(3) for j in range(n)] for i in range(n)
        ]
        Q = 4 * (max(map(max, A)) + 10)
        H = 3 * n * Q
        S = (n + 4) * H
        G = set()

        def path(x, y, *steps):
            G.add((x, y))
            for a, b in steps:
                for _ in range(abs(a) + abs(b)):
                    x += (a > 0) - (a < 0)
                    y += (b > 0) - (b < 0)
                    G.add((x, y))

        def delay(x, y, h, e):
            d = (e - 10) // 2
            path(
                x,
                y,
                (0, 10 + d),
                (4, 0),
                (0, -d),
                (4, 0),
                (0, d + 5),
                (-8, 0),
                (0, h - 15 - d),
            )

        for r in range(1, n + 1):
            y = (r + 1) * H
            x = -20 * (n + 1 - r)
            path(0, y, (x, 0), (0, (n + 2) * H - y))
            delay(x, (n + 2) * H, 2 * H, 20 * r + 4 * A[0][r - 1] + 40)
            for c in range(1, n + 1):
                d = (Q - 16) // 2 + (
                    2 * (A[c - 1][r - 1] - A[c - 2][r - 1]) if c > 1 else 0
                )
                path(20 * (c - 1), y, (5, 0), (0, d), (10, 0), (0, -d), (5, 0))
        for c in range(1, n + 1):
            delay(20 * c, 0, (n + 1) * H, Q * (n - c) + 40)
        for c in range(1, n + 1):
            q = deque([(20 * c, 0)])
            D = {q[0]: 0}
            while q:
                x, y = q.popleft()
                for a in (-1, 0, 1):
                    for b in (-1, 0, 1):
                        t = x + a, y + b
                        if t in G and t not in D:
                            D[t] = D[x, y] + 1
                            q.append(t)
            for r in range(1, n + 1):
                assert (
                    D[-20 * (n + 1 - r), S]
                    == S + 20 * (n + 1) - 2 + Q * n + 80 + 4 * A[c - 1][r - 1]
                )
    print(n, "passed")

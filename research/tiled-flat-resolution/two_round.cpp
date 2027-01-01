// Explicit D8 mask for the specialized two-round construction.
// Set k=2 to keep the raster and integer arithmetic bounded.
#ifdef NDEBUG
#error Enable assertions for this test
#endif
#include <bits/stdc++.h>
using namespace std;
int main(int argc, char **argv) {
  if (argc != 4 || string(argv[1]) != "2" || atoi(argv[3]) < 1 ||
      atoi(argv[3]) > 4)
    return 2;
  int k = atoi(argv[1]), seed = atoi(argv[2]), i = atoi(argv[3]);
  mt19937 gen(seed);
  int n = k * k, m = 2 * n, M = 100 * n, H = 40 * M * n, h = 100 * k,
      T = 10 * n * H, U = (k + 1) * h, L = 3 * T;
  int W = 20 * (n + m) + 21, off = 20 * n + 10, lo = -T - U - L - 5,
      hi = (n + 1) * H;
  vector<bool> a(size_t(W) * (hi - lo + 1));
  auto id = [&](int x, int y) { return size_t(y - lo) * W + x + off; };
  auto line = [&](int x, int y, int X, int Y) {
    for (int b = min(y, Y); b <= max(y, Y); b++)
      for (int z = min(x, X); z <= max(x, X); z++)
        a[id(z, b)] = 1;
  };
  auto det = [&](int x, int y, int d) {
    line(x, y, x + 5, y);
    line(x + 5, y, x + 5, y + d);
    line(x + 5, y + d, x + 15, y + d);
    line(x + 15, y + d, x + 15, y);
    line(x + 15, y, x + 20, y);
  };
  auto base = [&](int r) { return 16 + 20 * M * (n - r + 1); };
  // Pointer grid and the queried low edge.
  vector<int> ptr(k);
  for (int r = 1; r <= n; r++) {
    int y = r * H;
    line(-20 * r, r == i ? -4 : 0, -20 * r, y);
    line(-20 * r, y, 0, y);
    int prev = 0;
    for (int g = 0; g < k; g++) {
      int p = 1 + gen() % k;
      if (r == i)
        ptr[g] = p;
      for (int t = 1; t <= 2 * k; t++) {
        int z = t == k + p ? 0 : M;
        det(20 * (2 * k * g + t - 1), y, 10 * M * (n - r + 1) + (z - prev) / 2);
        prev = z;
      }
    }
  }
  for (int c = 1; c <= m; c++)
    line(20 * c, 0, 20 * c, H * n);
  // Delay corridors, binary grids, and the expected distances at probe bases.
  vector<pair<int, int>> wants;
  for (int g = 0; g < k; g++) {
    int x = 20 * (2 * k * g + k);
    for (int t = 1; t <= k; t++) {
      int z = x + 20 * t, c = z / 20, d = 5 + (m - c) * base(i) / 2;
      int y = -10 - d;
      line(z, 0, z, y);
      line(z, y, z + 4, y);
      line(z + 4, y, z + 4, -10);
      line(z + 4, -10, z + 8, -10);
      line(z + 8, -10, z + 8, y - 5);
      line(z + 8, y - 5, z, y - 5);
      line(z, y - 5, z, -T - k * h);
    }
    for (int r = 1; r <= k; r++) {
      int y = -T - r * h, e = x - 20 * (k + 1 - r) + 10, sum = 0;
      line(e, y, x, y);
      line(e, y, e, -T - U - L);
      for (int t = 1; t <= k; t++) {
        int b = gen() % 2;
        if (t <= ptr[g])
          sum += b;
        det(x + 20 * (t - 1), y, -10 * (k - r + 1) - 2 * b);
      }
      int D = 4 + 2 * i * H + 20 * i - 2 + m * base(i) + T + 20 + U +
              20 * (k + 1 - r) - 10 + ptr[g] * (16 + 20 * (k - r + 1)) +
              4 * sum - 2;
      wants.push_back({e, D});
    }
  }
  // Multi-source BFS. At each sample, only the uphill neighbor is undiscovered.
  deque<size_t> Q;
  auto seedcell = [&](int x, int y) {
    Q.push_back(id(x, y));
    a[id(x, y)] = 0;
  };
  seedcell(-20 * i, -4);
  for (auto [e, D] : wants)
    seedcell(e, -T - U - L);
  int probes = 0;
  int seen = 0;
  int depth = 0;
  while (Q.size()) {
    size_t count = Q.size();
    while (count--) {
      size_t z = Q.front();
      Q.pop_front();
      int height = -T - U - (int(z / W) + lo);
      if (height > 0 && height < L) {
        int x = int(z % W) - off;
        for (auto [e, D] : wants)
          if (x == e &&
              (height == (L - D) / 2 - 2 || height == (L - D) / 2 + 2)) {
            assert(depth == min(D + height, L - height));
            assert(bool(a[z - W]) == (height < (L - D) / 2));
            assert(bool(a[z + W]) == (height > (L - D) / 2));
            probes++;
          }
      }
      if (z / W == size_t(-T - U - lo)) {
        for (auto [e, D] : wants)
          if (z == id(e, -T - U) && (++seen, D != depth)) {
            cerr << "mismatch " << D << " " << depth << endl;
            return 1;
          }
      }
      for (int dy = -1; dy <= 1; dy++)
        for (int dx = -1; dx <= 1; dx++) {
          size_t u = z + dy * W + dx;
          if (a[u]) {
            Q.push_back(u);
            a[u] = 0;
          }
        }
    }
    depth++;
  }
  assert(seen == k * k && probes == 2 * k * k);
  cout << k << " " << seed << " " << i << " passed\n";
}

/* Enumerate all 7x7 binary arrays B with every row and column sum 3 (as functions on Z_7^2,
   B[x][y], x = first coordinate). Keep those whose autocorrelation
   C(d) = sum_s B(s) B(s-d) is invariant under d=(dx,dy) -> (-dx,dy).
   Output: one uint64 per kept array, bit 7x+y. Prints the total count to stderr. */
#include <stdio.h>
#include <stdint.h>
static int pats[35], np = 0, cnt[7], m[7];
static long long total = 0, kept = 0;
static FILE *out;
static int rot(int v, int d) { return ((v << d) | (v >> (7 - d))) & 127; }
static void leaf(void) {
  int C[7][7];
  total++;
  for (int dx = 0; dx < 7; dx++)
    for (int dy = 0; dy < 7; dy++) {
      int c = 0;
      for (int x = 0; x < 7; x++) c += __builtin_popcount(m[x] & rot(m[(x - dx + 7) % 7], dy));
      C[dx][dy] = c;
    }
  for (int dx = 1; dx < 7; dx++)
    for (int dy = 0; dy < 7; dy++)
      if (C[dx][dy] != C[7 - dx][dy]) return;
  uint64_t b = 0;
  for (int x = 0; x < 7; x++)
    for (int y = 0; y < 7; y++)
      if (m[x] >> y & 1) b |= (uint64_t)1 << (7 * x + y);
  fwrite(&b, 8, 1, out); kept++;
}
static void rec(int x) {
  if (x == 7) { leaf(); return; }
  for (int k = 0; k < np; k++) {
    int p = pats[k], ok = 1;
    for (int y = 0; y < 7; y++) if ((p >> y & 1) && cnt[y] == 3) { ok = 0; break; }
    if (!ok) continue;
    for (int y = 0; y < 7; y++) if (p >> y & 1) cnt[y]++;
    m[x] = p; rec(x + 1);
    for (int y = 0; y < 7; y++) if (p >> y & 1) cnt[y]--;
  }
}
int main(int argc, char **argv) {
  for (int v = 0; v < 128; v++) if (__builtin_popcount(v) == 3) pats[np++] = v;
  out = fopen(argc > 1 ? argv[1] : "kept.bin", "wb");
  rec(0); fclose(out);
  fprintf(stderr, "arrays %lld kept %lld\n", total, kept);
  return total == 68938800LL ? 0 : 1;
}

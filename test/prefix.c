// The machine's strtod and atoi on a text's prefix, for the tests:
// Machine.prefix(s, k) answers, for k = 0, the bits of strtod(s, &end) as
// (hi, lo); for k = 1, how many bytes it took (end - s) and atoi(s); so a
// Bend test compares Dec.strtod and Dec.atoi with the C library in one
// process.

#include <stdlib.h>
#include <string.h>

Term machine_prefix_run(Env e, Term* f, IoWork* w) {
  u64 len;
  char* s = io_cstr(e, f[0], &len);
  u32 k = (u32)f[1];
  char* end = s;
  double d = strtod(s, &end);
  int i = atoi(s);
  u32 took = (u32)(end - s);
  free(s);
  uint64_t b;
  memcpy(&b, &d, sizeof b);
  if (k == 0) {
    return io_node(e, CID(Machine.W), (Term)(u32)(b >> 32), (Term)(u32)b);
  }
  return io_node(e, CID(Machine.W), (Term)took, (Term)(u32)i);
}

static void __attribute__((constructor)) machine_prefix_use(void) {
  io_eff(CID(Machine.prefix), machine_prefix_run);
}

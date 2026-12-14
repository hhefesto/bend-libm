// The machine's printf, for the tests: Machine.snprintf(spec, hi, lo)
// answers glibc's text of the double with those bits under the directive
// spec (one conversion of a double: e f g E F G), so a Bend test compares
// Fmt.bend with the C library in one process.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

Term machine_snprintf_run(Env e, Term* f, IoWork* w) {
  u64 len;
  char* spec = io_cstr(e, f[0], &len);
  uint64_t b = ((uint64_t)(u32)f[1] << 32) | (uint64_t)(u32)f[2];
  double d;
  memcpy(&d, &b, sizeof d);
  int n = snprintf(NULL, 0, spec, d);
  char* out = malloc(n > 0 ? (size_t)n + 1 : 1);
  snprintf(out, (size_t)n + 1, spec, d);
  free(spec);
  Term t = io_str(e, out, n > 0 ? (u64)n : 0);
  free(out);
  return t;
}

static void __attribute__((constructor)) machine_snprintf_use(void) {
  io_eff(CID(Machine.snprintf), machine_snprintf_run);
}

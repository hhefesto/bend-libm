// The machine's sscanf %lf, for the tests, as pairs of words (each effect
// calls sscanf once): Machine.lf(s, 0) answers what sscanf(s, "%lf%n", &x,
// &n) returns (EOF as 0xffffffff) and n, Machine.lf(s, 1) the bits of x;
// Machine.lf2(s, 0) what sscanf(s, "%lf %lf", &x0, &x1) returns, and
// Machine.lf2(s, 1 + k) the bits of x_k. x starts at +0 and n at -1, so an
// unwritten one shows.

#include <stdio.h>
#include <string.h>

static Term sscanf_pair(Env e, u32 a, u32 b) {
  return io_node(e, CID(Machine.W), (Term)a, (Term)b);
}

static Term sscanf_bits(Env e, double x) {
  uint64_t b;
  memcpy(&b, &x, sizeof b);
  return sscanf_pair(e, (u32)(b >> 32), (u32)b);
}

Term machine_lf_run(Env e, Term* f, IoWork* w) {
  u64 len;
  char* s = io_cstr(e, f[0], &len);
  double x = 0.0;
  int n = -1;
  int r = sscanf(s, "%lf%n", &x, &n);
  free(s);
  return (u32)f[1] == 0 ? sscanf_pair(e, (u32)r, (u32)n) : sscanf_bits(e, x);
}

Term machine_lf2_run(Env e, Term* f, IoWork* w) {
  u64 len;
  char* s = io_cstr(e, f[0], &len);
  double x[2] = {0.0, 0.0};
  int r = sscanf(s, "%lf %lf", &x[0], &x[1]);
  free(s);
  u32 k = (u32)f[1];
  return k == 0 ? sscanf_pair(e, (u32)r, 0) : sscanf_bits(e, x[(k - 1) & 1]);
}

static void __attribute__((constructor)) machine_sscanf_use(void) {
  io_eff(CID(Machine.lf), machine_lf_run);
  io_eff(CID(Machine.lf2), machine_lf2_run);
}

// Machine.libc(0): the C library's version, major and minor (the hex runs
// with no digit, "0x.", read as 0 by glibc 2.42, fail from 2.44 on).
#include <gnu/libc-version.h>
#include <stdlib.h>

Term machine_libc_run(Env e, Term* f, IoWork* w) {
  const char* v = gnu_get_libc_version();
  char* end;
  long major = strtol(v, &end, 10);
  long minor = *end == '.' ? strtol(end + 1, NULL, 10) : 0;
  return sscanf_pair(e, (u32)major, (u32)minor);
}

static void __attribute__((constructor)) machine_libc_use(void) {
  io_eff(CID(Machine.libc), machine_libc_run);
}

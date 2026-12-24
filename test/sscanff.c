// The machine's strtof, sscanf %f and sscanf %i, for the tests, as pairs of
// words (each effect calls the C library once):
//   Machine.stf(s, 0)  the bits of strtof(s, &end) and end - s
//   Machine.sf(s, 0)   what sscanf(s, "%f%n", &x, &n) returns (EOF as
//                      0xffffffff) and n; Machine.sf(s, 1): 0 and x's bits
//   Machine.si(s, 0)   what sscanf(s, "%i%n", &v, &n) returns and n;
//                      Machine.si(s, 1): 0 and v
// x and v start at 0 and n at -1, so an unwritten one shows.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static Term sf_pair(Env e, u32 a, u32 b) {
  return io_node(e, CID(Machine.W), (Term)a, (Term)b);
}

Term machine_stf_run(Env e, Term* f, IoWork* w) {
  u64 len;
  char* s = io_cstr(e, f[0], &len);
  char* end;
  float x = strtof(s, &end);
  u32 b;
  memcpy(&b, &x, sizeof b);
  u32 n = (u32)(end - s);
  free(s);
  return sf_pair(e, b, n);
}

Term machine_sf_run(Env e, Term* f, IoWork* w) {
  u64 len;
  char* s = io_cstr(e, f[0], &len);
  float x = 0.0f;
  int n = -1;
  int r = sscanf(s, "%f%n", &x, &n);
  free(s);
  u32 b;
  memcpy(&b, &x, sizeof b);
  return (u32)f[1] == 0 ? sf_pair(e, (u32)r, (u32)n) : sf_pair(e, 0, b);
}

Term machine_si_run(Env e, Term* f, IoWork* w) {
  u64 len;
  char* s = io_cstr(e, f[0], &len);
  int v = 0;
  int n = -1;
  int r = sscanf(s, "%i%n", &v, &n);
  free(s);
  return (u32)f[1] == 0 ? sf_pair(e, (u32)r, (u32)n) : sf_pair(e, 0, (u32)v);
}

static void __attribute__((constructor)) machine_sscanff_use(void) {
  io_eff(CID(Machine.stf), machine_stf_run);
  io_eff(CID(Machine.sf), machine_sf_run);
  io_eff(CID(Machine.si), machine_si_run);
}

// Machine.libc2(0): the C library's version, major and minor
#include <gnu/libc-version.h>

Term machine_libc2_run(Env e, Term* f, IoWork* w) {
  const char* v = gnu_get_libc_version();
  char* end;
  long major = strtol(v, &end, 10);
  long minor = *end == '.' ? strtol(end + 1, NULL, 10) : 0;
  return sf_pair(e, (u32)major, (u32)minor);
}

static void __attribute__((constructor)) machine_libc2_use(void) {
  io_eff(CID(Machine.libc2), machine_libc2_run);
}

// The rule Delphi.bend takes for Delphi's FloatToDecimal, written again in
// C on glibc's digits, for the tests: Machine.delphi(mode, hi, lo) answers
// the text of the double with those bits, mode 0 as FloatToStr, mode d
// (1 to 99) as FormatFloat under "0." and d times "#", mode 100 + p as
// FloatToStrF's ffGeneral with p digits and mode 200 + d as FormatFloat
// under "0.", d times "0" and "E+0" and mode 300 + d as FloatToStrF's
// ffFixed with 15 digits and d decimals ("past" where it is not this
// rule's). It is the rule a second time, not Delphi's RTL (which was
// not at hand): the test says the Bend and the C agree, digit for digit.

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// kind: 0 a number (0.digits x 10^exp; no digit: zero), 1 an infinity, 2 a NaN
typedef struct { int kind, neg, exp, n; char digits[24]; } DelphiDec;

static DelphiDec delphi_dec(double v, int precision, int decimals) {
  DelphiDec r = {0, 0, 0, 0, ""};
  if (isnan(v)) { r.kind = 2; return r; }
  if (isinf(v)) { r.kind = 1; r.neg = v < 0; return r; }
  if (v == 0) return r;
  char b[48];
  snprintf(b, sizeof b, "%.17e", fabs(v));   // d.ddddddddddddddddde+xx
  char d[24];
  d[0] = b[0];
  memcpy(d + 1, b + 2, 17);
  d[18] = 0;
  int exp = atoi(b + 20) + 1;
  int n = exp + decimals;
  if (n > precision) n = precision;
  if (n < 0) return r;
  int up = d[n] >= '5';
  d[n] = 0;
  if (up) {
    int i = n - 1;
    while (i >= 0 && d[i] == '9') i--;
    if (i < 0) { d[0] = '1'; d[1] = 0; n = 1; exp++; }
    else { d[i]++; d[i + 1] = 0; n = i + 1; }
  }
  while (n > 0 && d[n - 1] == '0') d[--n] = 0;
  if (n == 0) return r;
  r.neg = v < 0; r.exp = exp; r.n = n;
  memcpy(r.digits, d, (size_t)n + 1);
  return r;
}

// the digits with the point after the first exp of them (zeros filled in)
static void delphi_fixed(char* out, const DelphiDec* r) {
  if (r->exp <= 0) {
    strcat(out, "0.");
    for (int i = 0; i < -r->exp; i++) strcat(out, "0");
    strcat(out, r->digits);
  } else {
    int w = r->exp;
    for (int i = 0; i < w; i++) strncat(out, i < r->n ? r->digits + i : "0", 1);
    if (r->n > w) { strcat(out, "."); strcat(out, r->digits + w); }
  }
}

static void delphi_general(char* out, const DelphiDec* r) {
  if (r->kind == 2) { strcpy(out, "NAN"); return; }
  if (r->kind == 1) { strcpy(out, r->neg ? "-INF" : "INF"); return; }
  if (r->n == 0) { strcpy(out, "0"); return; }
  strcpy(out, r->neg ? "-" : "");
  if (r->exp > 15 || r->exp < -3) {
    strncat(out, r->digits, 1);
    if (r->n > 1) { strcat(out, "."); strcat(out, r->digits + 1); }
    int e = r->exp - 1;
    char t[16];
    snprintf(t, sizeof t, e < 0 ? "E-%d" : "E%d", e < 0 ? -e : e);
    strcat(out, t);
  } else delphi_fixed(out, r);
}

// ffGeneral with p digits (FloatToStr's style at p digits)
static void delphi_general_p(char* out, const DelphiDec* r, int p) {
  if (r->kind == 2) { strcpy(out, "NAN"); return; }
  if (r->kind == 1) { strcpy(out, r->neg ? "-INF" : "INF"); return; }
  if (r->n == 0) { strcpy(out, "0"); return; }
  strcpy(out, r->neg ? "-" : "");
  if (r->exp > p || r->exp < -3) {
    strncat(out, r->digits, 1);
    if (r->n > 1) { strcat(out, "."); strcat(out, r->digits + 1); }
    int e = r->exp - 1;
    char t[16];
    snprintf(t, sizeof t, e < 0 ? "E-%d" : "E%d", e < 0 ? -e : e);
    strcat(out, t);
  } else delphi_fixed(out, r);
}

// FormatFloat("0." d times "0" "E+0"): d + 1 digits, the zeros kept, the
// exponent signed
static void delphi_sci(char* out, double v, int d) {
  if (!isfinite(v)) { DelphiDec g = delphi_dec(v, 15, 9999); delphi_general(out, &g); return; }
  DelphiDec r = delphi_dec(v, d + 1, 9999);
  strcpy(out, r.n && r.neg ? "-" : "");
  char m[24];
  for (int i = 0; i <= d; i++) m[i] = i < r.n ? r.digits[i] : '0';
  m[d + 1] = 0;
  strncat(out, m, 1);
  if (d > 0) { strcat(out, "."); strcat(out, m + 1); }
  int e = r.n ? r.exp - 1 : 0;
  char t[16];
  snprintf(t, sizeof t, e < 0 ? "E-%d" : "E+%d", e < 0 ? -e : e);
  strcat(out, t);
}

// FloatToStrF's ffFixed with 15 digits and d decimals: the digits before
// the point (0 when none), the point and d decimals, the zeros kept; no
// digit: 0.00..., without a sign; past 15 digits before the point "past"
// (the RTL writes another format there, not this rule's)
static void delphi_fixed_d(char* out, double v, int d) {
  DelphiDec r = delphi_dec(v, 15, d);
  if (r.kind) { DelphiDec g = delphi_dec(v, 15, 9999); delphi_general(out, &g); return; }
  if (r.n > 0 && r.exp > 15) { strcpy(out, "past"); return; }
  strcpy(out, r.n > 0 && r.neg ? "-" : "");
  int w = r.n > 0 ? r.exp : 0;
  if (w <= 0) strcat(out, "0");
  else for (int i = 0; i < w; i++) strncat(out, i < r.n ? r.digits + i : "0", 1);
  if (d > 0) {
    strcat(out, ".");
    for (int i = 0; i < d; i++) { int at = w + i; strncat(out, at >= 0 && at < r.n ? r.digits + at : "0", 1); }
  }
}

static void delphi_text(char* out, int mode, double v) {
  if (mode == 0) { DelphiDec r = delphi_dec(v, 15, 9999); delphi_general(out, &r); return; }
  if (mode >= 300) { delphi_fixed_d(out, v, mode - 300); return; }
  if (mode >= 200) { delphi_sci(out, v, mode - 200); return; }
  if (mode > 100) { DelphiDec r = delphi_dec(v, mode - 100, 9999); delphi_general_p(out, &r, mode - 100); return; }
  DelphiDec r = delphi_dec(v, 15, mode);
  if (r.kind || r.exp > 18) { DelphiDec g = delphi_dec(v, 15, 9999); delphi_general(out, &g); return; }
  if (r.n == 0) { strcpy(out, "0"); return; }
  strcpy(out, r.neg ? "-" : "");
  delphi_fixed(out, &r);
}

Term machine_delphi_run(Env e, Term* f, IoWork* w) {
  uint64_t b = ((uint64_t)(u32)f[1] << 32) | (uint64_t)(u32)f[2];
  double d;
  memcpy(&d, &b, sizeof d);
  char out[512];
  out[0] = 0;
  delphi_text(out, (int)(u32)f[0], d);
  return io_str(e, out, (u64)strlen(out));
}

static void __attribute__((constructor)) machine_delphi_use(void) {
  io_eff(CID(Machine.delphi), machine_delphi_run);
}

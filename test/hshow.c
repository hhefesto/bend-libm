// An independent Haskell show and aeson encode of a double, for the tests:
// Machine.hshow(mode, hi, lo) answers, for the double with those bits,
// Haskell's show (mode 0), aeson's encode of toJSON (mode 1) or
// showGFloat (Just (mode - 2)) (modes 2 and up), built on
// GHC's floatToDigits digits: the fewest digits strictly inside x's
// rounding interval (GHC's test is strict: a text on the midpoint between
// x and its neighbour, which strtod would read back to x when x is even,
// does not count), the nearest such text, and on an exact tie the larger.
// They are found with glibc's exact printf (and strtod): for p = 1, 2, ...
// the p-digit text nearest x (%.*e), or the two either side when x is
// exactly halfway between them, and the neighbours one unit in the last
// place either side (at a power of two the gap below is half the gap
// above, so the nearest text can miss while a farther one is inside); the
// midpoints, exact in a long double, are compared by their exact digits.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// exact significant digits of v (> 0): v = 0.ds * 10^e; glibc prints a long
// double's exact decimal expansion when asked for enough digits
static char big[1300];
static void exact(long double v, char* ds, int* e) {
  snprintf(big, sizeof big, "%.1150Le", v);
  int n = 0; char* q = big;
  for (; *q && *q != 'e'; q++) if (*q >= '0' && *q <= '9') ds[n++] = *q;
  while (n > 1 && ds[n - 1] == '0') n--;
  ds[n] = 0;
  *e = atoi(q + 1) + 1;
}

// c (p digits, no trailing-zero stripping) at exponent: value c * 10^(ex - p + 1)
// as normalized digits and e
static void norm(long long c, int ex, char* ds, int* e) {
  char t[32]; snprintf(t, sizeof t, "%lld", c);
  int n = strlen(t);
  while (n > 1 && t[n - 1] == '0') t[--n] = 0;
  strcpy(ds, t);
  *e = ex + 1;
}

static char xds[1300]; static int xe;
static char m1[1300], m2[1300]; static int me1, me2;

// c reads back to x, and does not stand on a midpoint: GHC's
// floatToDigits keeps strictly inside x's rounding interval
static int valid(double x, long long c, int ex, int p) {
  char t[64];
  snprintf(t, sizeof t, "%lldE%d", c, ex - (p - 1));
  if (strtod(t, NULL) != x) return 0;
  char ds[32]; int e;
  norm(c, ex, ds, &e);
  if ((e == me1 && !strcmp(ds, m1)) || (e == me2 && !strcmp(ds, m2))) return 0;
  return 1;
}

// digits ds (no point) and exponent e: x = 0.ds * 10^e, x > 0
static int shortest(double x, char* ds, int* e) {
  char buf[64];
  exact((long double)x, xds, &xe);
  long double up = ((long double)x + (long double)nextafter(x, INFINITY)) / 2;
  long double dn = ((long double)x + (long double)nextafter(x, 0)) / 2;
  exact(up, m1, &me1);
  exact(dn, m2, &me2);
  for (int p = 1; p <= 17; p++) {
    long long lim = 1; for (int i = 0; i < p; i++) lim *= 10;
    // x exactly halfway between two p-digit texts: p + 1 digits, the last 5
    int xn = strlen(xds);
    if (xn == p + 1 && xds[p] == '5') {
      char t[32]; memcpy(t, xds, p); t[p] = 0;
      long long lo = atoll(t); int ex = xe - 1;
      long long hi = lo + 1; int hex = ex;
      if (hi >= lim) { hi /= 10; hex += 1; }
      if (valid(x, hi, hex, p)) { norm(hi, hex, ds, e); return 0; }
      if (valid(x, lo, ex, p)) { norm(lo, ex, ds, e); return 0; }
      continue;
    }
    snprintf(buf, sizeof buf, "%.*e", p - 1, x);
    char dig[32]; int n = 0; char* q = buf;
    for (; *q && *q != 'e'; q++) if (*q >= '0' && *q <= '9') dig[n++] = *q;
    dig[n] = 0;
    int ex = atoi(q + 1);
    long long base = atoll(dig);
    if (valid(x, base, ex, p)) { norm(base, ex, ds, e); return 0; }
    for (int d = -1; d <= 1; d += 2) {
      long long c = base + d; int cex = ex;
      if (c >= lim) { c /= 10; cex += 1; }
      if (c < lim / 10) { c = lim - 1; cex -= 1; }
      if (valid(x, c, cex, p)) { norm(c, cex, ds, e); return 0; }
    }
  }
  return 1;
}

static void generic(char* out, const char* ds, int e) {
  int n = strlen(ds);
  if (e < 0 || e > 7) {
    if (n == 1) sprintf(out, "%c.0e%d", ds[0], e - 1);
    else sprintf(out, "%c.%se%d", ds[0], ds + 1, e - 1);
  } else if (e == 0) {
    sprintf(out, "0.%s", ds);
  } else {
    char* o = out;
    for (int i = 0; i < e; i++) *o++ = i < n ? ds[i] : '0';
    *o++ = '.';
    if (n > e) { strcpy(o, ds + e); } else { strcpy(o, "0"); }
  }
}


// showGFloat (Just dec) x "" (modes 2 and up: dec = mode - 2), after
// GHC.Float's formatRealFloatAlt FFGeneric: the shortest digits rounded by
// roundTo (half to even: a last 5 with nothing after it rounds down when
// the digit before it, or the start, is even), fixed with dec decimals
// for 0 <= e <= 7, d.ddd e<n> otherwise
static int round_to(int n, const char* ds, int* out) {
  int len = strlen(ds);
  int r[400];
  for (int i = 0; i < n; i++) r[i] = i < len ? ds[i] - '0' : 0;
  int c = 0;
  if (n < len) {
    int x = ds[n] - '0';
    int rest_zero = 1;
    for (int i = n + 1; i < len; i++) if (ds[i] != '0') rest_zero = 0;
    int even = n == 0 ? 1 : (ds[n - 1] - '0') % 2 == 0;
    c = (x == 5 && even && rest_zero) ? 0 : (x >= 5);
  }
  for (int i = n - 1; i >= 0; i--) {
    int j = r[i] + c;
    if (j == 10) { r[i] = 0; c = 1; } else { r[i] = j; c = 0; }
  }
  int k = 0;
  if (c) out[k++] = 1;
  for (int i = 0; i < n; i++) out[k++] = r[i];
  return c;
}

static void gfloat(char* o, int dec, const char* ds, int e) {
  int d[400];
  if (e >= 0 && e <= 7) {
    int c = round_to(dec + e, ds, d);
    int n = dec + e + c, split = e + c;
    if (split == 0) *o++ = '0';
    for (int i = 0; i < split; i++) *o++ = '0' + d[i];
    if (n > split) { *o++ = '.'; for (int i = split; i < n; i++) *o++ = '0' + d[i]; }
    *o = 0;
  } else if (dec <= 0) {
    int c = round_to(1, ds, d);
    sprintf(o, "%de%d", d[0], e - 1 + c);
  } else {
    int c = round_to(dec + 1, ds, d);
    *o++ = '0' + d[0];
    *o++ = '.';
    for (int i = 1; i <= dec; i++) *o++ = '0' + d[i];
    sprintf(o, "e%d", e - 1 + c);
  }
}

// showEFloat (Just dec) x "" (formatRealFloatAlt FFExponent): no point
// at all for dec <= 0, at least one decimal otherwise; zero is "0e0" or
// "0.0...e0"
static void efloat(char* o, int dec, const char* ds, int e, int zero) {
  int d[400];
  if (zero) {
    if (dec <= 0) { strcpy(o, "0e0"); return; }
    *o++ = '0'; *o++ = '.';
    for (int i = 0; i < dec; i++) *o++ = '0';
    strcpy(o, "e0");
  } else if (dec <= 0) {
    int c = round_to(1, ds, d);
    sprintf(o, "%de%d", d[0], e - 1 + c);
  } else {
    int c = round_to(dec + 1, ds, d);
    *o++ = '0' + d[0];
    *o++ = '.';
    for (int i = 1; i <= dec; i++) *o++ = '0' + d[i];
    sprintf(o, "e%d", e - 1 + c);
  }
}

// showFFloat (Just dec) x "" (formatRealFloatAlt FFFixed): for e >= 0
// gfloat's fixed text; below, the digits after -e zeros, rounded to dec
static void ffloat(char* o, int dec, const char* ds, int e) {
  if (dec < 0) dec = 0;
  if (e >= 0) {
    int d[400];
    int c = round_to(dec + e, ds, d);
    int n = dec + e + c, split = e + c;
    if (split == 0) *o++ = '0';
    for (int i = 0; i < split; i++) *o++ = '0' + d[i];
    if (n > split) { *o++ = '.'; for (int i = split; i < n; i++) *o++ = '0' + d[i]; }
    *o = 0;
    return;
  }
  char zs[800];
  int k = 0;
  for (int i = 0; i < -e; i++) zs[k++] = '0';
  strcpy(zs + k, ds);
  int d[800], r[800];
  int c = round_to(dec, zs, d);
  int n = 0;
  if (!c) r[n++] = 0;
  for (int i = 0; i < dec + c; i++) r[n++] = d[i];
  *o++ = '0' + r[0];
  if (n > 1) { *o++ = '.'; for (int i = 1; i < n; i++) *o++ = '0' + r[i]; }
  *o = 0;
}

static void hshow(char* out, int mode, double x) {
  if (mode >= 100) {
    if (isnan(x)) { strcpy(out, "NaN"); return; }
    char* o = out;
    if (signbit(x)) *o++ = '-';
    if (isinf(x)) { strcpy(o, "Infinity"); return; }
    int dec = mode % 100;
    char ds[32]; int e = 0;
    if (x == 0) strcpy(ds, "0"); else shortest(fabs(x), ds, &e);
    if (mode >= 200) efloat(o, dec, ds, e, x == 0);
    else ffloat(o, dec, ds, e);
    return;
  }
  if (mode >= 2) {
    if (isnan(x)) { strcpy(out, "NaN"); return; }
    char* o = out;
    if (signbit(x)) *o++ = '-';
    if (isinf(x)) { strcpy(o, "Infinity"); return; }
    if (x == 0) { gfloat(o, mode - 2, "0", 0); return; }
    char ds[32]; int e;
    shortest(fabs(x), ds, &e);
    gfloat(o, mode - 2, ds, e);
    return;
  }
  if (isnan(x)) { strcpy(out, mode ? "null" : "NaN"); return; }
  if (isinf(x)) { strcpy(out, mode ? "null" : (x < 0 ? "-Infinity" : "Infinity")); return; }
  if (x == 0) { strcpy(out, mode ? "0" : (signbit(x) ? "-0.0" : "0.0")); return; }
  char* o = out;
  if (signbit(x)) *o++ = '-';
  char ds[32]; int e;
  shortest(fabs(x), ds, &e);
  int n = strlen(ds);
  int b = e - n;
  if (mode && b >= 0 && b <= 1024) {
    strcpy(o, ds); o += n;
    for (int i = 0; i < b; i++) *o++ = '0';
    *o = 0;
  } else {
    generic(o, ds, e);
  }
}

Term machine_hshow_run(Env e, Term* f, IoWork* w) {
  int mode = (int)(u32)f[0];
  uint64_t b = ((uint64_t)(u32)f[1] << 32) | (uint64_t)(u32)f[2];
  double d;
  memcpy(&d, &b, sizeof d);
  char out[2048];
  hshow(out, mode, d);
  return io_str(e, out, (u64)strlen(out));
}

static void __attribute__((constructor)) machine_hshow_use(void) {
  io_eff(CID(Machine.hshow), machine_hshow_run);
}

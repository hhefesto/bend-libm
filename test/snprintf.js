// The JavaScript lane has no glibc: the tests compare with the C library
// only in a native build (bend FmtTest.bend -o f).
function machine_snprintf(spec, hi, lo) {
  throw new Error("Machine.snprintf: build natively, the JS lane has no glibc");
}

io_eff(CID(Machine.snprintf), machine_snprintf);

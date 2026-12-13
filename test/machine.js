// The JavaScript lane has no glibc: the tests compare with the C library
// only in a native build (bend Test.bend -o test).
function machine_libm(fn, xh, xl, yh, yl) {
  throw new Error("Machine.libm: build natively, the JS lane has no glibc");
}

io_eff(CID(Machine.libm), machine_libm);

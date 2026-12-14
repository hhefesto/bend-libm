// The JavaScript lane has no glibc: the tests compare with the C library
// only in a native build (bend ShowTest.bend -o s).
function machine_hshow(mode, hi, lo) {
  throw new Error("Machine.hshow: build natively, the JS lane has no glibc");
}

io_eff(CID(Machine.hshow), machine_hshow);

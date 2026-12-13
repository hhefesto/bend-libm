// The JavaScript lane has no glibc: the tests compare with the C library
// only in a native build (bend DecTest.bend -o d).
function machine_strtod(s) {
  throw new Error("Machine.strtod: build natively, the JS lane has no glibc");
}

io_eff(CID(Machine.strtod), machine_strtod);

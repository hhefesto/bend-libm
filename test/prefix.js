// The JavaScript lane has no glibc: the tests compare with the C library
// only in a native build (bend PrefixTest.bend -o p).
function machine_prefix(s, k) {
  throw new Error("Machine.prefix: build natively, the JS lane has no glibc");
}

io_eff(CID(Machine.prefix), machine_prefix);

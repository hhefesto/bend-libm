// The JavaScript lane has no glibc: build natively (bend ScanTest.bend -o s).
function machine_lf(s, k) {
  throw new Error("Machine.lf: build natively, the JS lane has no glibc");
}

function machine_lf2(s, k) {
  throw new Error("Machine.lf2: build natively, the JS lane has no glibc");
}

io_eff(CID(Machine.lf), machine_lf);
io_eff(CID(Machine.lf2), machine_lf2);

function machine_libc(k) {
  throw new Error("Machine.libc: build natively, the JS lane has no glibc");
}

io_eff(CID(Machine.libc), machine_libc);

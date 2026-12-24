// The JavaScript lane has no glibc: build natively (bend ScanFTest.bend -o s).
function machine_stf(s, k) {
  throw new Error("Machine.stf: build natively, the JS lane has no glibc");
}

function machine_sf(s, k) {
  throw new Error("Machine.sf: build natively, the JS lane has no glibc");
}

function machine_si(s, k) {
  throw new Error("Machine.si: build natively, the JS lane has no glibc");
}

function machine_libc2(k) {
  throw new Error("Machine.libc2: build natively, the JS lane has no glibc");
}

io_eff(CID(Machine.stf), machine_stf);
io_eff(CID(Machine.sf), machine_sf);
io_eff(CID(Machine.si), machine_si);
io_eff(CID(Machine.libc2), machine_libc2);

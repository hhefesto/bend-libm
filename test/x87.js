// The JavaScript lane has no x87: build natively (bend X87Test.bend -o x).
function machine_x87(xh, xl, yh, yl) {
  throw new Error("Machine.x87: build natively");
}

io_eff(CID(Machine.x87), machine_x87);

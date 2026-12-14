// The JavaScript lane has no x86: build natively (bend Float32Test.bend -o f32).
function machine_f32(op, dh, dl, sh, sl) {
  throw new Error("Machine.f32: build natively");
}

io_eff(CID(Machine.f32), machine_f32);

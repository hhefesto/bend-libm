// The JavaScript lane has no x86: build natively (bend SseTest.bend -o s).
function machine_sse(op, dh, dl, sh, sl) {
  throw new Error("Machine.sse: build natively");
}

io_eff(CID(Machine.sse), machine_sse);

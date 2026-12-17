// The JavaScript lane has no glibc: the tests compare with the C
// transcription only in a native build (bend DelphiTest.bend -o d).
function machine_delphi(mode, hi, lo) {
  throw new Error("Machine.delphi: build natively, the JS lane has no glibc");
}

io_eff(CID(Machine.delphi), machine_delphi);

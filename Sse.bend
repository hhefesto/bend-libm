import Base
import ../bend-collections/src/math/f64.bend as D

# binary64 arithmetic as x86-64's SSE2 instructions compute it, NaNs
# included. bend-collections' F64 answers IEEE 754's numbers, and for a NaN
# result its canonical quiet NaN (0x7ff80000_00000000). The x86 answer is
# the same number, but a NaN depends on the operands:
#
#   * a NaN operand comes out unchanged (quieted, a signaling NaN getting
#     its quiet bit): the first source's when both are NaN;
#   * an invalid operation on numbers (inf - inf, 0 * inf, 0 / 0, inf /
#     inf, sqrt of a negative) gives the "real indefinite", the quiet NaN
#     with the sign set (0xfff80000_00000000), printed -nan by glibc.
#
# The first source is the instruction's destination: addsd %xmm1, %xmm0
# (AT&T) is xmm0 = xmm0 + xmm1 and keeps xmm0's NaN. Which C operand GCC
# puts there depends on the code it emits, so a port reads the assembly
# (GCC 15 at -O0 makes acc[i] += b[i] "load acc[i] to xmm1, b[i] to xmm0,
# addsd %xmm1, %xmm0": add(b[i], acc[i]) here).
#
#   add(d, s)  sub(d, s)  mul(d, s)  div(d, s)  the destination d and the
#                                               source s, d op s

def indefinite() -> D.F64:
  D.of_bits(4294443008, 0)

# a NaN's quiet bit set
def quiet(+x: D.F64) -> D.F64:
  D.of_bits(U32.or(D.word_hi(x), 524288), D.word_lo(x))

def pick(+d: D.F64, +s: D.F64, +r: D.F64) -> D.F64:
  Bool.pick(D.F64, D.is_nan(d), quiet(d), Bool.pick(D.F64, D.is_nan(s), quiet(s), Bool.pick(D.F64, D.is_nan(r), indefinite(), r)))

def add(+d: D.F64, +s: D.F64) -> D.F64:
  pick(d, s, D.add(d, s))

def sub(+d: D.F64, +s: D.F64) -> D.F64:
  pick(d, s, D.sub(d, s))

def mul(+d: D.F64, +s: D.F64) -> D.F64:
  pick(d, s, D.mul(d, s))

def div(+d: D.F64, +s: D.F64) -> D.F64:
  pick(d, s, D.div(d, s))

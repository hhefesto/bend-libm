import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Dec.bend as Dec
import ./Io.bend as Io

# Writes a constant table of glibc's as a Bend def (see Tab.bend).
#
#   bend tools/Table.bend <file> <name> <fields> <bits>
#
# <file> holds the table's initializer (as `sed -n` cuts it from a data file
# of glibc's): every word that starts with 0x or -0x is a number, a
# hexadecimal float (0x1.62e42fefa0000p-8) or a 64-bit integer
# (0x3ff0000000000000), and so is every word that starts with a digit or a
# point (after a sign, maybe), a decimal number read as strtod reads it
# (Dec.bend: -1.66666666666664880952546298448555E-01, 10680707.0);
# everything else (commas, braces, parentheses, the A of A(a,b,c)) is
# skipped. <fields> numbers make a row, and there must be
# 2^<bits> rows. The def picks row k by the <bits> bits of k in one match.
# <fields> 0: each number a constant def NAME<i>() -> D.F64 instead.
# Comments must be cut out first (their words may look like numbers).

def is_sep(+c: U32) -> Bool:
  +space = Bool.or(Bool.or(U32.is_eq(c, 32), U32.is_eq(c, 10)), Bool.or(U32.is_eq(c, 9), U32.is_eq(c, 13)))
  +brackets = Bool.or(Bool.or(U32.is_eq(c, 123), U32.is_eq(c, 125)), Bool.or(U32.is_eq(c, 40), U32.is_eq(c, 41)))
  Bool.or(Bool.or(space, brackets), U32.is_eq(c, 44))

def next_cur(sep: Bool, +c: U32, cur: List<&2, U32>) -> List<&2, U32>:
  match sep:
    case True{}:
      []
    case False{}:
      c <> cur

def push(+cur: List<&2, U32>, +acc: List<&2, List<&2, U32>>) -> List<&2, List<&2, U32>>:
  Bool.pick(List<&2, List<&2, U32>>, List.is_empty(&2, U32, cur), acc, List.reverse(&2, U32, cur) <> acc)

def next_acc(sep: Bool, +cur: List<&2, U32>, acc: List<&2, List<&2, U32>>) -> List<&2, List<&2, U32>>:
  match sep:
    case True{}:
      push(cur, acc)
    case False{}:
      acc

# the words of a text, in order
def split(cs: List<&2, U32>, +cur: List<&2, U32>, acc: List<&2, List<&2, U32>>) -> List<&2, List<&2, U32>>:
  match cs:
    case Nil{}:
      List.reverse(&2, List<&2, U32>, push(cur, acc))
    case Con{+c, t}:
      +sep = is_sep(c)
      split(t, next_cur(sep, c, cur), next_acc(sep, cur, acc))

def string(cs: List<&2, U32>) -> String:
  match cs:
    case Nil{}:
      ""
    case Con{c, t}:
      SCon{Char.from_u32(c), string(t)}

def is_hex(+w: List<&2, U32>) -> Bool:
  Bool.or(H.is_prefix(H.codes("0x"), w), H.is_prefix(H.codes("-0x"), w))

def is_lead(+c: U32) -> Bool:
  Bool.or(Bool.and(U32.is_le(48, c), U32.is_le(c, 57)), U32.is_eq(c, 46))

def is_decimal.after(w: List<&2, U32>) -> Bool:
  match w:
    case Nil{}:
      False{}
    case Con{+c, t}:
      is_lead(c)

# a digit or a point first, after a sign maybe
def is_decimal(w: List<&2, U32>) -> Bool:
  match w:
    case Nil{}:
      False{}
    case Con{+c, t}:
      Bool.or(is_lead(c), Bool.and(Bool.or(U32.is_eq(c, 45), U32.is_eq(c, 43)), is_decimal.after(t)))

def is_number(+w: List<&2, U32>) -> Bool:
  Bool.or(is_hex(w), is_decimal(w))

# a point or an exponent makes a float
def is_float(w: List<&2, U32>) -> Bool:
  match w:
    case Nil{}:
      False{}
    case Con{+c, t}:
      Bool.or(Bool.or(U32.is_eq(c, 46), Bool.or(U32.is_eq(c, 112), U32.is_eq(c, 80))), is_float(t))

# a number word as its two words; None when it does not read
def of_float(m: Maybe<&2, D.F64>) -> Maybe<&2, H.Words>:
  match m:
    case Some{+x}:
      Some{H.Words{D.word_hi(x), D.word_lo(x)}}
    case None{}:
      None{}

def number(+w: List<&2, U32>, hex: Bool, float: Bool) -> Maybe<&2, H.Words>:
  match hex float:
    case True{} True{}:
      of_float(H.read(string(w)))
    case True{} False{}:
      H.word(string(w))
    case False{} _:
      of_float(Dec.parse(string(w)))

def numbers.at(+w: List<&2, U32>, ok: Bool, rest: List<&2, Maybe<&2, H.Words>>) -> List<&2, Maybe<&2, H.Words>>:
  match ok:
    case True{}:
      number(w, is_hex(w), is_float(w)) <> rest
    case False{}:
      rest

def numbers(ws: List<&2, List<&2, U32>>) -> List<&2, Maybe<&2, H.Words>>:
  match ws:
    case Nil{}:
      []
    case Con{+w, t}:
      numbers.at(w, is_number(w), numbers(t))

def cons_m(+w: H.Words, m: Maybe<&2, List<&2, H.Words>>) -> Maybe<&2, List<&2, H.Words>>:
  match m:
    case Some{r}:
      Some{w <> r}
    case None{}:
      None{}

def all_read(ms: List<&2, Maybe<&2, H.Words>>) -> Maybe<&2, List<&2, H.Words>>:
  match ms:
    case Nil{}:
      Some{[]}
    case Con{m, t}:
      match m:
        case None{}:
          None{}
        case Some{+w}:
          cons_m(w, all_read(t))

# ---- writing the def ----

def lit(+w: H.Words) -> String:
  H.Words{+h, +l} = w
  U32.show(h) ++ ", " ++ U32.show(l)

# the case pattern of row r: its bits, the highest first
def pattern(+n: Nat, +r: Nat) -> String:
  match n:
    case 0n:
      ""
    case 1n+p:
      Bool.pick(String, Nat.is_eq(Nat.mod(Nat.div(r, Nat.pow(2n, p)), 2n), 1n), " True{}", " False{}") ++ pattern(p, r)

def binders(+n: Nat) -> String:
  match n:
    case 0n:
      ""
    case 1n+p:
      Bool.pick(String, Nat.is_eq(p, 0n), "b0: Bool", "b" ++ Nat.show(p) ++ ": Bool, ") ++ binders(p)

def scrutinees(+n: Nat) -> String:
  match n:
    case 0n:
      ""
    case 1n+p:
      " b" ++ Nat.show(p) ++ scrutinees(p)

def bits.args(+n: Nat) -> String:
  match n:
    case 0n:
      ""
    case 1n+p:
      Bool.pick(String, Nat.is_eq(p, 0n), "T.bit(k, 0n)", "T.bit(k, " ++ Nat.show(p) ++ "n), ") ++ bits.args(p)

# number i (counted from 0) of the table, in its row r: a row opens with its
# case and closes after its last field
def cell(+bits: Nat, +ty: String, +fields: Nat, +w: H.Words, +i: Nat) -> String:
  +r = Nat.div(i, fields)
  +j = Nat.mod(i, fields)
  +open = Bool.pick(String, Nat.is_eq(j, 0n), "    case" ++ pattern(bits, r) ++ ":\n      T." ++ ty ++ "{", ", ")
  +close = Bool.pick(String, Nat.is_eq(Nat.add(j, 1n), fields), "}\n", "")
  open ++ lit(w) ++ close

def cases(ws: List<&2, H.Words>, +bits: Nat, +ty: String, +fields: Nat, +i: Nat) -> String:
  match ws:
    case Nil{}:
      ""
    case Con{+w, t}:
      cell(bits, ty, fields, w, i) ++ cases(t, bits, ty, fields, Nat.add(i, 1n))

def emit(+path: String, +name: String, +fields: Nat, +bits: Nat, ws: List<&2, H.Words>) -> String:
  +ty = "R" ++ Nat.show(fields)
  "# generated by tools/Table.bend from " ++ path ++ "\n" ++ "def " ++ name ++ ".at(" ++ binders(bits) ++ ") -> T." ++ ty ++ ":\n" ++ "  match" ++ scrutinees(bits) ++ ":\n" ++ cases(ws, bits, ty, fields, 0n) ++ "\n" ++ "def " ++ name ++ "(+k: U32) -> T." ++ ty ++ ":\n" ++ "  " ++ name ++ ".at(" ++ bits.args(bits) ++ ")\n"

# <fields> 0: each number as a constant def NAME<i>() (its index i from 0)
def consts(ws: List<&2, H.Words>, +name: String, +i: Nat) -> String:
  match ws:
    case Nil{}:
      ""
    case Con{+w, t}:
      "def " ++ name ++ Nat.show(i) ++ "() -> D.F64:\n  D.of_bits(" ++ lit(w) ++ ")\n\n" ++ consts(t, name, Nat.add(i, 1n))

def nat(s: String) -> Nat:
  U32.to_nat(Maybe.default(&2, U32, U32.read(s), 0))

def run.rows.at(+path: String, +name: String, +fields: Nat, +bits: Nat, +ws: List<&2, H.Words>) -> IO(Unit):
  +want = Nat.mul(fields, Nat.pow(2n, bits))
  +got = List.length(&2, H.Words, ws)
  Bool.pick(IO(Unit), Nat.is_eq(want, got), IO.write(emit(path, name, fields, bits, ws)), IO.die(Unit, 1, "expected " ++ Nat.show(want) ++ " numbers, read " ++ Nat.show(got)))

def run.rows(+path: String, +name: String, +fields: Nat, +bits: Nat, +ws: List<&2, H.Words>, flat: Bool) -> IO(Unit):
  match flat:
    case True{}:
      IO.write("# generated by tools/Table.bend from " ++ path ++ "\n" ++ consts(ws, name, 0n))
    case False{}:
      run.rows.at(path, name, fields, bits, ws)

def run.check(+path: String, +name: String, +fields: Nat, +bits: Nat, m: Maybe<&2, List<&2, H.Words>>) -> IO(Unit):
  match m:
    case None{}:
      IO.die(Unit, 1, "a number does not read")
    case Some{+ws}:
      run.rows(path, name, fields, bits, ws, Nat.is_eq(fields, 0n))

def run(+path: String, +name: String, +fields: Nat, +bits: Nat, text: String) -> IO(Unit):
  run.check(path, name, fields, bits, all_read(numbers(split(H.codes(text), [], []))))

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = Io.share(args)
    text : String <- Io.read_file(Io.arg(a, 1n))
    run(Io.arg(a, 1n), Io.arg(a, 2n), nat(Io.arg(a, 3n)), nat(Io.arg(a, 4n)), text)

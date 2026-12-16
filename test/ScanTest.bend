import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Fmt.bend as Fmt
import ../Scan.bend as Scan

# Scan.bend against the machine's sscanf (glibc's), in one process:
#
#   bend test/ScanTest.bend -o s && ./s <count> <seed>
#
# First a list of odd texts (signs, exponents with no digits, 0x with and
# without digits, nan with and without its parentheses, inf and infinity
# cut short, points, white space), then <count> drawn ones: up to 12 codes
# from an alphabet weighted to the chars a number is made of. For each,
# Scan.lf against sscanf(s, "%lf%n") (what it answers, the codes it took,
# the bits of the number) and Scan.lfs(2) against sscanf(s, "%lf %lf")
# (what it answers, both numbers). Prints the first mismatches and the
# count; exits 1 on any.

type Machine.W is Data:
  Machine.W{hi: U32, lo: U32}

type Machine.Q is Data:
  Machine.Q{head: Machine.W, bits: Machine.W}

def Machine.lf(s: String, k: U32) -> IO(Machine.W):
  import "./sscanf.c"
  import "./sscanf.js"

def Machine.lf2(s: String, k: U32) -> IO(Machine.W):
  import "./sscanf.c"
  import "./sscanf.js"

def Machine.libc(k: U32) -> IO(Machine.W):
  import "./sscanf.c"
  import "./sscanf.js"

# sscanf(s, "%lf%n"): what it answers and n, then the bits of x
def query.lf(+s: String) -> IO(Machine.Q):
  do IO<Machine.Q>:
    h : Machine.W <- Machine.lf(s, 0)
    b : Machine.W <- Machine.lf(s, 1)
    IO.pure(Machine.Q, Machine.Q{h, b})

# sscanf(s, "%lf %lf"): what it answers, then the bits of x_k
def query.lf2(+s: String, +k: U32) -> IO(Machine.Q):
  do IO<Machine.Q>:
    h : Machine.W <- Machine.lf2(s, 0)
    b : Machine.W <- Machine.lf2(s, U32.add(k, 1))
    IO.pure(Machine.Q, Machine.Q{h, b})

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def alphabet() -> List<&2, U32>:
  H.codes("0123456789012345678901234567890.....eeEppPxxX++--nNaAiIfFtTyY()  \t_bdz,")

def draw(n: Nat, +s: U32, +acc: List<&2, U32>) -> List<&2, U32>:
  match n:
    case 0n:
      acc
    case 1n+p:
      +s1 = next(s)
      +a = alphabet()
      +c = Maybe.default(&2, U32, List.get(&2, U32, a, U32.to_nat(U32.mod(s1, U32.from_nat(List.length(&2, U32, a))))), 48)
      draw(p, s1, c <> acc)

def odd() -> List<&2, String>:
  ["", " ", "\t\n", "1", "1e", "1e+", "1e-x", "1ex", "1E", "5e-", "00e", "1.5e3x", "1e5", "1.", ".5", ".", "+.", "-", "+", "--1", "+-1", "-e5", "e5", "1d5", "1,5", "1 2", " 7 8 ", "1\t-2", "0", "0x", "0X", "0x1", "0x1p", "0x1p3", "0x1P-3", "0xg", "0x.", "0x.p1", "0x1.8", "0x.8p1", "-0x1p-1074", "00x1", "0e", "0e1", "nan", "NaN", "-nan", "nan(", "nan()", "nan(12)", "nan(0x8)", "nan(1", "nan(a b)", "nanx", "na", "n", "inf", "INF", "-inf", "infin", "infinity", "Infinity", "infinityx", "infx", "inff", "in", "i", "1e400", "-1e-400", "4.9e-324", "2.4703282292062327e-324", "1.7976931348623157e308", "123456789012345678901234567890", "1e5 2e-3", "1e 2", "x 1", "3 x"]

def code(r: Scan.Lf) -> U32:
  match r:
    case Scan.Eof{}:
      4294967295
    case Scan.Mismatch{}:
      0
    case Scan.Took{x, n}:
      1

def took.n(r: Scan.Lf) -> U32:
  match r:
    case Scan.Took{x, n}:
      U32.from_nat(n)
    case _:
      4294967295

def took.x(r: Scan.Lf) -> D.F64:
  match r:
    case Scan.Took{x, n}:
      x
    case _:
      D.zero(False{})

def same(+a: D.F64, +b: D.F64) -> Bool:
  Bool.and(U32.is_eq(D.word_hi(a), D.word_hi(b)), U32.is_eq(D.word_lo(a), D.word_lo(b)))

def bits(w: Machine.W) -> D.F64:
  match w:
    case Machine.W{h, l}:
      D.of_bits(h, l)

def first(w: Machine.W) -> U32:
  match w:
    case Machine.W{h, l}:
      h

def second(w: Machine.W) -> U32:
  match w:
    case Machine.W{h, l}:
      l

# one %lf: what it answers, the codes taken, the number when read
def one.ok(+r: Scan.Lf, q: Machine.Q) -> Bool:
  match q:
    case Machine.Q{+h, +b}:
      +c = code(r)
      Bool.and(U32.is_eq(c, first(h)), Bool.or(Bool.not(U32.is_eq(c, 1)), Bool.and(U32.is_eq(took.n(r), second(h)), same(took.x(r), bits(b)))))

def lfs.code(r: Scan.Lfs) -> U32:
  match r:
    case Scan.Lfs{e, xs}:
      Bool.pick(U32, e, 4294967295, U32.from_nat(List.length(&2, D.F64, xs)))

def lfs.x(r: Scan.Lfs, +k: Nat) -> D.F64:
  match r:
    case Scan.Lfs{e, xs}:
      Maybe.default(&2, D.F64, List.get(&2, D.F64, xs, k), D.zero(False{}))

# "%lf %lf": what it answers, and the k-th number when read
def two.ok(+r: Scan.Lfs, +k: Nat, q: Machine.Q) -> Bool:
  match q:
    case Machine.Q{+h, +b}:
      +c = lfs.code(r)
      +read = Bool.and(Bool.not(U32.is_eq(c, 4294967295)), U32.is_lt(U32.from_nat(k), c))
      Bool.and(U32.is_eq(c, first(h)), Bool.or(Bool.not(read), same(lfs.x(r, k), bits(b))))

def show(q: Machine.Q) -> String:
  match q:
    case Machine.Q{Machine.W{r, n}, b}:
      U32.show(r) ++ "/" ++ U32.show(n) ++ "/" ++ H.bits(bits(b))

# a hex run with a point and no hex digit ("0x.", "-0x.p1") anywhere in
# the text: glibc 2.42 reads 0 (Scan follows it), glibc 2.44 fails it
def hexless.end(cs: List<&2, U32>) -> Bool:
  match cs:
    case Nil{}:
      True{}
    case Con{+c, t}:
      Bool.not(Scan.is.xdigit(c))

def hexless.here(cs: List<&2, U32>) -> Bool:
  match cs:
    case Con{48, Con{+x, Con{46, t}}}:
      Bool.and(U32.is_eq(Scan.lower(x), 120), hexless.end(t))
    case _:
      False{}

def hexless(cs: List<&2, U32>) -> Bool:
  match cs:
    case Nil{}:
      False{}
    case Con{+c, +t}:
      Bool.or(hexless.here(Con{c, t}), hexless(t))

def report(+s: String, ok: Bool, +what: String, +fails: Nat) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 20n), IO.print("MISMATCH \"" ++ s ++ "\" " ++ what), IO.pure(Unit, Unit{}))
        IO.pure(Nat, Nat.add(fails, 1n))

def check.at(+s: String, +r: Scan.Lf, +r2: Scan.Lfs, +fails: Nat) -> IO(Nat):
  do IO<Nat>:
    +q : Machine.Q <- query.lf(s)
    +q0 : Machine.Q <- query.lf2(s, 0)
    +q1 : Machine.Q <- query.lf2(s, 1)
    f1 : Nat <- report(s, one.ok(r, q), "lf: bend=" ++ U32.show(code(r)) ++ "/" ++ U32.show(took.n(r)) ++ "/" ++ H.bits(took.x(r)) ++ " glibc=" ++ show(q), fails)
    f2 : Nat <- report(s, two.ok(r2, 0n, q0), "lf lf (0): bend=" ++ U32.show(lfs.code(r2)) ++ "/" ++ H.bits(lfs.x(r2, 0n)) ++ " glibc=" ++ show(q0), f1)
    report(s, two.ok(r2, 1n, q1), "lf lf (1): bend=" ++ U32.show(lfs.code(r2)) ++ "/" ++ H.bits(lfs.x(r2, 1n)) ++ " glibc=" ++ show(q1), f2)

# (newer: a glibc past 2.42, whose answer differs on hexless texts)
def check(+newer: Bool, +s: String, +fails: Nat) -> IO(Nat):
  +cs = H.codes(s)
  +r = Scan.lf(cs)
  +r2 = Scan.lfs(2n, cs)
  Bool.pick(IO(Nat), Bool.and(newer, hexless(cs)), IO.pure(Nat, fails), check.at(s, r, r2, fails))

def list(ss: List<&2, String>, +newer: Bool, +fails: Nat) -> IO(Nat):
  match ss:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+s, t}:
      do IO<Nat>:
        f : Nat <- check(newer, s, fails)
        list(t, newer, f)

def run(n: Nat, +s: U32, +newer: Bool, +fails: Nat) -> IO(Nat):
  match n:
    case 0n:
      IO.pure(Nat, fails)
    case 1n+p:
      +s1 = next(s)
      +k = U32.to_nat(U32.mod(s1, 13))
      +text = Fmt.string(draw(k, next(s1), []))
      do IO<Nat>:
        f : Nat <- check(newer, text, fails)
        run(p, next(next(s1)), newer, f)

def args2(xs: List<String>) -> List<&2, String>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      x <> args2(t)

def arg(+args: List<&2, String>, n: Nat) -> String:
  Maybe.default(&2, String, List.get(&2, String, args, n), "")

def libc.newer(v: Machine.W) -> Bool:
  match v:
    case Machine.W{+major, +minor}:
      Bool.or(U32.is_lt(2, major), Bool.and(U32.is_eq(major, 2), U32.is_lt(42, minor)))

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = args2(args)
    +count : Nat = U32.to_nat(Maybe.default(&2, U32, U32.read(arg(a, 1n)), 0))
    v : Machine.W <- Machine.libc(0)
    +newer : Bool = libc.newer(v)
    IO.print(Bool.pick(String, newer, "glibc past 2.42: hex runs with no digit (0x.) not compared", "glibc 2.42"))
    +f1 : Nat <- list(odd(), newer, 0n)
    IO.print("odd: " ++ Nat.show(List.length(&2, String, odd())) ++ " texts, " ++ Nat.show(f1) ++ " mismatches")
    +fails : Nat <- run(count, Maybe.default(&2, U32, U32.read(arg(a, 2n)), 1), newer, f1)
    IO.print("scan: " ++ Nat.show(count) ++ " texts, " ++ Nat.show(Nat.sub(fails, f1)) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))

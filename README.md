# bend-libm: glibc's binary64 math functions in Bend, bit for bit

Bend 2 has no binary64. [bend-collections](https://github.com/Giulio2002/bend-collections)'
`src/math/f64.bend` gives it in software (two U32 words; `add`, `sub`,
`mul`, `div`, `sqrt` correctly rounded, as SoftFloat). This library builds
the elementary functions on it, each a port of **glibc 2.42's generic
routine** (`sysdeps/ieee754/dbl-64`), operation for operation and in the
order C evaluates them, so that each answers **the bits glibc answers** on
x86-64, not merely a close number.

That is what it is for: a Bend port of a C or C++ program whose results
are its specification (the Bend port of Spectra, rdataa/AASpectra's `bend`
branch, is checked bit for bit against the Borland engine built for
Linux), where a last bit off in `exp` moves a fit.

| Function | glibc source | Checked |
|---|---|---|
| `Exp.exp` | `e_exp.c`, `e_exp_data.c` (Szabolcs Nagy, from Arm's optimized-routines) | 600,000 arguments, 0 differences |
| `Log.log` | `e_log.c`, `e_log_data.c` (the same) | 600,000 arguments, 0 differences (2.6 million by hand) |
| `Pow.pow` | `e_pow.c`, `e_pow_log_data.c`, `e_exp_data.c` (the same) | 600,000 pairs, 0 differences (2.2 million by hand) |
| `Sin.sin`, `Sin.cos` | `s_sin.c`, `sincostab.c`, `usncs.h`, `branred.c`, `branred.h` (IBM's Accurate Mathematical Library) | 600,000 arguments each, 0 differences (3.2 million each by hand) |
| `Log10.log10` | `e_log10.c` (Sun's fdlibm), on `Log.log` | 600,000 arguments, 0 differences (3.2 million by hand) |
| `Atan.atan` | `s_atan.c`, `atnat.h`, `uatan.tbl` (IBM's Accurate Mathematical Library) | 600,000 arguments, 0 differences (3.2 million by hand) |
| `Erf.erf`, `Erf.erfc` | `s_erf.c` (Sun's fdlibm), on `Exp.exp` | 600,000 arguments each, 0 differences (3.2 million each by hand) |
| `Hypot.hypot` | `e_hypot.c` (Borges' corrected square root; x86-64 has no FMA build of it) | 600,000 pairs, 0 differences (3.2 million by hand) |

For `sqrt`, `floor`, `ceil`, `trunc` and `fmod` the same test compares
bend-collections' F64 with glibc (600,000 inputs per operation in
`nix flake check`, 3.2 million each by hand, 0 differences). `fabs` is
F64.abs, a cleared sign bit; not part of the sweep. These are test results,
not a proof of agreement on all binary64 values.

**Which calls.** A C compiler answers some calls itself: GCC folds a call
whose arguments are all constants (`sqrt(log(2.0))`) with MPFR, correctly
rounded, and `pow(x, -1.0)` to `1.0/x` even at -O0; at -O2 it also makes
`pow(x, 2.0)` `x*x`. A port calls `Pow.pow` where the compiled program
calls `pow`, so it must know how that program was compiled (Spectra's
line-shape test: GCC 15.2, -O0, `-ffp-contract=off`).

## Binary64 transforms

`Fft.bend` adds a pure radix-2 complex transform on top of F64 and Sin,
not a glibc function. A plan stores each stage's increment (two sines a
stage). Pass the
rounded full turn in radians, positive for the positive exponential,
negative for the negative exponential. `Fft.apply(plan, xs)` returns
`None` unless length equals 2^depth. Neither direction divides by N.
`Fft.convolve(forward, backward, xs, ys)` therefore returns N times the
circular convolution.

The transform runs in place on one `Array<Z>`, a cell's real and
imaginary doubles side by side (four words): the input goes in at its
bit-reversed places, every stage's roots are made once a transform into a
second array by the recurrence (their order of rounding is the tree
transform's this replaced), and the stages go two at a time: a pass reads
and writes each cell once for two stages, four cells and four butterflies
a group (the stage of half size 1 goes alone first when the depth is
odd). The butterflies are the old ones, each with its own operands in its
own order; only the order among butterflies that share no cell changed.
Two stages' roots are made in one loop, a root of each a turn (the
outermost stage's beside all the others', which are one root fewer): a
chain waits for its last root, two chains do not wait for each other.
`test/FftSame.bend` holds every answer to the tree transform's bits
(`test/FftOld.bend`) at depths 0 to 14, on drawn doubles, on doubles
half of which are zeros of either sign, and on terms that are all zeros
with signs by the index; a caller's cells also tiled (below) in 4, 16
and 64 rows whatever the depth. Forty-nine planted mistakes, a line each
(a root's rounding reassociated, a first root of (1, -0), a group's wrong
root or cell, a pass too few or too many, a wrong size let through, rows
or chunks in the wrong order, a table's halves swapped, ...), each fail
it (`test/fft-mutants.sh` plants the lines of `test/FftSame.mutants.txt`,
side by side). Two did only once the draws were made for them: the
(1, -0) first root of the outermost stage needed zeros among the draws,
and the (1, -0) first root of an inner stage in a row's table needed
terms all zeros with signs by the index (drawn signs, mostly +0 after a
few sums, hid it).

A caller that makes its terms one by one need not make lists:
`Fft.blank(d)` is 2^d cells of zeros to write the terms in (term i at
cell i), `Fft.apply.cells(plan, zs)` and `Fft.convolve.cells(forward,
backward, xs, ys)` take such arrays and answer `Cells{ok, zs}`, the
answer's term k at cell k (ok false when an array is not of the plan's
2^d cells), `Fft.apply.product(plan, x, y)` is the transform of the
products of two answers' terms, `Fft.filled(plan, list)` puts a kept
list in cells and `Fft.bins(plan, cells)` makes an answer the tree `run`
gives, for a reader that shares it. Their numbers are `apply`'s and
`convolve`'s on the lists of the same terms (the same file checks it).
`run` still answers the spectrum as a tree (`Bins`) for `product` and
`flatten`.

Measured with bendbis's machine doubles and clang -O3 on one thread.
`test/FftLoop.bend` (transforms in place on the same cells), nanoseconds
a butterfly, on four arrays of words as before (16d230e), on one array
(0b1d390) and now, two chains of roots a loop: 8.7, 6.7 and 6.5 at 1024
cells, 9.1, 6.5 and 6.2 at 4096, 9.4, 6.5 and 6.4 at 8192, 9.6, 6.4 and
6.2 at 16,384, 10.1, 6.3 and 6.2 at 65,536 (158 and 85 instructions a
butterfly at 4096, before the roots' change). A 4096-term convolution of lists
(`test/FftBench.bend`, 0.33 ms of it drawing the terms): 8.9 ms as lists
and trees, 1.05 ms on four arrays of words, 0.81 ms on one array. About half of a
butterfly's 27 cycles is the NaN check bendbis's native double
operations make after each operation: the emitted C without those lines
(an experiment, not a build) takes 13 cycles, 3.1 ns. Going chunk by
chunk, which the four arrays needed past 2048 cells, changes no time now
up to 65,536 cells and is gone.

Parallel: `convolve`'s (and `convolve.cells`') two forward transforms,
each with its own cells and roots; and, from 4096 cells on, the
transform itself, tiled. An array has one owner, so the work is cut in
arrays: R rows (4 at 4096 cells, 16 from 8192 on), the row b the terms
b S to (b + 1) S - 1, which are the cells of the same low bits. The
stages of half size below R join rows at the same place in each, with
one root for two whole rows: they go first, two stages a pass over four
arrays, on the rows cut in 4 chunks, a chunk's tiles (a chunk of each
row) one piece of work. The other stages stay inside a row: its cells go
to their bit-reversed places and it runs the passes above with a table
of its own roots, dealt from the stages' chains as they are made; a row
is one piece of work. The butterflies, their operands and their roots
are the one-array transform's, so are the numbers (`FftSame` runs both).
Side by side: the chunks, and beside them the two halves of the rows'
tables (the outermost stage's roots; all the others'); then the rows,
and the four-arrays-into-one of each level but the last. One after the
other: the terms into tiles, the tiles from chunks to rows, the last
four arrays into one (the array given and the array answered have one
owner each), and each chain of roots (the outermost stage's is half of
all the roots: 37 of the 754 microseconds at 16,384 cells that no thread
shortens). `apply.cells.by` and `apply.product.by` take the split
(`Whole{}`, or `Tiled{h, k}`: 4^h rows in 2^k chunks) from a caller that
knows its threads; a program cannot ask how many it has, so `apply.cells`
chooses by the size alone.

Microseconds a transform (`test/fft-threads.sh` on `test/FftLoop.bend`,
the least of 5 runs, an 8-core 16-thread Ryzen 7 3700X; cpu time over
wall time in the last column, at 16 threads):

| cells | one array | 1 thread | 2 | 4 | 8 | 16 | cpu |
|---|---|---|---|---|---|---|---|
| 2048 | 78 | 78 | 78 | 78 | 79 | 79 | 1.0 |
| 4096 | 166 | 171 | 101 | 75 | 90 | 111 | 13.8 |
| 8192 | 362 | 374 | 215 | 138 | 148 | 166 | 13.8 |
| 16,384 | 754 | 783 | 432 | 318 | 287 | 305 | 13.3 |
| 32,768 | 1637 | 1672 | 902 | 664 | 578 | 609 | 10.1 |
| 65,536 | 3469 | 3578 | 1906 | 1359 | 1117 | 1281 | 8.0 |

So 1.6 to 1.8 times faster on 2 threads, 2.2 to 2.6 on 4, 1.8 to 3.1
on 8, 1.5 to 2.7 on 16, and 2 to 4 percent slower on one thread than in
one array (the tiles, tables and rows are copies the one array does not
make; before the roots' two chains a loop the one array took what the
tiled transform takes now). The parallel runs vary by a tenth from run
to run. What bounds the gain is mostly bendbis's scheduler, measured
with loops that touch no memory (a balanced tree of equal leaves, 0.5 ms
of work in all): 2 leaves run 1.25 times faster on any number of
threads, 4 leaves 1.9 times, 8 leaves 3.3 times on 8 threads, 16 leaves
4.6 times, 64 leaves 5.5 times (7 times on 16 threads); the forks cost
whatever the work is (a 64-cell transform tiled in 16 rows: 17
microseconds on one thread, 26 on 2, 47 on 8), so a transform has two
trees of them and no more; 16 leaves of a microsecond gain nothing (of
11 microseconds they do); a tree that is not two halves of the same
shape loses (the tables as one piece beside four chunks: 385
microseconds on 16 threads where two halves take 305); and every thread
spins while it has no work, so the cpu time is the thread count's.
Sixteen chunks instead of 4, or 64 rows, were slower at every size
measured (more small arrays; 64 rows 851 microseconds on one thread at
16,384 cells). The products of `apply.product` are made one after the
other as the terms go into tiles.

The fft check runs the kernel on the module and executes tests for both
signs, scalar and wrong lengths, and circular convolution with a delayed
impulse. That checks examples, not an error bound.

## Which glibc

On x86-64 glibc picks one of several builds of each function when a
program starts (an *ifunc*): the generic one, and ones compiled for FMA
and AVX2, whose `a*b + c` are fused and so differ in rare last bits
(`exp` in 210 of 300,000 arguments, `log` in 5, `sin` in 219, `atan2` in
44; `atan` in 242 of 400,000). This library is the generic build. A C
program whose bits it must match runs with

    GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA

so its glibc picks the generic build too, on any x86-64.

The tables (`ExpTab.bend`, `LogTab.bend`, `PowTab.bend`, `SinTab.bend`,
`Log10Tab.bend`, `AtanTab.bend`, `ErfTab.bend`) are glibc's: `gen/extract.zsh`
cuts their numbers out of glibc's source into `gen/*.txt`, and
`gen/tables.zsh` writes them as Bend with `tools/Table.bend` (each table a
match on the index's bits; `Hex.bend` reads C's hexadecimal floats
exactly, `Dec.bend` its decimal ones as the compiler rounds them).

**NaN.** The software binary64 makes one quiet NaN (`0x7ff80000...`);
x86 keeps a NaN argument's payload and makes `0xfff8...` itself. So a NaN
answer is a NaN, without its sign and payload; every other answer is
glibc's bits.

## Using it

Put it beside your code, with bend-collections beside it:

```python
import Base
import ../bend-collections/src/math/f64.bend as D
import ../bend-libm/Exp.bend as E
import ../bend-libm/Log.bend as L

def main() -> U32:
  D.word_hi(L.log(E.exp(D.one())))   # 1072693248, the high word of 1.0
```

`Hex.bend` reads and writes binary64 as C's hexadecimal floats
(`H.read("0x1.8p-3")`, `H.bits(x)` is `0xHHHHHHHH_LLLLLLLL`).

`Dec.bend` reads decimal text as glibc's `strtod` does (and as GCC folds a
decimal constant): the double nearest the number, ties to even, with
subnormals, overflow to infinity, signed zeros, `inf`, `infinity` and `nan`
in any case. `Dec.parse(s)` is `Some(x)` when all of `s` is one number's
text (`[+-]digits[.digits][(e|E)[+-]digits]`, a digit on either side of
the point; no spaces, no hexadecimal: strtod takes those too) and `None`
otherwise; `Dec.read(s)` is the number or NaN, for constants
(`Dec.read("-1.66666666666664880952546298448555E-01")`). It works the
number out exactly on big naturals (bend-json's `Double.bend`), so it needs
[bend-json](https://github.com/hhefesto/bend-json) beside it too, and its
time grows with the text's length (a 17-digit text is quick; the 770 digits
of a subnormal's exact value take a few milliseconds).

`Dec.strtod(cs)` reads a number at the **start** of a text, as C's
`strtod` does with its end pointer: leading white space, a sign, then the
longest decimal number, C99 hexadecimal number (`0x1.8p3`, rounded to
nearest), `inf`, `infinity`, `nan` or `nan(chars)` (the payload glibc
sets: the low 51 bits of the chars when `strtoull(chars, 0)` reads them
whole). It answers `Got{x, n}`, the number and the count of character
codes taken (0, and +0, when there is no number). `Dec.atof(cs)` is the
number. `Dec.atoi(cs)` is glibc's `atoi`, `(int) strtol(cs, NULL, 10)`, as
the bits of a 32-bit int (strtol holds at `LONG_MAX` and `LONG_MIN`; the
int keeps their low 32 bits). A C string ends at its NUL: cut a NUL and
what follows before calling them.

`Dec.strtof(cs)` is glibc's `strtof`: the same text, rounded once to
binary32 (nearest, ties to even, subnormals, overflow to infinity), the
float answered as its exact double. It is strtod's double rounded again
(`Float32.round`, cvtsd2ss) except where that double is a midpoint of
two floats and not the text's value: no other double lies between two
floats, so only there can the second rounding go the wrong way, and there
the text's exact value is set against the double on big naturals to pick
the side (2^128 - 2^103, the midpoint of `FLT_MAX` and 2^128, included).
A NaN's chars set the low 22 bits of its payload, as glibc's
`strtof_nan` does. `Dec.atoff(cs)` is the number.

`Scan.bend` is glibc 2.42's `sscanf` conversion `%lf`, which is not
`strtod`: after white space and a sign it takes `nan` with an optional
`(chars)`, `inf` or `infinity`, or the longest run that keeps the shape
of a number (`0x` and hex digits, digits, one point, the exponent letter
once a digit came, a sign right after it), fails a run that is only a
sign, only `0x`, or ends in an exponent letter with no digit
(`sscanf("1e", "%lf")` answers 0 where strtod reads 1), and then gives
the run to `Dec.strtod`, failing only when it reads nothing (`0x.` reads
0 and takes 3 codes; glibc 2.44 fails it). `Scan.lf(cs)` is `Eof`,
`Mismatch` or `Took{x, n}` (n: the codes taken, white space included);
`Scan.lfs(k, cs)` is `sscanf(cs, "%lf %lf ...")` with k conversions: the
numbers read, and whether it answers EOF. `Scan.f(cs)` and `Scan.fs(k,
cs)` are `%f`: the same run given to `Dec.strtof`. `Scan.i(cs)` is `%i`
into an int: white space, a sign, then `0x` for base 16, `0b` for base 2
(C23, glibc 2.38 on), a leading 0 for base 8, else base 10, and the
digits of the base; no digit (a lone sign, `0x` or `0b` with none of
its digits after it) fails; the text goes to strtol (held at `LONG_MAX`
and `LONG_MIN`) and the int keeps the low 32 bits: `EofI`, `MismatchI`
or `TookI{v, n}`.

`Fmt.bend` writes a double as `printf`'s `%e`, `%f` and `%g` (and `%E`,
`%F`, `%G`) do, with the flags `- + space # 0`, a width and a precision:
`Fmt.format(Fmt.spec("%9.6g"), x)`. The digits are the exact value's,
rounded once at the precision, a tie to the even digit, as glibc's
`__printf_fp`; `inf`, `nan` and `-nan` as glibc writes them. One glibc
quirk is kept: `%#g` of a number that rounds up from `%f`'s range into
`%e`'s keeps `%f`'s fraction digits (`%#g` of 999999.5 is `1.e+06`).

`Show.bend` writes a double as Haskell does: `Show.show(x)` is GHC's
`show :: Double -> String` (`0.1`, `5.0`, `1.0e-2`, `9.999999999999999e22`
for 1e23, `-0.0`, `NaN`, `Infinity`) and `Show.aeson(x)` is aeson's
`encode (toJSON x)` (`null` for a NaN or an infinity, `1500` for a whole
number, `0.15`, `1.5e-2`); `Show.gfloat(d, x)` is `showGFloat (Just d) x ""`
(`0.43280`, `1.00000e-2`, `1.23457e7` at five; GHC's `roundTo` rounds
the shortest digits half to even, so 0.125 at two is `0.12`);
`Show.ffloat(d, x)` and `Show.efloat(d, x)` are `showFFloat (Just d)`
and `showEFloat (Just d)` (Haskell's `printf "%.<d>f"` and `"%.<d>e"`:
`0.005000` at six, `-0.00`, `1.25e6`). All are
built on `Show.digits(x)`, GHC's
`floatToDigits`: Burger and Dybvig's fewest digits strictly inside x's
rounding interval, the nearest of them, the larger on an exact tie,
subnormals included. Checked against an independent oracle in C on
glibc's exact `printf` and `strtod` (test/hshow.c; 60,000 drawn doubles
and the edge cases, 0 differences; `gfloat` at 0, 2 and 5 decimals on
the same draws and 72 edge and tie cases, 0 differences; `ffloat` at 0,
1, 2 and 6 and `efloat` at 0, 1 and 5 decimals on the same draws and 90
fixed cases, 0 differences, two planted mutants caught).

`Show.digits` takes a short way for a normal number that is a decimal
of few digits, m 10^-k with m below 2^50 and k from 0 to 22 (a datum
typed with up to 15 digits): for k = 0, 1, ... the product x 10^k,
rounded to a whole number m, and the quotient m / 10^k compared with x,
three operations on doubles instead of Burger and Dybvig's big naturals
(`Show.digits.exact`, which every other number still takes). The first k
that passes gives the same digits: below 2^50 at most one decimal of k
places lies in x's rounding interval, and never on its edge. One
thread, vanilla Bend (soft doubles): 46 microseconds a number the exact
way, 6 the short way. AASpectra opening a project and writing its
answer of 23,000 numbers, nearly all of them short (its flake's natives
build, bend-libm 5d96e78 against this): 1.57 s before, 0.59 s now, the
same bytes (the commit that brought the short way says 3.46 s to
0.61 s: that "before" was a build whose Dec lacked its own short way,
not the flake's). Checked: the oracle
above on eight seeds of 10,000 draws with a fifth kind (up to 15 digits
over 10^k, k to 24), 0 differences; `test/ShowShort.bend`, the short
way against the exact way on 320,000 drawn doubles, 0 differences (it
also fails when the short way settles too few to be a test); nine
planted mistakes: eight caught (the limit at 2^53 instead of 2^50 only
by the oracle: 8 differences in 10,000), one that changes nothing (the
first k skipped: a whole number then passes at k = 1 with the same
digits).

`Sse.bend` is binary64 arithmetic as x86-64's SSE2 instructions do it,
NaNs included: F64 answers its canonical NaN, x86 keeps a NaN operand's
bits (the destination's when both are NaN) and makes inf - inf and its
kin the negative "indefinite" NaN, which glibc prints `-nan`. A port of a
C program whose NaNs are printed or compared bit for bit uses
`Sse.add(d, s)` with d the operand GCC put in the destination register
(200,000 operations against inline `addsd`/`subsd`/`mulsd`/`divsd`, 0
differences).

`X87.bend` is a C `long double` quotient stored in a double, as GCC
compiles it on x86-64: `X87.div(x, y)` is `(double)((long double)x /
(long double)y)`, two roundings (to the x87's 64-bit significand, then to
binary64), so it differs from `F64.div` by an ulp when the first rounding
lands on a midpoint between two doubles (about one quotient in 10,000).
Spectra's extrinsic background divides by `long double` factorials this
way. Exact long division with guard and sticky bits; checked against the
machine's `fdivp` (test/x87.c) on 8 million drawn pairs (random finite
numbers, subnormals, zeros, infinities, small integers and n! for n <= 22
as divisors), 0 differences, 786 of them pairs where one rounding would
have been an ulp off; dropping the sticky bit is caught. Rounding the
64-bit tie up instead of to even cannot be: two 53-bit significands never
divide to an exact 65-bit quotient, so that tie never happens.

`Delphi.bend` writes a double as Delphi's SysUtils does (C++Builder's
VCL): `Delphi.float.to.str(x)` is `FloatToStr(x)` (15 significant digits
at most, scientific as `1E15` and `1E-5` from 1E15 up and below 0.0001)
and `Delphi.format.float(d, x)` is `FormatFloat` under `"0."` and d
times `#` (`"0.###"`: a 0 before the point, the decimals that are not
zeros, the point only with a decimal after it), with `NAN`, `INF` and
`-INF`; both as character codes, the decimal separator the point.
`Delphi.float.to.str.f(p, x)` is `FloatToStrF(x, ffGeneral, p, 0)` (the
same style at p digits: scientific from 1E8 up for p = 8), and
`Delphi.format.float.e(d, x)` is `FormatFloat` under `"0."`, d times `0`
and `"E+0"` (d + 1 digits, the decimals' zeros kept, the exponent always
signed: `-1.357012E-3`, `0.000000E+0`).
`Delphi.float.to.str.fixed(p, d, x)` is `FloatToStrF(x, ffFixed, p, d)`
(the digits before the point, 0 when none, and d decimals with their
zeros: `1385.13`, `0.00`) where `Delphi.fixed.fits(p, d, x)`: past p
digits before the point the RTL writes another format. They
stand on `Delphi.decimal` (FloatToDecimal): the value's 18 significant
digits rounded half up on the digits at the precision or at the last
decimal asked, so a tie at the cut goes away from zero
(`FormatFloat("0.####", 0.03125)` is `0.0313`, where `%.4f` gives
`0.0312`). Spectra's dialogs and its Widths box show numbers this way.
**Not checked against Delphi's RTL**, which was not at hand (it scales
the value to an 18-digit integer on the x87 before that rounding; here
the 18 digits are the nearest to the value, which is what that scaling
gives whenever its products are exact): the check below says only that
the Bend and a C transcription of the same rule agree.

**Parallelism.** Each function is a scalar function of one number: it has
no work of its own to split (its steps depend each on the last, as in C).
A caller runs as many of them at once as it has arguments.

## Checks

`nix flake check` runs, with the pinned Bend (2.0.39, from bend-frp) and
its nixpkgs' glibc (2.42):

- **modules**: `bend FILE.bend --check-only` on every module;
- **tables**: `gen/*.txt` cut anew from glibc 2.42's source are the same,
  and `gen/tables.zsh` writes the tables as they are;
- **libm**: `test/Test.bend` against the machine's glibc, in one process
  (a C effect, `test/machine.c`, calls it): for each function, 200,000
  arguments from each of three seeds (the useful range, tiny arguments,
  the edges of glibc's branches, subnormals, and raw bit patterns, so
  infinities and NaN too), every answer compared bit for bit;
- **dec**: `test/DecTest.bend` against the machine's `strtod` (a C effect,
  `test/strtod.c`): 78 odd texts (signs, zeros, `inf` and `nan`, texts
  that are no number, the ends of the range, known hard cases), then
  eight seeds' 4,000 drawn texts each, eight processes side by side:
  random digits with a point and an exponent anywhere in the range, a few
  digits at the range's ends, the exact decimals of random doubles
  (subnormals, the top of the range and past it), of the points halfway
  between neighbours (ties) and of texts a hair above and below those.
  Nine mutants of `Dec.bend` (ties away from zero, a lost sticky bit, the
  subnormal and overflow bounds, too few guard bits, a second point, no
  digit) are each caught.
- **prefix**: `test/PrefixTest.bend` against the machine's `strtod` and
  `atoi` (`test/prefix.c`): 110 fixed texts, then eight seeds' 20,000
  drawn ones: white space, signs, decimal and hexadecimal numbers cut
  short anywhere, `inf`/`nan` words, `nan(...)` payloads (hex, octal,
  decimal, past 2^64, not numbers, unclosed) and a junk tail. The number's
  bits, the count of codes taken and atoi's int must all agree (320,000
  texts by hand, 0 differences).
- **scan**: `test/ScanTest.bend` against the machine's `sscanf`
  (`test/sscanf.c`): 77 odd texts (exponents with no digits, `0x` with and
  without digits, `nan(` unclosed, `infin`, signs, points, white space),
  then 200,000 drawn texts of up to 12 codes from the chars numbers are
  made of; `%lf%n`'s answer, codes taken and bits, and `%lf %lf`'s answer
  and both numbers, must agree (0 differences on glibc 2.42; a later
  glibc, which fails `0x.`, has those texts left out and says so).
- **scanf**: `test/ScanFTest.bend` against the machine's `strtof`,
  `sscanf "%f%n"` and `sscanf "%i%n"` (`test/sscanff.c`): 146 odd texts
  (ScanTest's, ints and longs at and past their ends, `0x`, `0b` and
  octal with and without digits, the float midpoints at the range's ends:
  2^128 - 2^103 and 2^-150, exactly, above, below), then rounds of a
  drawn text and a drawn float's midpoint with its neighbour written
  exactly in decimal and in hexadecimal, a little above and a little
  below (where a second rounding of strtod's double would go wrong):
  strtof's float and codes taken, `%f`'s answer, codes and float, `%i`'s
  answer, codes and int must agree (eight seeds' 20,000 rounds, 1,120,000
  texts, 0 differences on glibc 2.42). `Scan.fs` is not checked apart.
- **fmt**: `test/FmtTest.bend` against the machine's `snprintf`
  (`test/snprintf.c`): 26 directives on 46 values (zeros, ties, carries,
  the edges of `%g`'s styles, infinities and NaNs of both signs, the
  formats Spectra's writers use), then eight seeds' 20,000 drawn
  directive and double pairs (any bit pattern, odd numbers over powers of
  two whose last digit is a 5, decimal texts, powers of ten and their
  neighbours), compared text for text (400,000 by hand, 0 differences).
- **delphi**: `test/DelphiTest.bend` against the same rule written in C
  on glibc's digits (`test/delphi.c`): 104 texts by hand (FloatToStr's two
  styles and their edges, FormatFloat's cut and its ties, zero, the
  signs, NAN and INF; ffGeneral at 8 digits, the scientific FormatFloat
  at 6 decimals and ffFixed at 15 digits and 0, 2 and 6 decimals), 1,600
  fixed values under FloatToStr, FormatFloat of one to six decimals,
  ffGeneral of 1, 8 and 15 digits, the scientific FormatFloat of 0, 3 and
  6 decimals and ffFixed of 0, 2 and 6, then 200,000 drawn ones
  (a mode of the five, any bit pattern, odd
  integers over powers of two whose digits end in a 5, decimal texts,
  powers of ten and their neighbours), 0 differences. It does not say
  that Delphi's RTL gives these texts.

By hand:

    cd test && bend Test.bend -o t && GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA ./t log 1000000 2024
    cd test && bend DecTest.bend -o d && ./d 10000 7919

Each test runs its cases one after another: each asks the C library
through an IO effect, and IO is a sequence (the dec check runs eight seeds
as eight processes instead). Not proved: checked.

## Cubic spline interpolation

`Spline.bend`: `fit(samples, left, right)` takes at least two
`Sample{x, y}` values in strictly increasing x order and an independent
`Natural{}` or `Slope{m}` constraint at either end. It returns `None` on
bad order, nonfinite input, overflowing adjacent spacing or nonfinite
curvatures. `at(spline, x)` uses the right segment at an inner knot and
extends the end cubics outside. Its meaning over the reals is the unique
C² interpolant; floating-point arithmetic can overflow or lose accuracy,
especially on ill-conditioned grids. Fit is linear work: the elimination
and substitution recurrences are ordered. Evaluation walks a balanced
interval index in O(log n); share the result of fit across parallel queries.
The `spline` check exercises a clamped cubic on an irregular grid, a
natural arch, extrapolation and rejected inputs; it is not an error bound.

## Complex 3×3 matrices

`Complex3.M` has three rows of three `Fft.Z` values. These are binary64,
not F32. This fixed-size specialization follows Eigen's complex algorithms
bit for bit, as either of two builds of Eigen for x86-64 computes them
(`Build.bend`): `Packets{}`, Eigen's default there (SSE2: a complex is
one packet), or `Scalar{}`, with `EIGEN_DONT_VECTORIZE` defined before
Eigen's headers. `eigen` and `solve` take the build, last. The two give
other bits (18,596 of 20,000 drawn matrices) in two places: a
reflector's tail over `c0 - beta` (with packets `pdiv_complex`, without
them `std::complex`'s division) and a row of the eigenvectors' product
`U X` (with packets term by term, without them the first term plus the
sum of the other two).

* `Eigen3.eigen(a, build)` returns `Some{Basis{values, vectors}}`, with unit
  eigenvectors in **columns**, sorted along with their eigenvalues by
  nondecreasing magnitude. Over the complex numbers the equation is
  `A V = V diag(values)`. `Schur3` first reduces to Hessenberg form and
  chases the bulge with shifted QR (90 iterations maximum). Repeated
  eigenvalues do not guarantee independent eigenvectors.
* `QR3.solve(a, b, build)` factors `A P = Q R` by column-pivoted Householder QR
  and returns `Some{x}`. Rank deficiency gives a basic least-squares
  solution, **not** a minimum-norm solution. Reflectors and the backsolve
  are ordered; independent systems can be solved in parallel.
* Intended for ordinary-scale inputs. Nonfinite inputs, overflowing
  squared matrix norm, nonconvergence or nonfinite results give `None`.
  There is no balancing or general scaling guarantee. Rescale extreme
  data and check residuals for ill-conditioned systems.
* The `eigen` check tests residuals, ordering, rank loss and rejection,
  plus structural transpose/permutation laws. It does not prove an
  error bound. This check needs no Eigen headers or external solver.
* The `eigen3` check builds `test/eigen3.cpp` on nixpkgs' Eigen (3.4.1)
  twice, with packets and with `EIGEN_DONT_VECTORIZE`, and compares
  200,000 drawn matrices a build (two seeds): entries of four scales,
  real matrices, triangular ones, symmetric ones with real couplings (a
  Hamiltonian's shape), rank 2. Each line has `ComplexEigenSolver`'s
  eigenvalues and eigenvectors and the solution of
  `colPivHouseholderQr().solve(b)`. Eigen 3.4.1 normalizes the
  eigenvectors with `stableNormalize()`; `Eigen3` follows `normalize()`,
  as 3.4.0 and the 3.4.90 that Spectra embeds do, so the check compares
  the eigenvalues and the solutions (0 differences), and the whole lines
  were compared by hand against that 3.4.90 under GCC 15 at -O0 and
  clang 21 at -O2: 0 differences of 20,000 a build.
* A complex over a real is divided as Eigen divides a matrix by a real
  scalar, by the complex `(k, 0)` (`Complex3.over.real`): the shift's
  2x2 block over its norm and an eigenvector over its length. The parts
  are the same as over `k`; a zero part's sign is not (a real matrix's
  complex pair came out conjugated in 4 of 2,500 drawn real matrices
  before this was followed).

## Single-precision binary32 conversions and arithmetic

`Float32.bend`: `to_bits(x)` rounds a binary64 to IEEE-754 binary32 bits
(round-to-nearest-even, subnormals, overflow, signed zero and quieted NaN
payloads matching x86-64 `cvtsd2ss`), `of_bits(w)` widens back to exact
binary64, `round(x) = of_bits(to_bits(x))`, and `add`/`sub`/`mul`/`div`
compute `(double)((float)a op (float)b)` without double rounding. The
`float32` check compares 200,000 random and boundary operations bit for bit
against hardware SSE (`addss`/`subss`/`mulss`/`divss`/`cvtsd2ss`/`cvtss2sd`).
`native(w)` is Bend's own `F32` with the bits `w` (Bend can read an F32's
bits but not make one from them; a NaN comes back as a NaN, not with w's
payload) and `to_f32(x)` is a binary64 rounded to it, for drawing or
anything else F32 is enough for: checked on 200,000 drawn bit patterns
and 14 edges (zeros, subnormals, the largest finite, infinities, NaNs),
0 differences.

## Dense binary64 linear algebra

`Linear.bend`:

* `solve(n, a, b)` and `solve_spd(n, a, b)` solve `A x = b` and compute
  `A⁻¹` by full-pivot Gauss-Jordan elimination on linear `Base.Array`
  storage (no `@unsafe`), rejecting pivots with `|pivot| < 1e-34` (or
  `pivot < 1e-34` for `solve_spd`, matching Numerical Recipes `gaussj`).
* `gaussj(n, a, b)` is that `gaussj` where its C stops: the same pivots
  and operations as `solve_spd`, nothing required to be finite, and at a
  pivot below 1e-34 (`Small`), a column pivoted twice (`Twice`, only
  after a scan of NaNs, which re-pivots on the last row and column) or a
  first scan with no pivot (`Unset`, where the C reads uninitialized
  indices) it returns the matrix and right-hand side as they are then,
  unscrambled only when it ran to the end. Checked: the same bits as
  `solve_spd` where both answer, the state of two stopped matrices (one
  after a row swap) and each stop; three planted mistakes caught.
* `normal_equations(cols, y, w)` builds `(Xᵀ W X, Xᵀ W y)` accumulating
  each entry in exact point order `i = 0..m-1`, four entries a pass
  (`normal_kernel`: it counts the lengths first, a walk of each list, and
  sums lists of one length that way; `normal_kernel_even` is the sums
  alone, for a caller that has counted: each list is written once into
  two `Array<U32>`, its numbers' lo and hi words, and the sums read
  those, since a list a fit shares is read through a count cell a node
  and a pass on six such lists mostly waits for memory;
  `normal_kernel_lists` is those sums on the lists themselves, as they
  were before; `normal_kernel_tree` evaluates the independent lower-triangle and
  right-hand-side entries in parallel balanced binary trees, the same
  numbers, slower at a fit's sizes because each job owns and counts its
  columns: now only the path of lists of several lengths). `test/NormalSame`
  holds `normal_kernel` to the tree's bits for 0 to 11 columns, even and
  ragged; Gauss-Jordan's loops are defs with their state as parameters
  (no closure made a pass). Returns a `Result`: mismatched lengths are
  errors, not truncated dot products. The packed matrix limit for all
  three entry points above and the bounded fit below is 4096 columns
  (2²⁴ entries); this is not a limit on the number of sample points.
* `bounded_linear(cols, y, w, params)` solves active-set bounded weighted
  linear least squares (`Fixed`, `Free`, `Limited`), returning coefficients,
  the fitted curve and the inverse normal matrix's diagonal (zero for
  each fixed or clamped coefficient). A violating column is frozen
  for the remaining passes, as in Spectra2; this is not a general
  box-constrained optimizer. Rejects nonfinite data, bounds and results.
* The `linear` check verifies structural laws under BendTT `--verdict`
  and runs 15 numerical checks, including coefficient variances and an
  order-sensitive cancellation case. It does not prove numerical parity.

`Lsq.bend` is Eigen's least squares on a real matrix of n rows (n >= 4)
and three columns, bit for bit as Eigen 3.4 computes it built for x86-64
(no FMA, no fast-math) in either of `Build.bend`'s two builds:
`Packets{}`, with SSE2's packets of two doubles, or `Scalar{}`, with
`EIGEN_DONT_VECTORIZE` defined before Eigen's headers. `qr`, `solve`
and `fit` take the build, last; the two give other bits in 17,457 of
20,000 drawn cases.

* `qr(a, b, c, build)` is `ColPivHouseholderQR` of the matrix whose columns are
  `a`, `b` and `c` (a `Matrix<double, Dynamic, 3>`): the pivots by the
  updated norms (the first of the greatest), LAPACK's norm downdate, the
  reflectors (`tau`, the essential parts), R's upper triangle and the
  nonzero pivots. `solve(qr, y, build)` is its `solve`: the basic
  solution on the nonzero pivots, zero elsewhere.
* `fit(xs, ys, build)` is the quadratic through n points as Spectra's
  `polynomial_regression_2nd_degree` does it: `[1 x x^2]`'s QR solved for
  `ys`, the standard deviation `sqrt(|y - X c|^2 / (n - 3))` and the
  mean of `ys`; `None` for n <= 3.
* What the vectorization fixes is in the sums: `psum` is Eigen's
  `redux` order (packets of two from the first term on two
  accumulators, the odd packet, low + high, the odd term), which
  `squaredNorm`, `dot` and a reflector's `essential' * bottom` all
  follow; `X * c` goes ((x0 c0) + x1 c1) + x2 c2 by packets of two rows
  and x0 c0 + (x1 c1 + x2 c2) for an odd last row. Without packets a
  sum goes term by term from the first (`ssum`) and every row of
  `X * c` is x0 c0 + (x1 c1 + x2 c2).
* The `lsq` check builds `test/lsq.cpp` on nixpkgs' Eigen (3.4.1) twice,
  with packets and with `EIGEN_DONT_VECTORIZE`, and compares, line by
  line, 400,000 drawn cases a build (two seeds): matrices
  `[1 x x^2]` on grids, drawn, of rank 1 and 2, with zero columns, a
  zero reflector, subnormal squares and steps down to 2^-60 (where the
  pivots drop), and matrices of three drawn columns, free, nearly
  dependent and dependent; each line has the pivots, the three `tau`,
  R and the solution (for `fit`, also the standard deviation and the
  mean). 0 differences; the same lines from the Eigen 3.4.90 that
  Spectra embeds, under GCC 15 at -O0 (20,000 cases a build). Of 43
  mistakes planted in the build with packets 32 are
  caught; the 11 left change nothing a finite input can show (a sum of
  no terms, `<=` against `<` at an exact threshold, a zero's sign, a
  clamp or an update overwritten before its use) but one: the norm kept
  at the last direct computation, which only moves the rank decision on
  a knife edge no drawn case sits on.
* The numbers are meant finite and far from overflow: a NaN comes out
  as IEEE's canonical one, not with x86's payload (`Sse.bend`).

## License

The five modules `Complex3`, `Schur3`, `Eigen3`, `QR3`, `Lsq` use the
[Mozilla Public License 2.0](https://mozilla.org/MPL/2.0/) as indicated
in each file (Eigen's Householder, Jacobi, HessenbergDecomposition,
ComplexSchur, ComplexEigenSolver, ColPivHouseholderQR and Redux). The remaining
library code is
LGPL-2.1-or-later (`LICENSE`), as the glibc code it is a translation of
(`e_exp.c` and `e_log.c` are Copyright (C) 2018-2025 Free Software
Foundation, Inc., and came to glibc from Arm's optimized-routines).

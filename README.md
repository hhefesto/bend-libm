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

More come as the Spectra port needs them (`sin`, `cos`, `atan`, `log10`,
`erf`, `hypot`).

**Which calls.** A C compiler answers some calls itself: GCC folds a call
whose arguments are all constants (`sqrt(log(2.0))`) with MPFR, correctly
rounded, and `pow(x, -1.0)` to `1.0/x` even at -O0; at -O2 it also makes
`pow(x, 2.0)` `x*x`. A port calls `Pow.pow` where the compiled program
calls `pow`, so it must know how that program was compiled (Spectra's
oracle: GCC 15.3, -O0, `-ffp-contract=off`).

## Which glibc

On x86-64 glibc picks one of several builds of each function when a
program starts (an *ifunc*): the generic one, and ones compiled for FMA
and AVX2, whose `a*b + c` are fused and so differ in rare last bits
(`exp` in 210 of 300,000 arguments, `log` in 5, `sin` in 219, `atan2` in
44). This library is the generic build. A C program whose bits it must
match runs with

    GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA

so its glibc picks the generic build too, on any x86-64.

The tables (`ExpTab.bend`, `LogTab.bend`, `PowTab.bend`) are glibc's: `gen/extract.zsh`
cuts their numbers out of glibc's source into `gen/*.txt`, and
`gen/tables.zsh` writes them as Bend with `tools/Table.bend` (each table a
match on the index's bits; `Hex.bend` reads C's hexadecimal floats
exactly).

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

**Parallelism.** Each function is a scalar function of one number: it has
no work of its own to split (its steps depend each on the last, as in C).
A caller runs as many of them at once as it has arguments; on 16 threads a
tree of 2^20 software binary64 operations takes 9 ms against 56 ms on one.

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
  infinities and NaN too), every answer compared bit for bit.

By hand:

    cd test && bend Test.bend -o t && GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA ./t log 1000000 2024

The test runs its arguments one after another: each asks the C library
through an IO effect, and IO is a sequence. Not proved: checked.

## License

LGPL-2.1-or-later (`LICENSE`), as the glibc code it is a translation of
(`e_exp.c` and `e_log.c` are Copyright (C) 2018-2025 Free Software
Foundation, Inc., and came to glibc from Arm's optimized-routines).

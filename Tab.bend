import Base

# The rows of the constant tables (glibc's data files), each number as its
# two 32-bit words. tools/Table.bend writes the tables: a def per table that
# picks a row by the bits of its index with one match, so a lookup costs a
# few comparisons and no table is built at run time.

type R1 is Data:
  R1{ah: U32, al: U32}

type R2 is Data:
  R2{ah: U32, al: U32, bh: U32, bl: U32}

type R3 is Data:
  R3{ah: U32, al: U32, bh: U32, bl: U32, ch: U32, cl: U32}

type R4 is Data:
  R4{ah: U32, al: U32, bh: U32, bl: U32, ch: U32, cl: U32, dh: U32, dl: U32}

type R7 is Data:
  R7{ah: U32, al: U32, bh: U32, bl: U32, ch: U32, cl: U32, dh: U32, dl: U32, eh: U32, el: U32, fh: U32, fl: U32, gh: U32, gl: U32}

# bit j of k
def bit(+k: U32, j: Nat) -> Bool:
  U32.is_ne(U32.and(U32.shrn(k, j), 1), 0)

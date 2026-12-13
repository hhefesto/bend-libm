import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H

def show(m: Maybe<&2, D.F64>) -> String:
  match m:
    case Some{+x}:
      H.bits(x)
    case None{}:
      "None"

def showw(m: Maybe<&2, H.Words>) -> String:
  match m:
    case Some{H.Words{+h, +l}}:
      H.hex8(h) ++ "_" ++ H.hex8(l)
    case None{}:
      "None"

def main() -> IO(Unit):
  do IO<Unit>:
    IO.print(show(H.read("0x1.5bf0a8b145769p+1")))
    IO.print(show(H.read("0x1.999999999999ap-4")))
    IO.print(show(H.read("-0x0.02e055c9a3f6cp-1022")))
    IO.print(show(H.read("+inf")))
    IO.print(show(H.read("-0x0p+0")))
    IO.print(show(H.read("0x1.62e42fefa0000p-8")))
    IO.print(show(H.read("0x1p1009")))
    IO.print(show(H.read("0x1.8p52")))
    IO.print(show(H.read("0x1.8p")))
    IO.print(showw(H.word("0x3c9b3b4f1a88bf6e")))
    IO.print(showw(H.word("0x0")))

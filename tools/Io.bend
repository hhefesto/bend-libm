import Base

# Reading a whole file, for the tools and the tests (dies on an error).

def got(r: File & Result<&1, &1, U32 & String, String>) -> IO(String):
  match r:
    case (f, Fail{e}):
      do IO<String>:
        File.close(f)
        IO.die(String, 1, "cannot read the file")
    case (f, Done{s}):
      do IO<String>:
        File.close(f)
        return s

def sized(r: File & Result<&1, &1, U32 & String, U32>) -> IO(String):
  match r:
    case (f, Fail{e}):
      do IO<String>:
        File.close(f)
        IO.die(String, 1, "cannot size the file")
    case (f, Done{+n}):
      do IO<String>:
        x : File & Result<&1, &1, U32 & String, String> <- File.read(f, n)
        got(x)

def read_file(path: String) -> IO(String):
  do IO<String>:
    f : File <- IO.try(File, File.open(path, "r"))
    r : File & Result<&1, &1, U32 & String, U32> <- File.size(f)
    sized(r)

# the command line as a reusable list
def share(xs: List<String>) -> List<&2, String>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      x <> share(t)

def arg(+args: List<&2, String>, n: Nat) -> String:
  Maybe.default(&2, String, List.get(&2, String, args, n), "")

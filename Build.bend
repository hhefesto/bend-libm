import Base

# How the Eigen whose bits a function follows was built for x86-64 (no
# FMA, no fast-math): with SSE2's packets (two doubles, or one complex),
# Eigen's default there, or with EIGEN_DONT_VECTORIZE defined before its
# headers. The two give other bits wherever a sum's order or a complex
# division differs; the functions that have such a place take the build,
# last.
type Build is Data:
  Packets{}
  Scalar{}

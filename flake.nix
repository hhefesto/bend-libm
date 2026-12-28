{
  description = "bend-libm: glibc's binary64 math functions (exp, log, ...) in Bend, bit for bit, on software binary64";

  inputs = {
    # the pinned Bend (2.0.39), as the other bend-* libraries'
    bend-frp.url = "github:hhefesto/bend-frp";
    nixpkgs.follows = "bend-frp/nixpkgs";
    # software binary64 (src/math/f64.bend), put beside this one
    bend-collections = { url = "github:Giulio2002/bend-collections/4a2821d"; flake = false; };
    # big naturals (Double.bend's db.n), for Dec.bend
    bend-json = { url = "github:hhefesto/bend-json/cc4093c"; flake = false; };
  };

  outputs = inputs@{ self, nixpkgs, bend-frp, ... }:
    let
      system = "x86_64-linux";
      pkgs = nixpkgs.legacyPackages.${system};
      lib = pkgs.lib;
      bend = bend-frp.packages.${system}.bend;
      deps = [ "collections" "json" ];
      modules = [ "Hex" "Tab" "ExpTab" "Exp" "LogTab" "Log" "PowTab" "Pow" "SinTab" "Sin" "Log10Tab" "Log10" "AtanTab" "Atan" "ErfTab" "Erf" "Hypot" "Fft" "Complex3" "Schur3" "Eigen3" "QR3" "Spline" "Dec" "Scan" "Fmt" "Show" "Sse" "X87" "Delphi" "Float32" "Linear" "Build" "Lsq" "tools/Table" ];
      # the functions test/Test.bend compares with the machine's glibc
      functions = [ "exp" "log" "pow" "sin" "cos" "log10" "atan" "erf" "erfc" "hypot" "floor" "ceil" "trunc" "fmod" "sqrt" ];
      seeds = [ "12345" "777" "31337" ];
      inSource = name: tools: script:
        pkgs.runCommand "bend-libm-${name}" { nativeBuildInputs = [ bend ] ++ tools; } ''
          export HOME=$TMPDIR BEND_NO_TELEMETRY=1 LANG=C.UTF-8 LC_ALL=C.UTF-8
          mkdir w
          cp -r ${self} w/bend-libm
          ${lib.concatMapStrings (x: "cp -r ${inputs."bend-${x}"} w/bend-${x}\n") deps}
          chmod -R u+w w
          cd w/bend-libm
          ${script}
          touch $out
        '';
    in {
      # the source, to put beside a Bend program as bend-libm/ (with
      # bend-collections/ beside it, and bend-json/ for Dec.bend)
      packages.${system}.default = pkgs.runCommand "bend-libm" { } ''
        cp -r ${self} $out
        chmod u+w $out
        rm -f $out/flake.nix $out/flake.lock
      '';

      checks.${system} = {
        eigen = inSource "eigen" [ pkgs.clang ] ''
          cd test
          bend EigenTest.bend --verdict > kernel.log 2>&1 &
          p=$!
          bend EigenTest.bend -o eigen-test
          ./eigen-test
          wait "$p" || { cat kernel.log; exit 1; }
          grep -Fx 'ALL PROOFS CHECK' kernel.log
        '';

        spline = inSource "spline" [ pkgs.clang ] ''
          cd test
          bend SplineTest.bend --verdict 2>&1 | tee kernel.log
          grep -Fxq 'ALL PROOFS CHECK' kernel.log
          bend SplineTest.bend -o spline-test
          ./spline-test
        '';

        fft = inSource "fft" [ pkgs.clang ] ''
          cd test
          bend FftTest.bend --verdict 2>&1 | tee kernel.log
          grep -Fxq 'ALL PROOFS CHECK' kernel.log
          bend FftTest.bend -o fft-test
          ./fft-test
          bend FftSame.bend -o fft-same
          ./fft-same
        '';

        # Independent definitions: let Nix schedule one check per module.
        modules = pkgs.linkFarm "bend-libm-modules" (map (m: {
          name = builtins.baseNameOf m;
          path = inSource "check-${builtins.baseNameOf m}" [ ] ''
            set -o pipefail
            cd ${builtins.dirOf m}
            bend ${builtins.baseNameOf m}.bend --check-only 2>&1 | tee m.log
            grep -Fxq 'ALL PROOFS CHECK' m.log
          '';
        }) modules);

        # gen/*.txt are glibc's numbers (cut anew from its source), and the
        # tables are tools/Table.bend's text of them
        tables = inSource "tables" [ pkgs.zsh pkgs.clang pkgs.gnutar pkgs.xz ] ''
          tar xf ${pkgs.glibc.src}
          mkdir fresh && cp gen/*.zsh fresh/
          zsh fresh/extract.zsh $PWD/glibc-*
          for f in gen/*.txt; do cmp $f fresh/$(basename $f); done
          mkdir out
          zsh gen/tables.zsh $PWD/out
          cmp out/ExpTab.bend ExpTab.bend
          cmp out/LogTab.bend LogTab.bend
          cmp out/PowTab.bend PowTab.bend
          cmp out/SinTab.bend SinTab.bend
          cmp out/Log10Tab.bend Log10Tab.bend
          cmp out/AtanTab.bend AtanTab.bend
          cmp out/ErfTab.bend ErfTab.bend
        '';

        # each function against the machine's glibc (its generic routines:
        # the tunable turns off the FMA variants), bit for bit; every
        # function and seed a process of its own, side by side
        libm = inSource "libm" [ pkgs.clang ] ''
          [ "${pkgs.glibc.version}" = 2.42 ]
          (cd test && bend Test.bend -o ../t)
          export GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA
          pids=""
          ${lib.concatMapStrings (f: lib.concatMapStrings (s: ''
            ./t ${f} 200000 ${s} > r-${f}-${s}.log 2>&1 &
            pids="$pids $!"
          '') seeds) functions}
          fail=0
          for p in $pids; do wait $p || fail=1; done
          tail -qn1 r-*.log
          [ $fail = 0 ] || { grep -h MISMATCH r-*.log | head -20; exit 1; }
        '';

        # Dec.parse against the machine's strtod, bit for bit: the odd
        # texts, then eight seeds' draws side by side
        dec = inSource "dec" [ pkgs.clang ] ''
          (cd test && bend DecTest.bend -o ../d)
          pids=""
          for s in 1 2 3 4 5 6 7 8; do
            ./d 4000 $((s * 7919)) > d$s.log 2>&1 &
            pids="$pids $!"
          done
          fail=0
          for p in $pids; do wait $p || fail=1; done
          head -1 d1.log
          tail -qn1 d*.log
          [ $fail = 0 ] || { grep -h MISMATCH d*.log | head -20; exit 1; }
        '';

        # Fmt.format against the machine's snprintf, text for text: the
        # fixed cases, then eight seeds' draws side by side
        fmt = inSource "fmt" [ pkgs.clang ] ''
          (cd test && bend FmtTest.bend -o ../f)
          export GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA LC_ALL=C
          pids=""
          for s in 1 2 3 4 5 6 7 8; do
            ./f 20000 $((s * 104729)) > f$s.log 2>&1 &
            pids="$pids $!"
          done
          fail=0
          for p in $pids; do wait $p || fail=1; done
          head -1 f1.log
          tail -qn1 f*.log
          [ $fail = 0 ] || { grep -h MISMATCH f*.log | head -20; exit 1; }
        '';

        # Show.show, Show.aeson, Show.gfloat (0, 2, 5 decimals), Show.ffloat
        # (0, 1, 2, 6) and Show.efloat (0, 1, 5) against an
        # independent Haskell show in C
        # (test/hshow.c, on glibc's exact printf and strtod): the fixed
        # cases, then four seeds' draws side by side
        show = inSource "show" [ pkgs.clang ] ''
          (cd test && bend ShowTest.bend -o ../s)
          export LC_ALL=C
          pids=""
          for s in 1 2 3 4; do
            ./s 10000 $((s * 7919)) > s$s.log 2>&1 &
            pids="$pids $!"
          done
          fail=0
          for p in $pids; do wait $p || fail=1; done
          head -1 s1.log
          tail -qn1 s*.log
          [ $fail = 0 ] || { grep -h MISMATCH s*.log | head -20; exit 1; }
        '';

        # Show.sig and Show.plain (a number's first digits on doubles)
        # against Fmt's and Dec's exact way on drawn doubles, eight
        # seeds side by side; it fails too when too few were settled
        sig-same = inSource "sig-same" [ pkgs.clang ] ''
          (cd test && bend SigSame.bend -o ../s)
          pids=""
          for s in 1 2 3 4 5 6 7 8; do
            ./s 20000 $((s * 104729)) > s$s.log 2>&1 &
            pids="$pids $!"
          done
          fail=0
          for p in $pids; do wait $p || fail=1; done
          cat s1.log
          tail -qn1 s*.log
          [ $fail = 0 ] || { grep -h MISMATCH s*.log | head -20; exit 1; }
        '';

        # Spline's chain (fit.chain, chain.at) against its tree (fit, at)
        # on drawn samples, ends and queries, bit for bit, eight seeds
        # side by side; it fails too when no case had a spline or all had
        chain-same = inSource "chain-same" [ pkgs.clang ] ''
          (cd test && bend ChainSame.bend -o ../s)
          pids=""
          for s in 1 2 3 4 5 6 7 8; do
            ./s 20000 $((s * 104729)) > s$s.log 2>&1 &
            pids="$pids $!"
          done
          fail=0
          for p in $pids; do wait $p || fail=1; done
          tail -qn1 s*.log
          [ $fail = 0 ] || { grep -h MISMATCH s*.log | head -20; exit 1; }
        '';

        # Show.digits' short way (a decimal of few digits: a product, a
        # rounding and a quotient of doubles) against its exact way (the
        # big naturals) on drawn doubles, four seeds side by side; it
        # fails too when the short way settled too few to be a test
        show-short = inSource "show-short" [ pkgs.clang ] ''
          (cd test && bend ShowShort.bend -o ../s)
          pids=""
          for s in 1 2 3 4; do
            ./s 40000 $((s * 104729)) > s$s.log 2>&1 &
            pids="$pids $!"
          done
          fail=0
          for p in $pids; do wait $p || fail=1; done
          cat s1.log
          tail -qn1 s*.log
          [ $fail = 0 ] || { grep -h MISMATCH s*.log | head -20; exit 1; }
        '';

        # Dec.strtod and Dec.atoi against the machine's strtod and atoi on
        # texts' prefixes: the bits, the codes taken and the int
        prefix = inSource "prefix" [ pkgs.clang ] ''
          (cd test && bend PrefixTest.bend -o ../p)
          pids=""
          for s in 1 2 3 4 5 6 7 8; do
            ./p 20000 $((s * 15485863)) > p$s.log 2>&1 &
            pids="$pids $!"
          done
          fail=0
          for p in $pids; do wait $p || fail=1; done
          head -1 p1.log
          tail -qn1 p*.log
          [ $fail = 0 ] || { grep -h MISMATCH p*.log | head -20; exit 1; }
        '';

        # Sse.add/sub/mul/div against the machine's addsd, subsd, mulsd
        # and divsd (inline assembly), NaN payloads and signs included
        sse = inSource "sse" [ pkgs.clang ] ''
          (cd test && bend SseTest.bend -o ../s)
          ./s 200000 4242
        '';

        # Scan.lf and Scan.lfs against the machine's sscanf "%lf%n" and
        # "%lf %lf"
        scan = inSource "scan" [ pkgs.clang ] ''
          (cd test && bend ScanTest.bend -o ../s)
          ./s 200000 4242
        '';

        # Dec.strtof, Scan.f and Scan.i against the machine's strtof,
        # sscanf "%f%n" and "%i%n", with texts at float midpoints
        scanf = inSource "scanf" [ pkgs.clang ] ''
          (cd test && bend ScanFTest.bend -o ../s)
          ./s 20000 4242
        '';

        # X87.div against the machine's long double division stored in a
        # double (fdivp, then fstpl)
        x87 = inSource "x87" [ pkgs.clang ] ''
          (cd test && bend X87Test.bend -o ../x)
          ./x 200000 4242
        '';

        # Delphi.float.to.str(.f) and Delphi.format.float(.e) against the same
        # rule written in C on glibc's digits (test/delphi.c)
        delphi = inSource "delphi" [ pkgs.clang ] ''
          (cd test && bend DelphiTest.bend -o ../d)
          ./d 200000 4242
        '';

        # Float32 conversions and arithmetic against hardware SSE binary32
        float32 = inSource "float32" [ pkgs.clang ] ''
          bend Float32.bend --verdict > kernel.log 2>&1 &
          p=$!
          (cd test && bend Float32Test.bend -o ../f32)
          ./f32 200000 4242
          wait "$p" || { cat kernel.log; exit 1; }
          grep -Fx 'ALL PROOFS CHECK' kernel.log
        '';

        # Linear: BendTT laws + Gauss-Jordan, parallel normal equations, bounded LS
        linear = inSource "linear" [ pkgs.clang ] ''
          cd test
          bend LinearTest.bend --verdict > kernel.log 2>&1 &
          p=$!
          bend LinearTest.bend -o linear-test
          ./linear-test
          bend NormalSame.bend -o normal-same
          ./normal-same
          wait "$p" || { cat kernel.log; exit 1; }
          grep -Fx 'ALL PROOFS CHECK' kernel.log
        '';

        # Lsq.qr, Lsq.solve and Lsq.fit against Eigen's
        # ColPivHouseholderQR (test/lsq.cpp, the same drawn cases), built
        # for x86-64 with no contraction: with SSE2's packets, and with
        # EIGEN_DONT_VECTORIZE (Build.bend's two builds). The two seeds
        # and the two builds run side by side.
        lsq = inSource "lsq" [ pkgs.clang ] ''
          (cd test && bend LsqTest.bend -o ../l)
          clang++ -std=c++17 -O2 -ffp-contract=off -march=x86-64 -isystem ${pkgs.eigen}/include/eigen3 test/lsq.cpp -o e &
          clang++ -std=c++17 -O2 -ffp-contract=off -march=x86-64 -DEIGEN_DONT_VECTORIZE -isystem ${pkgs.eigen}/include/eigen3 test/lsq.cpp -o es &
          wait
          for seed in 4242 99; do
            ./l 200000 $seed > bend.$seed.txt &
            ./e 200000 $seed > eigen.$seed.txt &
            ./l 200000 $seed scalar > bend.s.$seed.txt &
            ./es 200000 $seed > eigen.s.$seed.txt &
          done
          wait
          for seed in 4242 99; do
            cmp bend.$seed.txt eigen.$seed.txt
            cmp bend.s.$seed.txt eigen.s.$seed.txt
            ! cmp -s eigen.$seed.txt eigen.s.$seed.txt
          done
          echo "lsq: $(wc -l < eigen.99.txt) cases a seed, 2 seeds, 2 builds, the same lines"
        '';

        # Eigen3.eigen and QR3.solve against Eigen's ComplexEigenSolver
        # and ColPivHouseholderQR on a Matrix3cd (test/eigen3.cpp, the
        # same drawn cases), the two builds. nixpkgs' Eigen is 3.4.1,
        # whose eigenvectors are normalized by stableNormalize():
        # Eigen3 follows normalize(), as 3.4.0 and the 3.4.90 that
        # Spectra embeds do, so here the eigenvalues and the solutions
        # are compared (the line's fields 1 to 8 and 27 on); the
        # eigenvectors were compared by hand against that 3.4.90.
        eigen3 = inSource "eigen3" [ pkgs.clang ] ''
          (cd test && bend Eigen3Test.bend -o ../t)
          clang++ -std=c++17 -O2 -ffp-contract=off -march=x86-64 -isystem ${pkgs.eigen}/include/eigen3 test/eigen3.cpp -o e &
          clang++ -std=c++17 -O2 -ffp-contract=off -march=x86-64 -DEIGEN_DONT_VECTORIZE -isystem ${pkgs.eigen}/include/eigen3 test/eigen3.cpp -o es &
          wait
          for seed in 4242 99; do
            ./t 100000 $seed | cut -d' ' -f1-8,27- > bend.$seed.txt &
            ./e 100000 $seed | cut -d' ' -f1-8,27- > eigen.$seed.txt &
            ./t 100000 $seed scalar | cut -d' ' -f1-8,27- > bend.s.$seed.txt &
            ./es 100000 $seed | cut -d' ' -f1-8,27- > eigen.s.$seed.txt &
          done
          wait
          for seed in 4242 99; do
            [ "$(wc -l < eigen.$seed.txt)" = 100000 ]
            cmp bend.$seed.txt eigen.$seed.txt
            cmp bend.s.$seed.txt eigen.s.$seed.txt
            ! cmp -s eigen.$seed.txt eigen.s.$seed.txt
          done
          echo "eigen3: 100000 cases a seed, 2 seeds, 2 builds, the same eigenvalues and solutions"
        '';
      };
    };
}

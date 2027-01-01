# Nine problems in the cubature library and in Cubature.jl

For Steven G. Johnson. These two programs show the nine problems that are fixed on the branch [fixes-for-upstream](https://github.com/stevengj/cubature/compare/master...bnaras:libcubature:fixes-for-upstream). This branch has only these files.

| | Program | Output before the fixes | Output with the fixes |
|---|---|---|---|
| Cubature.jl 1.5.1 | [check.jl](check.jl) | [julia-before.txt](julia-before.txt) | [julia-after.txt](julia-after.txt) |
| C library | [check.c](check.c) | [c-before.txt](c-before.txt) | [c-after.txt](c-after.txt) |

The output is from macOS (Apple silicon) with Julia 1.13.5. For the two outputs with the fixes, clencurt.h was generated again.

## Cubature.jl as it is

```sh
git clone --single-branch -b check-programs https://github.com/bnaras/libcubature check
cd check
julia --project=. -e 'import Pkg; Pkg.add(["Cubature", "Cubature_jll"])'
julia --project=. check.jl
```

Number 7 crashes Julia. It runs in processes of its own, so the program goes on.

## The C library with the fixes

In the folder `check`:

```sh
git clone --single-branch -b fixes-for-upstream https://github.com/bnaras/libcubature fixed
cd fixed
make -B clencurt.h          # needs FFTW (libfftw3l). Without -B, make says "up to date" in a new clone
cc -O2 -I. -o check ../check.c hcubature.c pcubature.c -lm
./check
```

Without the new clencurt.h, only number 1 stays as it was.

## Cubature.jl with the fixed library

In the folder `check/fixed`:

```sh
cc -shared -fPIC -O3 hcubature.c pcubature.c -o libcubature.so
cd ..
```

Then create the file `LocalPreferences.toml` in the folder `check`, with the full path of the library:

```toml
[Cubature_jll]
libcubature_path = "/full/path/to/check/fixed/libcubature.so"
```

`julia --project=. check.jl` now uses this library. Remove the file to go back.

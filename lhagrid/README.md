# hoppet_lhagrid

Reads LHAPDF6 PDF sets (`.info`, `.dat` and `lhapdf.conf`) without LHAPDF. It is a separate library that depends on neither LHAPDF nor the main hoppet library. The CMake option `HOPPET_BUILD_LHAGRID` (default `ON`) controls it, and the targets are `hoppet::hoppet_lhagrid` (shared) and `hoppet::hoppet_lhagrid_static`.

```fortran
use hoppet_lhagrid
type(lhagrid_pdf) :: pdf
call pdf%load('PDF4LHC21_40', 0)          ! set and member
if (pdf%status /= 0) then
  print *, pdf%message
  stop 1
end if
call pdf%eval(x, Q**2, res)               ! res(-6:6): tbar..dbar, g, d..t
as = pdf%alphas(Q**2)
```

Each procedure can also be called as a plain one, for example `call lhagrid_eval(pdf, x, Q**2, res)`. Members are independent objects and can be evaluated from several threads.

## All members at once

For PDF uncertainties, `lhagrid_set` holds all members on one common grid. The position of a point in the grid and its interpolation weights are then worked out only once.

```fortran
type(lhagrid_set) :: set
call set%load('PDF4LHC21_40')
allocate(res(0:set%size-1))
call set%eval_pid(21, x, Q**2, res)                ! the gluon, all members
f3 = set%eval_member_pid(3, 21, x, Q**2)           ! the gluon, member 3
as = set%members(3)%alphas(Q**2)                   ! alpha_s and metadata of member 3
```

All members must have the same knots and flavours; otherwise `status` is `lhagrid_err_unsupported`. Nothing is cached, so evaluation is safe from several threads. A program that asks for one member after the other at the same point should keep the results of `eval_pid` itself.

## Information about sets

`lhagrid_info` holds the metadata without the grid. `lhagrid_pdf` extends it, so a loaded PDF has the same components.

```fortran
type(lhagrid_info) :: info
call info%load('PDF4LHC21_40')            ! the set; add a member number for a member
print *, info%description, info%num_members, info%error_type, info%order_qcd
print *, info%qmin, info%qmax, info%quark_mass(4:6), info%alphas_mz
print *, info%get_string('AnyOtherKey', 'default')
```

The components are listed with the type in `hoppet_lhagrid.f90`. As in LHAPDF, a value is taken from the member's header, then from the set's `.info` file, then from `lhapdf.conf`.

## Where sets are looked for

The environment variables are LHAPDF's, with the same rules:

- `LHAPDF_DATA_PATH` is a list of directories separated by colons. `LHAPATH` is used only if `LHAPDF_DATA_PATH` is not set.
- The default directories `/usr/share/LHAPDF` and `/usr/local/share/LHAPDF` come last. A list ending in `::` leaves them out.

LHAPDF's own default is its installation directory. If that is somewhere else, set `LHAPDF_DATA_PATH`. `lhagrid_data_path()` returns the list in use.

## C interface

`hoppet_lhagrid.h` declares plain C functions for use from C and C++.

## What is supported

- Format `lhagrid1` with any number of Q subgrids, all with the same x knots and flavours
- Interpolator `logcubic` and extrapolator `continuation`, LHAPDF's defaults
- `ForcePositive`
- alpha_s of type `ipol`. For other types `has_alphas()` is false and the value is NaN.

A set that needs anything else fails to load with a message.

## Tests and benchmark

| Program | Needs LHAPDF | Purpose |
|---|---|---|
| `test_lhagrid` | no | Synthetic sets with known values, broken files, metadata, environment variables, threads |
| `test_lhagrid_c` | no | The C interface |
| `compare_lhapdf [-a] [SET...]` | yes | PDFs, alpha_s, metadata and search path against LHAPDF; `-a` tests all members |
| `compare_hoppet_only READER [SET...]` | yes | Sets read by `read_hoppet_only`, a program without LHAPDF, against LHAPDF: grid values, alpha_s and filled hoppet tables |
| `bench_lhagrid [SET] [MEMBERS]` | yes | Loading, evaluation and filling a hoppet table, with and without LHAPDF |

All but the benchmark run in `ctest`, the comparisons only if LHAPDF is found.

In LHAPDF 6.5.6 the Fortran routine `lhapdf_xfxq2_stdpartons` ignores its member argument and uses the active member. Call `initpdfm(nset, member)` first, as these programs do.

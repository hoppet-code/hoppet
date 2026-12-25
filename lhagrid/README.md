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

All members must have the same knots and flavours; otherwise `status` is `lhagrid_err_unsupported`. Nothing is cached, so evaluation is safe from several threads.

### One member after the other

Some programs, such as event generators with PDF variations, ask for one member after the other at the same points. For them, `lhagrid_cache` keeps the results of the latest points. The first request for a point evaluates all members, and the others are looked up.

```fortran
type(lhagrid_set), target :: set
type(lhagrid_cache) :: cache
call set%load('PDF4LHC21_40')
call cache%init(set, 1024)                         ! keep at least 1024 points (the default)
f3 = cache%eval_pid(3, 21, x, Q**2)                ! the gluon, member 3
as = cache%alphas(3, Q**2)                         ! alpha_s, member 3
```

- The results do not depend on the order of the requests, but the speed does. The cache is a list in which each member continues where it found its last point, so it is fast if the members go through the points in the same order.
- Keep more points than there are between a request from one member and the same request from the last member. A point that has dropped out of the list is evaluated again for all members, which costs more than using no cache.
- Evaluation changes the cache, so each thread needs its own. They can share one set. With one cache for several threads, results are silently wrong: 2 threads gave 139,000 wrong values in half a second.
- The set must stay in place while the cache is used. After loading the set again, call `init` again.
- alpha_s is kept only if all members have the same table of it. Otherwise it is interpolated for each member.

### Threads

- Load sets in one thread. Loading is not thread-safe.
- Loaded sets and members are only read, so any number of threads can evaluate them.
- Each thread needs its own cache. A cache takes 8 bytes for each member and point, about 0.8 MB for 101 members and 1024 points.

With one cache per thread, Sherpa's PDF lookups ran 3.9 times faster on 4 cores and 5.8 times faster on 6 (41 members, Core Ultra 7 255H). A second thread needs about 1 MB more memory, because the grids are shared.

### Several processes

Processes on one machine, for example with MPI, can share the grids, which take most of the memory of a set. The library neither uses MPI nor creates shared memory: the caller provides the memory, and one process fills it.

```fortran
real(dp), pointer, contiguous :: c(:)              ! memory that all processes see
call set%load_info('PDF4LHC21_40')                 ! all: metadata, knots and alpha_s, no grids
n = set%grid_size()                                ! all: how many real(dp) are needed (int64)
! ... all: get the same shared memory for c(1:n) ...
if (rank == 0) call set%fill(c)                    ! one: read the grids into it
! ... the others wait, and learn whether set%status was 0 ...
call set%use_grid(c)                               ! all: evaluate the grids in c
```

- Until `use_grid` is called, PDFs are NaN. alpha_s works from the start.
- `fill` also checks that all members have the same knots and flavours. If its `status` is not 0, no process may use the memory.
- Only `fill` writes, so the other processes can map the memory read-only. It must stay in place as long as the set is used.
- Caches work as usual, with at least one for each process.

In C, the functions are `hoppet_lhagrid_set_open_info`, `_set_grid_size`, `_set_fill` and `_set_use_grid`. Sherpa's HOPPET interface is an example with MPI. With 101 members, each additional Sherpa process took about 60 MB instead of 370 MB.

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

# faer-fast changelog

Changes made in faer-fast compared with its upstream faer base. For upstream changes, see
[`CHANGELOG.md`](CHANGELOG.md), which is kept as upstream wrote it.

## Version scheme

`patch = upstream_patch × 100 + fork_revision`. The major and minor numbers follow upstream.

| faer-fast | Upstream base | Fork revision |
|---|---|---|
| 0.24.401 | faer 0.24.4 (tag `faer-v0.24.4`, `0539947`) | 1 |

When upstream releases a new version, the fork changes are rebased onto it. The release that
follows has fork revision 1 on the new base, for example 0.24.501 for upstream 0.24.5 or 0.25.1
for upstream 0.25.0.

## Unreleased

### Fixed

- **An `LltNumericPlan` is now checked against the symbolic analysis that uses it.**
  `factorize_numeric_llt_with_plan` checked only the number of values and the dimension. A plan
  built by another analysis of the same size (another ordering, another pattern, or the other
  factorization kind) could return `Ok` with a factor that does not solve the system, report a
  non-positive pivot for a positive definite matrix, or panic inside a numeric kernel.
  - The call now panics before writing the factor unless the analysis has the same structural
    fingerprint as the one that built the plan: factorization kind, analysed entry count,
    permutation and factor structure. Repeating an identical analysis gives the same fingerprint,
    so such a plan is still accepted.
  - The fingerprint is computed once in `factorize_symbolic_cholesky`, in one pass over the
    permutation and factor structure. Each refactorization compares one `u64`. There is no public
    API change, and factors are unchanged.
  - Still the caller's responsibility, as for `factorize_numeric_llt`: the pattern given to
    `llt_numeric_plan` must be covered by the analysed pattern.

## 0.24.401 (2026-12-03)

Upstream base: faer 0.24.4.

### Added

All additions are in `faer::sparse::linalg::cholesky`.

- **Pre-permuted LLT numeric plan.** This is for repeated sparse SPD refactorization with a fixed
  pattern, real scalar types only.
  - `SymbolicCholesky::llt_numeric_plan` runs faer's own permute or adjoint routine once on
    position-valued inputs. It records the permuted factorization-side structure of the input
    pattern and the source position of each value.
  - `SymbolicCholesky::factorize_numeric_llt_with_plan` and
    `factorize_numeric_llt_with_plan_scratch` then only gather the values before calling the
    simplicial or supernodal numeric LLT. The factorization receives the same structure and values
    as `factorize_numeric_llt`, so the factor is **bitwise identical**.
  - `faer/tests/faer_fast_llt_plan.rs` checks that factors and solves are bitwise equal to
    `factorize_numeric_llt`, simplicial and supernodal, with AMD and identity orderings, on both
    storage sides and across refactorizations of new values. It also checks the opt-in solve path
    below. The test needs only `std,sparse-linalg`, so it runs in the tested configuration.
  - The plan removes the per-call permutation of the input from each refactorization. No
    performance figure is claimed here; timings depend on the pattern and the host.
- **Opt-in small-supernode solve for one right-hand side.**
  - `set_small_rhs_fast_path(bool)` is a process-wide switch and is off by default.
  - When it is on, supernodal LLT `L` and `Lᵀ` solves with one right-hand side use scalar loops
    for supernodes of at most `SMALL_SUPERNODE_MAX` (16) columns. Larger supernodes still use the
    dense triangular-solve and matmul dispatch.
  - The summation order differs from faer's dense dispatch, so the last bits of a solution may
    differ when the switch is on. Results with the switch off are unchanged.

### Packaging

- The crate is published as `faer-fast`. The library target is still named `faer`, so it is
  imported as `faer` and upstream code, tests, and doctests compile unchanged.
- The crate uses `faer-traits` 0.24.0 unmodified from crates.io, the same release that upstream
  faer 0.24.4 resolves to. The `faer-traits` directory in this tree differs from the published
  0.24.0 only in an upstream 32-bit build fix (commit `6ccbd1b`, unreleased upstream). That fix
  removes pointer-width gates and compile-time assertions and does not change 64-bit code. The
  directory is kept for rebasing but is not built.
- Only the `faer` directory is a workspace member. `faer-traits`, `faer-macros`, `faer-ffi`, and
  the no-std test are kept unmodified apart from dependency renames and are not published from
  this repository.
- `Cargo.lock` pins `private-gemm-x86` 0.1.22, because upstream's lock has the yanked 0.1.20.
  The dependencies the library itself uses are pinned to the versions in CLB's downstream
  qualification lockfile, except `once_cell` (1.19.0 here, 1.21.4 there). A dev-dependency
  constraint holds it at 1.19, and it does no numerical work.
- The vendored `openssl-sys` dev-dependency, which only upstream's `bench_sparse` example needs
  through `curl`, is now Unix-only. On Windows `curl` uses schannel, and building OpenSSL from
  source needs a full Perl. Library code and the published crate are unaffected.
- Upstream's GitHub-hosted workflows were replaced with CI and release workflows that run only on
  CLB self-hosted runners. These build with `--locked`, without `rayon` or `nightly`.
- Added a fork notice to `README.md`, plus `NOTICE.md` and a fork copyright line in `LICENSE`.
  Upstream's copyright notices and `COPYING.*` files are kept.

### Disclosure

The fork changes were developed with LLM assistance (Claude), as their commit messages state.

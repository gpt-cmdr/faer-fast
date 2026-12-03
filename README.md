# faer-fast

[![crate](https://img.shields.io/crates/v/faer-fast.svg)](https://crates.io/crates/faer-fast)
[![documentation](https://docs.rs/faer-fast/badge.svg)](https://docs.rs/faer-fast)

`faer-fast` is a maintained fork of [faer](https://codeberg.org/sarah-quinones/faer), the
pure-Rust linear algebra library by sarah quiñones. It is faer with a small set of additions for
repeated sparse refactorization on a fixed sparsity pattern. Everything else is upstream faer.
Credit for the library belongs to its author.

## Why this fork exists

CLB Engineering Corporation maintains this fork for its HEC-RAS solver work. We develop with AI
assistance. The upstream maintainer does not accept AI-assisted contributions to faer. The
maintainer stated this publicly when closing
[faer PR #333](https://codeberg.org/sarah-quinones/faer/pulls/333#issuecomment-26112827), and
[PR #332](https://codeberg.org/sarah-quinones/faer/pulls/332) was closed for the same reason. We
respect that decision. Our changes are therefore published here, under faer's MIT licence, and
are not proposed upstream.

- **Upstream tracking.** Each upstream faer release is reviewed and our changes are rebased onto
  it. The upstream base of every release is recorded in
  [`CHANGELOG-faer-fast.md`](CHANGELOG-faer-fast.md) and in the crate's
  `package.metadata.faer-fast`.
- **Support.** Report problems with faer-fast at
  <https://github.com/gpt-cmdr/faer-fast/issues>, not to the upstream project. The faer author
  does not review, endorse, or support this fork.

## Using it

The library keeps the name `faer`, so code written for faer works unchanged. Rename the
dependency in `Cargo.toml`:

```toml
[dependencies]
faer = { package = "faer-fast", version = "0.24.401", default-features = false, features = ["std", "sparse-linalg"] }
```

If another crate in your graph depends on upstream `faer`, Cargo builds both crates and their
types are distinct. To give that crate faer-fast as well, point `faer` at a faer-fast checkout
with a `[patch.crates-io]` entry.

### Versions

The patch number encodes the upstream base and the fork revision:
`patch = upstream_patch × 100 + fork_revision`. **0.24.401** is upstream **0.24.4**, fork
revision **1**. A fork-only fix to it would be 0.24.402, and a rebase onto upstream 0.24.5 would
start at 0.24.501. Normal Cargo caret requirements (`"0.24.401"`) follow both kinds of update
within 0.24. A new upstream minor release, such as 0.25, becomes a new faer-fast minor release.

### What is added

These are the fork-specific APIs in `faer::sparse::linalg::cholesky`. See
[`CHANGELOG-faer-fast.md`](CHANGELOG-faer-fast.md) for details.

- `SymbolicCholesky::llt_numeric_plan`, `factorize_numeric_llt_with_plan` and
  `factorize_numeric_llt_with_plan_scratch` precompute the permuted structure of a fixed input
  pattern once. Each refactorization then only gathers values. The factor is bitwise identical to
  `factorize_numeric_llt`.
- `set_small_rhs_fast_path` is an opt-in, default-off scalar solve for one right-hand side on
  small supernodes.

### Tested configuration

CI builds with `--locked` on Linux and Windows x86_64. It tests the `std,sparse-linalg` feature
set, which is the one used by the fork's own downstream projects, and the default features
without `rayon`. The `nightly` and `rayon` features are left as upstream provides them but are not
part of the tested configuration. `nightly` enables AVX-512 kernels, which can change the last
bits of results between AVX-512 and non-AVX-512 hosts.

## Licence

MIT, as for upstream faer. See [`LICENSE`](LICENSE) and [`NOTICE.md`](NOTICE.md). The upstream
copyright is kept; the fork's changes are Copyright (c) 2026 William M. Katzenmeyer.

---

# Upstream faer README

The text below is upstream faer's README, unchanged. Its links point to the upstream project.

<p align="center">
  <img src="https://faer.veganb.tw/faer-logo-color.png" alt="faer logo"/ width="25%">
</p>

# faer

[![documentation](https://docs.rs/faer/badge.svg)](https://docs.rs/faer)
[![crate](https://img.shields.io/crates/v/faer.svg)](https://crates.io/crates/faer)

`faer` is a rust crate that implements low level linear algebra routines and a high level wrapper for ease of use, in pure rust.
the aim is to provide a fully featured library for linear algebra with focus on portability, correctness, and performance.

see the [official website](https://faer.veganb.tw) and the [docs.rs](https://docs.rs/faer/latest/faer) documentation for code examples and usage instructions.

questions about using the library, contributing, and future directions can be discussed in the [zulip server](https://faer.zulipchat.com).

# contributing

if you'd like to contribute to `faer`, check out the list of "good first issue"
issues. these are all (or should be) issues that are suitable for getting
started, and they generally include a detailed set of instructions for what to
do. please ask questions on the zulip server or the issue itself if anything
is unclear!

# minimum supported rust version

the current msrv is rust 1.84.0.

# benchmarks

see [the benchmark page](https://faer.veganb.tw/benchmarks/) on the main website.


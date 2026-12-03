# Notices

## faer-fast

faer-fast is a fork of **faer**, the pure-Rust linear algebra library written by
sarah quiñones el kazdadi.

- Upstream project: <https://codeberg.org/sarah-quinones/faer> (GitHub mirror:
  <https://github.com/sarah-quinones/faer-rs>)
- Upstream crate: [`faer`](https://crates.io/crates/faer)
- Fork base: tag `faer-v0.24.4`, commit `0539947ffb757a739d7e703a7d2fa0c792a909c1`

Nearly all of the code in this repository is upstream faer, and its copyright stays with its
author. The changes made in this fork, listed in
`CHANGELOG-faer-fast.md` (in the repository), are Copyright (c) 2026 William M.
Katzenmeyer. They are published under the same MIT licence as faer; see `LICENSE`.

faer-fast is maintained independently by CLB Engineering Corporation. The faer author does not
review, endorse, or support it. Please report faer-fast problems to
<https://github.com/gpt-cmdr/faer-fast/issues>, not to the upstream project.

## Licences of included material

| Notice | Licence | File |
|---|---|---|
| faer, and the faer-fast changes | MIT | `LICENSE` |
| Eigen notice, as shipped by upstream faer | MPL-2.0 | `COPYING.EIGEN.MPL2` |
| LAPACK notice, as shipped by upstream faer | BSD-3-Clause | `COPYING.LAPACK.BSD` |
| SuiteSparse AMD notice, as shipped by upstream faer | BSD-3-Clause | `COPYING.SUITE_SPARSE.AMD.BSD` |
| SuiteSparse COLAMD notice, as shipped by upstream faer | BSD-3-Clause | `COPYING.SUITE_SPARSE.COLAMD.BSD` |

The `COPYING.*` files come unchanged from upstream faer. They are in the `faer` directory of the
repository and at the top of the published `faer-fast` crate, together with `LICENSE` and this
notice.

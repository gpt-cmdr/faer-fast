//! faer-fast: tests of the pre-permuted LLT numeric plan and the opt-in one-right-hand-side
//! small-supernode solve path (`faer::sparse::linalg::cholesky`).
//!
//! These use only the public API and need no optional feature beyond `sparse-linalg`, so they
//! run in faer-fast's tested configuration (`--no-default-features --features
//! std,sparse-linalg`, without `rayon`).

#![allow(non_snake_case)]

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::llt::factor::LltRegularization;
use faer::sparse::linalg::SupernodalThreshold;
use faer::sparse::linalg::cholesky::{
	CholeskySymbolicParams, SymbolicCholesky, SymbolicCholeskyRaw,
	SymmetricOrdering, factorize_symbolic_cholesky, set_small_rhs_fast_path,
	small_rhs_fast_path,
};
use faer::sparse::{SparseColMat, SparseColMatRef, Triplet};
use faer::{Conj, Mat, Par, Side};

/// SPD 5-point operator on an `nx` by `ny` grid with a scrambled numbering, stored as one
/// triangle (`side`). Values depend on `seed` so refactorizations see different numbers on the
/// same pattern.
fn grid_spd(
	nx: usize,
	ny: usize,
	side: Side,
	seed: u64,
) -> SparseColMat<usize, f64> {
	let n = nx * ny;
	// A bijective scramble of 0..n, so the input is not in a fill-friendly order.
	let mut stride = 7919 % n.max(2);
	while gcd(stride, n) != 1 {
		stride += 1;
	}
	let id = |i: usize, j: usize| ((i + nx * j) * stride) % n;
	let w = |a: usize, b: usize| {
		let h = (a as u64)
			.wrapping_mul(0x9E37_79B9_7F4A_7C15)
			.wrapping_add((b as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F))
			.wrapping_add(seed.wrapping_mul(0x1656_67B1_9E37_79F9));
		1.0 + ((h >> 11) % 1000) as f64 / 1000.0
	};
	let mut diag = vec![1e-3; n];
	let mut trip = Vec::new();
	for j in 0..ny {
		for i in 0..nx {
			let a = id(i, j);
			for (ii, jj) in [(i + 1, j), (i, j + 1)] {
				if ii < nx && jj < ny {
					let b = id(ii, jj);
					let c = w(a.min(b), a.max(b));
					diag[a] += c;
					diag[b] += c;
					let (r, col) = match side {
						Side::Upper => (a.min(b), a.max(b)),
						Side::Lower => (a.max(b), a.min(b)),
					};
					trip.push(Triplet::new(r, col, -c));
				}
			}
		}
	}
	for (k, d) in diag.into_iter().enumerate() {
		trip.push(Triplet::new(k, k, d));
	}
	SparseColMat::try_new_from_triplets(n, n, &trip).unwrap()
}

fn gcd(a: usize, b: usize) -> usize {
	if b == 0 { a } else { gcd(b, a % b) }
}

fn symbolic(
	A: SparseColMatRef<'_, usize, f64>,
	side: Side,
	ordering: SymmetricOrdering<'_, usize>,
	threshold: SupernodalThreshold,
) -> SymbolicCholesky<usize> {
	factorize_symbolic_cholesky(
		A.symbolic(),
		side,
		ordering,
		CholeskySymbolicParams {
			supernodal_flop_ratio_threshold: threshold,
			..Default::default()
		},
	)
	.unwrap()
}

fn factor_direct(
	sym: &SymbolicCholesky<usize>,
	A: SparseColMatRef<'_, usize, f64>,
	side: Side,
) -> Vec<f64> {
	let mut L = vec![0.0; sym.len_val()];
	let mut mem = MemBuffer::new(
		sym.factorize_numeric_llt_scratch::<f64>(Par::Seq, Default::default()),
	);
	sym.factorize_numeric_llt(
		&mut L,
		A,
		side,
		LltRegularization::default(),
		Par::Seq,
		MemStack::new(&mut mem),
		Default::default(),
	)
	.unwrap();
	L
}

fn factor_plan(
	sym: &SymbolicCholesky<usize>,
	values: &[f64],
	plan: &faer::sparse::linalg::cholesky::LltNumericPlan<usize>,
) -> Vec<f64> {
	let mut L = vec![0.0; sym.len_val()];
	let mut mem =
		MemBuffer::new(sym.factorize_numeric_llt_with_plan_scratch::<f64>(
			Par::Seq,
			Default::default(),
		));
	sym.factorize_numeric_llt_with_plan(
		&mut L,
		values,
		plan,
		LltRegularization::default(),
		Par::Seq,
		MemStack::new(&mut mem),
		Default::default(),
	)
	.unwrap();
	L
}

fn solve(sym: &SymbolicCholesky<usize>, L: &[f64], rhs: &Mat<f64>) -> Mat<f64> {
	let llt = faer::sparse::linalg::cholesky::LltRef::new(sym, L);
	let mut x = rhs.clone();
	let mut mem = MemBuffer::new(
		sym.solve_in_place_scratch::<f64>(rhs.ncols(), Par::Seq),
	);
	llt.solve_in_place_with_conj(
		Conj::No,
		x.as_mut(),
		Par::Seq,
		MemStack::new(&mut mem),
	);
	x
}

fn bits(v: &[f64]) -> Vec<u64> {
	v.iter().map(|x| x.to_bits()).collect()
}

fn mat_bits(m: &Mat<f64>) -> Vec<u64> {
	let mut out = Vec::with_capacity(m.nrows() * m.ncols());
	for j in 0..m.ncols() {
		for i in 0..m.nrows() {
			out.push(m[(i, j)].to_bits());
		}
	}
	out
}

fn rhs(n: usize, k: usize) -> Mat<f64> {
	Mat::from_fn(n, k, |i, j| ((i * 31 + j * 17) % 13) as f64 - 6.0)
}

fn is_supernodal(sym: &SymbolicCholesky<usize>) -> bool {
	matches!(sym.raw(), SymbolicCholeskyRaw::Supernodal(_))
}

/// The plan factor, and solves with it, are bitwise identical to `factorize_numeric_llt`, on
/// both sides, with and without a fill-reducing permutation, simplicial and supernodal, and
/// across refactorizations of new values on the same pattern.
fn check_plan_bitwise() {
	let cases = [(3usize, 4usize), (21, 21), (40, 37)];
	for (nx, ny) in cases {
		for side in [Side::Lower, Side::Upper] {
			for threshold in [
				SupernodalThreshold::FORCE_SIMPLICIAL,
				SupernodalThreshold::FORCE_SUPERNODAL,
			] {
				for amd in [true, false] {
					// Upstream's symbolic analysis with `SymmetricOrdering::Identity` reads the
					// input as the upper triangle whatever `side` says, so the
					// no-permutation case is checked with upper storage only.
					if !amd && side == Side::Lower {
						continue;
					}
					let A0 = grid_spd(nx, ny, side, 0);
					let ordering = if amd {
						SymmetricOrdering::Amd
					} else {
						SymmetricOrdering::Identity
					};
					let sym = symbolic(A0.as_ref(), side, ordering, threshold);
					assert_eq!(
						is_supernodal(&sym),
						threshold == SupernodalThreshold::FORCE_SUPERNODAL,
						"threshold not honoured"
					);
					let plan = sym.llt_numeric_plan(A0.symbolic(), side);
					assert_eq!(plan.input_len(), A0.val().len());
					for seed in 0..3u64 {
						let A = grid_spd(nx, ny, side, seed);
						assert_eq!(
							A.symbolic().row_idx(),
							A0.symbolic().row_idx(),
							"pattern changed"
						);
						let L_direct = factor_direct(&sym, A.as_ref(), side);
						let L_plan = factor_plan(&sym, A.val(), &plan);
						assert_eq!(
							bits(&L_direct),
							bits(&L_plan),
							"factor differs: {nx}x{ny} {side:?} supernodal={} amd={amd} seed={seed}",
							is_supernodal(&sym)
						);
						for k in [1usize, 3] {
							let b = rhs(nx * ny, k);
							assert_eq!(
								mat_bits(&solve(&sym, &L_direct, &b)),
								mat_bits(&solve(&sym, &L_plan, &b))
							);
						}
					}
				}
			}
		}
	}
}

/// The opt-in one-RHS path solves the same system to rounding accuracy, applies only when
/// switched on, and leaves results bitwise unchanged once switched off again.
fn check_small_rhs_fast_path() {
	assert!(!small_rhs_fast_path(), "fast path must default to off");
	let (nx, ny) = (30usize, 30usize);
	let n = nx * ny;
	let A = grid_spd(nx, ny, Side::Lower, 7);
	let sym = symbolic(
		A.as_ref(),
		Side::Lower,
		SymmetricOrdering::Amd,
		SupernodalThreshold::FORCE_SUPERNODAL,
	);
	assert!(is_supernodal(&sym));
	let L = factor_direct(&sym, A.as_ref(), Side::Lower);
	let b = rhs(n, 1);
	let x_off = solve(&sym, &L, &b);

	set_small_rhs_fast_path(true);
	let x_on = solve(&sym, &L, &b);
	let x_on_3 = solve(&sym, &L, &rhs(n, 3));
	set_small_rhs_fast_path(false);
	assert!(!small_rhs_fast_path());

	let scale = (0..n).map(|i| x_off[(i, 0)].abs()).fold(0.0f64, f64::max);
	for i in 0..n {
		let d = (x_on[(i, 0)] - x_off[(i, 0)]).abs();
		assert!(
			d <= 1e-12 * scale,
			"row {i}: {} vs {}",
			x_on[(i, 0)],
			x_off[(i, 0)]
		);
	}
	// More than one right-hand side never takes the fast path.
	set_small_rhs_fast_path(false);
	assert_eq!(mat_bits(&x_on_3), mat_bits(&solve(&sym, &L, &rhs(n, 3))));
	// Switched off again: bitwise the default path.
	assert_eq!(mat_bits(&x_off), mat_bits(&solve(&sym, &L, &b)));
}

// One test function: `set_small_rhs_fast_path` is process-wide, so the checks run in sequence.
#[test]
fn faer_fast_llt_plan_and_small_rhs() {
	check_plan_bitwise();
	check_small_rhs_fast_path();
}

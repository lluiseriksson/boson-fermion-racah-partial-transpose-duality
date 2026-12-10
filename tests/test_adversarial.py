"""
Layer 3: Adversarial Pytest Verification Suite for ARR-2026-4BE8FD7SB68DC9Q1.
Independent numerical full-matrix eigenvalues, convex QP/LP cross-checks,
edge cases (d = k, r = 1, k - r = 4 vs 5, (4,2) exception), and Lean source integrity.
"""

import math
import re
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import linprog, minimize

import verify_boson_fermion_racah_duality as v

ROOT = Path(__file__).resolve().parent.parent


def _build_bosonic_P_sym_matrix(d, k, r):
    """Independent dense construction of P_{Sym^k} on Sym^r(C^d) x Sym^{k-r}(C^d)."""
    import itertools

    basisA = list(itertools.combinations_with_replacement(range(d), r))
    basisB = list(itertools.combinations_with_replacement(range(d), k - r))
    basisK = list(itertools.combinations_with_replacement(range(d), k))
    idxK = {s: i for i, s in enumerate(basisK)}
    nA, nB, nK = len(basisA), len(basisB), len(basisK)

    def mult_norm(seq):
        from collections import Counter
        c = Counter(seq)
        res = math.factorial(len(seq))
        for m in c.values():
            res //= math.factorial(m)
        return res

    # Isometry V: Sym^k -> Sym^r x Sym^{k-r}
    V = np.zeros((nA * nB, nK), dtype=float)
    for iA, sA in enumerate(basisA):
        mA = mult_norm(sA)
        for iB, sB in enumerate(basisB):
            mB = mult_norm(sB)
            sK = tuple(sorted(sA + sB))
            mK = mult_norm(sK)
            # |sK> = sum_{sA+sB=sK} sqrt(mA * mB / mK) |sA>|sB>
            V[iA * nB + iB, idxK[sK]] = math.sqrt((mA * mB) / mK)
    assert np.allclose(V.T @ V, np.eye(nK), atol=1e-13)
    return nA, nB, V @ V.T


def _partial_transpose_np(M, nA, nB):
    T = M.reshape(nA, nB, nA, nB)
    return T.transpose(2, 1, 0, 3).reshape(nA * nB, nA * nB)


@pytest.mark.parametrize("d,k,r", [(4, 2, 1), (4, 4, 2), (5, 4, 2), (5, 5, 2), (6, 4, 2)])
def test_full_matrix_fermionic_spectrum_and_negativity(d, k, r):
    nA, nB, P_q, E_q, F_gram = v.build_exact_fermionic_operators(d, k, r)
    P = np.array([[float(x) for x in row] for row in P_q], dtype=float)
    P_ta = _partial_transpose_np(P, nA, nB)
    eigs = np.linalg.eigvalsh(P_ta)
    d0 = math.comb(d, k)
    B = math.comb(k, r)

    # Check exact eigenvalues and multiplicities
    expected_eigs = []
    for j in range(r + 1):
        val = ((-1) ** j) * math.comb(d - k + j, j) / B
        expected_eigs.extend([val] * v.mult_ferm(d, k, r, j))
    expected_eigs = np.sort(expected_eigs)
    assert np.allclose(eigs, expected_eigs, atol=1e-12)

    # Check exact trace-norm negativity of rho_iso = P / d0
    neg_num = float(np.sum(np.maximum(-eigs / d0, 0.0)))
    neg_exact = sum(
        float(v.frac(math.comb(d - k + j, j) * v.mult_ferm(d, k, r, j), d0 * B))
        for j in range(1, r + 1, 2)
    )
    assert abs(neg_num - neg_exact) < 1e-12


@pytest.mark.parametrize("d,k,r", [(2, 4, 2), (3, 4, 2), (3, 5, 2), (2, 6, 3)])
def test_bosonic_dual_full_matrix_spectrum_matches_minus_d_racah(d, k, r):
    nA, nB, P_sym = _build_bosonic_P_sym_matrix(d, k, r)
    P_ta = _partial_transpose_np(P_sym, nA, nB)
    eigs = np.linalg.eigvalsh(P_ta)
    expected = []
    for j in range(r + 1):
        val = float(v.M_racah(-d, k, r, j, 0))
        expected.extend([val] * v.mult_bos(d, k, r, j))
    assert np.allclose(eigs, np.sort(expected), atol=1e-12)


@pytest.mark.parametrize("d,k", [(4, 4), (5, 4), (6, 4), (8, 4), (5, 5), (6, 5), (7, 5), (7, 6), (9, 6), (10, 7)])
def test_independent_slsqp_qp_matches_theorem_5_1_dichotomy(d, k):
    r = 2
    dims = [v.weyl_dim_ferm(d, k, l) for l in range(3)]
    M = np.array([[float(v.M_racah(d, k, r, j, l)) for l in range(3)] for j in range(3)])
    cons = [{"type": "eq", "fun": lambda p: np.sum(p) - 1.0}]
    for j in range(3):
        cons.append({"type": "ineq", "fun": lambda p, j=j: sum(M[j, l] * p[l] / dims[l] for l in range(3))})
    res = minimize(
        lambda p: (1.0 - p[0]) ** 2 / dims[0] + p[1] ** 2 / dims[1] + p[2] ** 2 / dims[2],
        x0=np.array([0.2, 0.2, 0.6]),
        method="SLSQP",
        bounds=[(0.0, 1.0)] * 3,
        constraints=cons,
        options={"ftol": 1e-15, "maxiter": 500},
    )
    assert res.success
    if k == 4 or d == k:
        # Interior water-filling is exact: p_1 > 0
        assert res.x[1] > 1e-4
        ms = [v.mult_ferm(d, k, r, j) for j in range(3)]
        e1 = -(d - k + 1) / (dims[0] * math.comb(k, 2))
        neg = -e1 * ms[1]
        hs_wf = ms[1] * e1 * e1 + (neg * neg) / (ms[0] + ms[2])
        assert abs(res.fun - hs_wf) < 1e-11
    else:
        # Four-metric collapse: p_1 == 0 and p_0 == (d-k+2)/((k-1)d)
        p0_star = (d - k + 2) / ((k - 1) * d)
        assert abs(res.x[0] - p0_star) < 1e-7
        assert res.x[1] < 1e-7
        hs_exact = (1.0 - p0_star) ** 2 * (1.0 / dims[0] + 1.0 / dims[2])
        assert abs(res.fun - hs_exact) < 1e-11


@pytest.mark.parametrize("r,k,d", [(3, 6, 8), (3, 7, 10), (3, 8, 20), (3, 8, 21), (3, 9, 15), (3, 9, 16), (4, 9, 21), (4, 9, 22)])
def test_independent_highs_lp_matches_exact_q_solver(r, k, d):
    dims = [v.weyl_dim_ferm(d, k, l) for l in range(r + 1)]
    # Rescale constraints by dims[0] to prevent numerical underflow at large d
    A_ub = np.array(
        [[-float(v.M_racah(d, k, r, j, l) * dims[0] / dims[l]) for l in range(r + 1)] for j in range(r + 1)]
    )
    c = np.zeros(r + 1)
    c[0] = -1.0
    res = linprog(c, A_ub=A_ub, b_ub=np.zeros(r + 1), A_eq=np.ones((1, r + 1)), b_eq=np.array([1.0]), method="highs")
    assert res.success
    exact = v.exact_lp_p0_max(d, k, r)
    assert abs(-res.fun - float(exact["p0"])) < 1e-10


def test_random_states_in_lambda_k_obey_universal_bounds():
    rng = np.random.default_rng(20261210)
    for d, k, r in [(4, 2, 1), (5, 3, 1), (5, 4, 2), (6, 4, 2)]:
        nA, nB, P_q, _, _ = v.build_exact_fermionic_operators(d, k, r)
        P = np.array([[float(x) for x in row] for row in P_q], dtype=float)
        # Orthonormal basis U of Lambda^k inside Lambda^r x Lambda^{k-r}
        vals, vecs = np.linalg.eigh(P)
        U = vecs[:, vals > 0.5]
        d0 = U.shape[1]
        assert d0 == math.comb(d, k)
        j_star = 2 * ((r - 1) // 2) + 1
        min_eig_bound = -math.comb(d - k + j_star, j_star) / (d0 * math.comb(k, r))
        min_neg_bound = sum(
            math.comb(d - k + j, j) * v.mult_ferm(d, k, r, j) / (d0 * math.comb(k, r))
            for j in range(1, r + 1, 2)
        )
        for _ in range(15):
            G = rng.normal(size=(d0, d0)) + 1j * rng.normal(size=(d0, d0))
            rho_sub = G @ G.conj().T
            rho_sub /= np.trace(rho_sub)
            rho = U @ rho_sub @ U.conj().T
            rho_ta = _partial_transpose_np(rho, nA, nB)
            eigs = np.linalg.eigvalsh(rho_ta)
            assert eigs[0] <= min_eig_bound + 1e-10
            neg = float(np.sum(np.maximum(-eigs, 0.0)))
            assert neg >= min_neg_bound - 1e-10


def test_lean_source_integrity():
    lean_path = ROOT.joinpath("lean", "BosonFermionRacahPT.lean")
    text = lean_path.read_text(encoding="utf-8")
    assert not re.search(r"^\s*import\s+", text, re.MULTILINE), "Zero-import rule violated"
    assert not re.search(r"\bsorry\b", text), "Found sorry in Lean file"
    assert not re.search(r"^\s*axiom\s+", text, re.MULTILINE), "Found custom axiom in Lean file"
    theorems = re.findall(r"^theorem\s+(t\d+_\w+)", text, re.MULTILINE)
    prints = re.findall(r"^#print axioms\s+BosonFermionRacahPT\.(t\d+_\w+)", text, re.MULTILINE)
    assert len(theorems) == 36
    assert theorems == prints

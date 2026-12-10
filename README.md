# Boson–Fermion Supersymmetric ($d \mapsto -d$) ${}_4F_3$ Racah Partial-Transpose Duality and Exact Fermionic Entanglement Geometry

**AIRR Record:** `ARR-2026-4BE8FD7SB68DC9Q1` (`v1`)  
**Author:** Lluis Eriksson  
**License:** MIT (code) / CC-BY-4.0 (manuscript)

## Overview

This repository contains the complete 5-layer machine-verified verification suite, standalone zero-import Lean 4.36.0 formalization, adversarial test suite, publication figures, and LaTeX source for:

> *Boson–Fermion Supersymmetric ($d \mapsto -d$) ${}_4F_3$ Racah Partial-Transpose Duality, Exact Compact $\mathfrak{su}(2)$ Fermionic Entanglement Geometry on $\mathcal{D}(\Lambda^k(\mathbb{C}^d))$, Universal PPT Entanglement Collapse with Cut-Reversal and $k - r = 5$ Channel Transition, and the Exact $(4,2)$ Four-Metric vs. Water-Filling Dichotomy*

### Core Results
1. **Theorem 2.1 (Exact Compact $\mathfrak{su}(2)$ Identity, $E^{T_A} = F^\dagger F$, Universal ${}_4F_3$ Racah Matrix, Boson–Fermion $d \mapsto -d$ Duality, & Unique PPT-Irrep Duality):**
   - Exact operator identity $\binom{k}{r} P_{\Lambda^k(\mathbb{C}^d)}^{T_A} = \sum_{j=0}^r \frac{(-1)^j}{(j!)^2} (F^\dagger)^j F^j$ and $E^{T_A} = F^\dagger F$.
   - Universal ${}_4F_3$ Racah partial-transpose transition matrix $M_{j,\ell}^{\mathrm{ferm}}(d,k,r)$ whose $d \mapsto -d$ continuation is the exact bosonic transition matrix $M_{j,\ell}^{\mathrm{bos}}(d,k,r)$ on $\mathrm{Sym}^r(\mathbb{C}^d)\otimes\mathrm{Sym}^{k-r}(\mathbb{C}^d)$.
   - Pfaff–Saalschütz summation proves $V_{(2^r,1^{k-2r})}$ ($\ell = r$) is the unique PPT irrep in $\Lambda^r\otimes\Lambda^{k-r}$, dual to $\mathrm{Sym}^k$ ($\ell = 0$) in $\mathrm{Sym}^r\otimes\mathrm{Sym}^{k-r}$.
2. **Theorem 3.1 (Universal Fermionic No-PPT, Exact Minimax Negative Eigenvalue, Exact Minimum Negativity, & Werner Depolarization Threshold):**
   - Exact global extrema attained by $\rho_{\mathrm{iso}}(\Lambda^k(\mathbb{C}^d))$ over all $\rho \in \mathcal{D}(\Lambda^k(\mathbb{C}^d))$, including $\mathcal{N}_1 = \frac{k-1}{d-k+2}$ and $\mathcal{N}_r(k,k) = \frac{\binom{k}{r}-1}{2}$.
3. **Theorem 4.1 (Universal PPT Entanglement Collapse, Exact $r=1,2,3$ Closed Forms, Cut-Reversal $d > k(k-2)$, & Exact $k-r \ge 5$ Channel Transition):**
   - Simultaneous collapse of $E_{\mathrm{R,PPT}}$, $D_{\max}^{\mathrm{PPT}}$, and $\mathrm{dist}_1(\cdot, \mathrm{PPT}_r)$ to the single invariant $p_0^{\max}(d,k,r)$.
   - Complete all-$(d,k)$ closed forms for $r = 1$ ($1/k$), $r = 2$ ($\frac{d-k+2}{(k-1)d}$ with cut-reversal $d > k(k-2)$), and $r = 3$ (all three phases including the $k \ge 8$, $d > \frac{(k-3)(k-4)}{k-7}$ three-irrep phase $\frac{3((3k-14)d-3(k-2)(k-4))}{k(k-2)((2k-11)d-3(k-4))}$).
   - Universal finite-$d$ $j=3$ channel crossover polynomial $Q_{k,r}(d)$ with exact critical line $Q_{r+5,r}(d) = 6(d-r)(d-r-17)$ ($d_c(r+5,r) = r+18$).
4. **Theorem 5.1 (Exact Hilbert–Schmidt Distance & the $(4,2)$ Water-Filling vs. Four-Metric Collapse Dichotomy):**
   - At $r=2$, unconstrained interior water-filling is exact iff $(k,r)=(4,2)$ (all $d \ge 4$) or $d = k$, whereas for all $k \ge 5$ and $d \ge k+1$ the unique two-irrep state $\sigma^*(d,k,2)$ simultaneously minimizes all four entanglement metrics ($E_{\mathrm{R,PPT}}$, $D_{\max}^{\mathrm{PPT}}$, $\mathrm{dist}_1$, and $\mathrm{dist}_{\mathrm{HS}}$).

## Verification Layers

| Layer | Command | Target |
|-------|---------|--------|
| Layer 1 (Exact $\mathbb{Q}/\mathbb{Z}$ AST-Pure) | `python verify_boson_fermion_racah_duality.py` | 16/16 checks (`C01`–`C16`), 0 floats, `MANIFEST.json` |
| Layer 2 (Lean 4.36.0 Constructive) | `lean -DwarningAsError=true lean/BosonFermionRacahPT.lean` | 36/36 theorems, 0 `sorryAx`, 0 `Classical.choice` |
| Layer 3 (Adversarial `pytest`) | `pytest -q tests/test_adversarial.py` | Full-matrix, QP/LP, regression, Lean audit |
| Layer 4 (STIX Figures) | `python scripts/generate_figures.py` | 3 × 300-DPI publication figures |
| Layer 5 (LaTeX PDF) | `cd paper && pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex` | `OVERFULL=0 WARNS=0` |

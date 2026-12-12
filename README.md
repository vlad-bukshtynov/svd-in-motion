# Σ SVD in Motion

**Watch a matrix come apart into rotate · stretch · rotate.**

### ▶ [Live demo](https://vlad-bukshtynov.github.io/svd-in-motion/)

![SVD in Motion](social-preview.png)

An interactive, step-by-step animation of how a computer actually finds the
singular value decomposition **A = U Σ Vᵀ** — the same algorithm Cleve Moler
brought to life in his 1976 Los Alamos film *Matrix Singular Value Decomposition*.

Type in any integer matrix up to 8×8 (or roll a random one) and watch:

1. **Bidiagonalize** — Householder mirrors wipe out whole columns and rows in a fixed number of steps.
2. **Chase the bulge** — Givens rotations push a "bulge" down the diagonal, sweep after sweep,
   until the off-diagonal entries collapse to zero (watch them plunge on the convergence plot).
3. **Polish** — signs fixed, singular values sorted: σ₁ ≥ σ₂ ≥ … ≥ 0.

Every step comes with a short explanation, and the result is checked live
(‖A − UΣVᵀ‖/‖A‖ ≈ 10⁻¹⁶).

Try `[1 2 3; 4 5 6; 7 8 9]` (a singular value drops to exactly 0) and
`[1 1; 0 1]` (no eigendecomposition, yet its singular values are the golden ratio φ and 1/φ).

## Run it
No install, no build, no internet needed: open `index.html` in Chrome or Edge.

## Under the hood
- `js/svd.js` — Householder bidiagonalization + Golub–Kahan implicit-shift QR
  (Wilkinson shift, deflation, zero-diagonal handling), recording every intermediate matrix
- `js/app.js` — animated heat-grid, convergence plot, results panel
- `tests/test-svd.js` — `node tests/test-svd.js` checks ~7,700 matrices against an independent Jacobi SVD

Wide matrices (m < n) are decomposed through Aᵀ. Numerical rank uses tol = max(m,n)·ε·σ₁.

**Keyboard:** Space play/pause · → next step · End jump to result · R restart

Plain HTML, CSS and vanilla JavaScript — no libraries.

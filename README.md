# ym2d-dyadic-rg-lsi

Companion machine-verification repository for:

> **Linear-Exponent All-Coupling Log-Sobolev Inequalities for Two-Dimensional Lattice Yang--Mills Theory via Multiscale Dyadic Renormalization**
> Lluis Eriksson (Independent Researcher, Östersund, Sweden)

## Overview

This repository archives the complete manuscript source (`paper/ym2d_dyadic_rg_lsi.tex`), standalone pure-`Init` Lean 4.36.0 formalization (`lean/YM2DDyadicRG.lean` + `lean/AuditAxioms.lean`), and 50-digit outward-rounded interval and exact-rational verification suite (`scripts/verify_zero_float.py` + `tests/test_certificates.py`).

### Main Results Verified

1. **Multiscale Dyadic RG Linear-Exponent LSI (Theorem 1.2):** Collapses the all-coupling volume-uniform open-box 2D Wilson Yang--Mills LSI upper bound from $\exp(C_G \beta^2 \log(2+|\beta|))$ to the sharp linear coupling exponent $\exp(C_G(1+|\beta|))$ for all $L \ge 1$ and all $\beta \ge 0$ on every compact connected matrix Lie group $G \subset \mathrm{U}(d)$ (and all $\beta \in \mathbb{R}$ whenever $-I \in G$, $G = \mathrm{SU}(N)$, or $G = \mathrm{SO}(3)$), with leading coefficient $8d + \frac{19}{3} A_0(G)$.
2. **Exact Exponential Growth Order $\Theta(|\beta|)$ (Corollary 1.3):** $\log \sup_{L \ge 1} C_{\mathrm{LS}}(\mu_{L,\mathrm{SU}(N),\beta}) = \Theta_N(\beta)$ for $N \ge 5, \beta \ge \beta_0(N)$ and $\log \sup_{L \ge 1} C_{\mathrm{LS}}(\mu_{L,\mathrm{SU}(3),\beta}) = \Theta(|\beta|)$ for $\beta \le -\beta_0$.
3. **Explicit Poisson Leading Constants for $\mathrm{U}(1)$ and $\mathrm{SU}(2)$ (Theorem 1.4):** $p_0(\mathrm{U}(1)) > \frac{3}{10}$ ($217|\beta|$) and two-regime $p_0(\mathrm{SU}(2)) > \frac{1}{21}$ ($2645|\beta|$), certified via 50-digit outward-rounded `mpmath.iv` (including a 350-subinterval covering of $[0,\pi]$ and uniform-in-$\beta \ge 1$ tail bound $< 10^{-11}$).
4. **Antiferromagnetic $\mathrm{SO}(3)$ Constant-Scale Mixing and Fully Explicit Non-Asymptotic LSI (Theorem 1.5):** Uniform-in-$\beta \le 0$ bound $|\hat{w}_{-b}(j)| \le (2j+1)^{-1}$ via Bessel monotonicity, constant-scale $3 \times 3$ random-scan Glauber Dobrushin--LSI margin $> 0.22475 > \frac{1}{5}$, and explicit bound $C_{\mathrm{LS}}(\mu_{L,\mathrm{SO}(3),\beta}) \le 3\cdot 10^7 (1+|\beta|)^4 e^{36|\beta|}$ for all $L \ge 1$ and $\beta \le 0$.

## Exact Scope of Machine Verification

- **Lean 4.36.0 (`lean/YM2DDyadicRG.lean`, 47 public theorems, 0 external imports):** Compiled under `-DwarningAsError=true` and audited via `lean/AuditAxioms.lean` with `0 sorryAx`, `0 Classical.choice`, and `0 Lean.ofReduceBool`. Certifies combinatorial, inductive, and telescoping theorems over `Nat` (including `odd_sq_sum_lt_quarter`, `so_odd_binomial_identity`, `top_scale_len_hi`, `balanced_bisection_invariant`, `binomial_paley_zygmund_floor`, `dyadic_exponent_sum_lt`, `triSum_closed`, `so3_scale2_partition`) together with cleared-denominator integer-arithmetic checks whose numerical bracket parameters are free `Nat` hypotheses not discharged in Lean. Lean certifies **no** real-number or transcendental inequality.
- **50-Digit Outward-Rounded Interval & Exact-Rational Verifier (`scripts/verify_zero_float.py`, 2,853 checks):** Uses `mpmath.iv` (`dps = 50`) and exact Python `fractions.Fraction` with `AST_AUDIT = (0, 0, 0)` (zero `float()` calls, zero float literals, zero `math` references). Certifies all real-number and transcendental inequalities (discharging every Lean Section 4--5 bracket parameter one-to-one in C04--C05), exact discrete checks (C01, C05(4)), finite-grid high-precision sanity checks (C02, C03, C05(1)), and the AST + 47-theorem Lean axiom-audit log (C06).
- **Classical Analytic Proofs (`paper/ym2d_dyadic_rg_lsi.tex`):** Continuous Riemannian, Lie-theoretic, and functional-analytic arguments are proved classically in the paper and Appendix A modulo cited classical theorems (Li--Yau, Otto--Villani $T_2$, Holley--Stroock, Pinsker).

## Reproducing Locally

```bash
# 1. Lean 4.36.0 build and zero-axiom audit
cd lean
lake build
lake env lean AuditAxioms.lean > audit_axioms_output.txt
wc -l audit_axioms_output.txt   # expects 47
! grep -E 'sorryAx|Classical\.choice|ofReduceBool' audit_axioms_output.txt

# 2. 50-digit outward-rounded interval & exact-rational verifier + pytest
cd ..
python3 scripts/verify_zero_float.py
pytest -v -W error tests/
```

## License

- Code and Lean formalization: **MIT License** (`LICENSE`).
- Manuscript (`paper/ym2d_dyadic_rg_lsi.tex`): **CC-BY-4.0**.


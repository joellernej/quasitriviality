# QuasiTriviality

A Mathematica / Wolfram Language package for calculating formal **quasi-triviality (quasi-Miura) transformations**, their generating **reducing vector fields**, and the induced transformations of evolutionary flows and **local Hamiltonian operators** for scalar evolutionary PDEs.

Given a graded perturbative scalar evolutionary PDE of the form

$$u_t = f(u)\,u_x + \sum_{k \ge 1} \epsilon^k P_k(u; u_x, \dots, u_{k+1}), \qquad f'(u) \neq 0,$$

`QuasiTriviality` computes the formal quasi-Miura transformation reducing it to its dispersionless limit $v_t = f(v)\,v_x$ (via the method of characteristics) or directly computes the generating reducing vector field $X = \sum_{k \ge 1} \epsilon^k X_k$ such that $\exp(\mathrm{ad}_X)\bigl(f(u)\,u_x\bigr) = u_t$. Using the Schouten bracket and exponential map, the package enables automated tests of **formal integrability** and computation of **local Hamiltonian structures** up to a chosen perturbative order in $\epsilon$ (see the accompanying note for mathematical background and references).

## Installation and Loading

Download [`QuasiTriviality.m`](QuasiTriviality.m) (or clone this repository) and load it directly in Mathematica or the free Wolfram Engine (`wolframscript`):

```mathematica
AppendTo[$Path, "/path/to/quasitriviality"];
<< QuasiTriviality.m
```

To make the package available from any notebook or script without modifying `$Path`, copy `QuasiTriviality.m` into `$UserBaseDirectory/Applications/` and load it with:

```mathematica
<< QuasiTriviality`
```

Requires Mathematica 9.0 or later (originally tested on Mathematica 9–10; v1.0.0 also removes front-end assumptions and is verified on headless `wolframscript` / Wolfram Engine).

## Quick-Start Example (KdV Equation)

Evolutionary PDEs are passed as `SeriesData` expansions around $\epsilon = 0$ (by appending `+ O[\[Epsilon]]^n`). Local Hamiltonian operators $P = \sum_k p_k \partial_x^k$ are represented as polynomials in the protected symbol `\[Lambda]`, where `\[Lambda]^k` represents $\partial_x^k$.

```mathematica
<< QuasiTriviality.m

(* Define the KdV equation up to O(\[Epsilon]^5) *)
KdV = u[x] u'[x] + (1/12) \[Epsilon]^2 u'''[x] + O[\[Epsilon]]^5;

(* Compute the reducing transformation v(u), its inverse u(v), and the reducing vector X *)
redTrans  = reducingTransformation[KdV, u[x], x];
invTrans  = invertMiura[redTrans, x];
redVector = reducingVector[KdV, u[x], x];

(* Verify that Exp[-ad_X] reduces KdV to the Hopf equation u u_x *)
dispLessEq = transformVector[-redVector, KdV, u[x], x]
(* u[x] u'[x] + O[\[Epsilon]]^5 *)

(* Determine all local Hamiltonian structures from the hydrodynamic ansatz 2 \[Phi](u) D_x + \[Phi]'(u) u_x *)
transformedHamOp = transformHamiltonianOperator[
   redVector,
   2 \[Lambda] \[Phi][u[x]] + D[\[Phi][u[x]], x] + O[\[Epsilon]]^5,
   u[x], x];

bracketEquations = extractEquationsFromExpression[transformedHamOp, u[x], x] /. u[x] -> u
(* {\[Phi]''[u] == 0, \[Phi]'''[u] == 0} *)

KdVphiSol = DSolve[bracketEquations[[1]], \[Phi], u] // Flatten;
transformedHamOp /. KdVphiSol // Collect[#, C[_]] &
(* 2 \[Lambda] C[1] + C[2] ((\[Epsilon]^2 \[Lambda]^3)/4 + 2 \[Lambda] u[x] + u'[x]) *)
```

See [`Examples.nb`](Examples.nb) for full worked sessions covering all three examples from the accompanying note: the **KdV** equation (bi-Hamiltonian structure), the **Sawada–Kotera** equation (unique local Hamiltonian structure, with obstruction appearing at $`\mathcal{O}(\epsilon^6)`$), and **testing formal integrability** for a linear-dispersion perturbation of the Hopf equation (yielding the KdV and Intermediate Long Wave Bernoulli dispersion condition at $`\mathcal{O}(\epsilon^9)`$).

## Exported Commands

| Symbol | Description |
| --- | --- |
| `reducingTransformation[eq, u[x], x]` | Computes the close-to-identity reducing transformation $v(u) = u + \sum_{k \ge 1} \epsilon^k v_k$ mapping `eq` to $v_t = f(v)v_x$. Option: `calcWithInitialCondition -> False\|True`. |
| `reducingVector[eq, u[x], x]` | Directly computes the reducing vector field $X = \sum_{k \ge 1} \epsilon^k X_k$ satisfying $\exp(\mathrm{ad}_X)(f(u)u_x) = \text{eq}$. |
| `invertMiura[trans, x]` | Inverts a close-to-identity Miura or quasi-Miura series $v = u + \mathcal{O}(\epsilon)$ (infers `u[x]` from the $\epsilon^0$-term). |
| `getVectorFromTransformation[trans, x]` | Computes the generating vector field $X$ satisfying $\text{trans} = \exp(\partial_X) u$ (infers `u[x]` from the $\epsilon^0$-term). |
| `transformVector[X, Y, u[x], x]` | Applies $\exp(\mathrm{ad}_X)(Y)$ to an evolutionary vector field `Y`, truncating to the minimum of the truncation orders of `X` and `Y`. |
| `transformHamiltonianOperator[X, P, u[x], x]` | Applies $\exp(\mathrm{ad}_X)(P)$ to a local Hamiltonian operator `P` (polynomial in `\[Lambda]`), truncating to the minimum of the orders of `X` and `P`. |
| `schoutenBracketVecVec[X, Y, u[x], x]` | Commutator $[X, Y] = \partial_X(Y) - \partial_Y(X)$ (optional truncation order as 5th argument for `SeriesData` inputs). |
| `schoutenBracketVecHamOp[X, P, u[x], x]` | Schouten bracket $`[X, P] = \partial_X(P) - X_\ast \circ P - P \circ X_\ast^\ast`$ for `SeriesData` inputs (optional truncation order as 5th argument). |
| `applyVector[X, Y, u[x], x]` | Applies the evolutionary derivation $\partial_X(Y) = \sum_{k \ge 0} (\partial_x^k X)\,\partial Y/\partial u_k$ (optional truncation order as 5th argument for `SeriesData` inputs). |
| `exponentialMap[op, Y, order]` | Computes $\sum_{k=0}^{\text{order}} \frac{1}{k!}\,\text{op}^k(Y)$. |
| `extractEquationsFromExpression[expr, u[x], x, f...]` | Extracts the equations forcing all non-polynomial terms (negative powers of $u_x$ and $`\log u_x`$) in `expr` to vanish, splitting over jet monomials, `\[Lambda]`, and optional arbitrary functions `f...`. |
| `checkGrading[expr, u[x], x]` | Checks that `expr` has homogeneous degree $0$ under $\deg \epsilon = -1$, $\deg u_k = k$, treating $\log u_x$ as degree $0$ (for a PDE RHS `eq` of degree $1$, pass `\[Epsilon] eq`). |
| `\[Lambda]` | Protected operator symbol for local Hamiltonian operators (`\[Lambda]^k` $`\leftrightarrow \partial_x^k`$). |
| `calcWithInitialCondition` | Option for `reducingTransformation` (default `False`); when `True`, fixes integration constants so $`v^i\vert_{t=0} = 0`$ ($`i \ge 1`$) for inverse initial data $x_0(u)$ (`x[0]'[u[x]]`). |

## Running the Test Suite

A self-contained Wolfram Language verification script is provided in [`tests/run_tests.wls`](tests/run_tests.wls). With the free [Wolfram Engine](https://www.wolfram.com/engine/) or Mathematica installed, run:

```bash
wolframscript -file tests/run_tests.wls
```

## Accompanying Note and Citation

An accompanying archival note describing the mathematical background, algorithms, and worked examples (*Quasi-triviality of scalar evolution equations: applications using Mathematica*) will be posted on arXiv (`math-ph` / `nlin.SI`).

The package was originally developed at SISSA (2012–2014, supported by ERC grant FroM-PDE), following a suggestion by the late **Boris Dubrovin** to build a symbolic tool for quasi-triviality calculations. It has been used and cited in subsequent literature, including:

- D. Yang and D. Zagier, *Mapping partition functions*, [arXiv:2308.03568](https://arxiv.org/abs/2308.03568) [math-ph] (2023).

Thanks to Di Yang for encouraging the public release of the package and accompanying note.

If you use this package in academic work, please cite this repository and the accompanying note:

```bibtex
@misc{EkstrandQuasiTriviality,
  author       = {Ekstrand, Joel},
  title        = {{QuasiTriviality}: A {Mathematica} package for quasi-triviality transformations of scalar evolution equations},
  year         = {2014},
  howpublished = {\url{https://github.com/joellernej/quasitriviality}}
}
```

## Known Scope and Release Notes

- **Scope**: Designed for scalar ($`N = 1`$) graded perturbations of genuinely nonlinear hydrodynamic equations $u_t = f(u)u_x + \mathcal{O}(\epsilon)$ with $f'(u) \neq 0$, using univariate dependent functions `u[x]`.
- **v1.0.0 (2026)**: First public archival release of the 2014 SISSA package (originally v0.1.2) with targeted maintenance fixes (front-end-independent `$VersionNumber` check, complete `::usage` messages, `\[Lambda]` context/shadowing protection, corrected `D^k` convention message, preserving factored symbolic denominators instead of `ExpandAll`, multi-power `\[Lambda]` and `Log[u'[x]]` handling in `extractEquationsFromExpression`, scoped memoization in `reducingVector`, and tighter input validation) while preserving the original 2014 algorithms and public API.

## License

Released under the [MIT License](LICENSE).

# The weakest stellar magnetic signal at the Doppler resolution transition

**Nataliya Polikarpova** · Faculty of Physics, M.V. Lomonosov Moscow State University · [ORCID](https://orcid.org/0009-0001-4898-207X)

[Read the paper](Article.pdf) · [LaTeX source](Article.tex) · [Technical log](log.md) · [Local test results](check_output.txt)

This manuscript proposes a full solution to [Zhang and Cui's Physics Commons proposal #10728](https://github.com/OpenRSI-Foundation/physics-commons/issues/10728). The link identifies the original GitHub issue. No official review outcome is claimed.

## Result

How small can a unit magnetic field's cumulative Stokes V signal become as the degree cutoff increases? In the continuous, uniformly bright, axisymmetric potential-field model, the paper proves that the following limit exists for every $\tau>0$.

$$
\lim_{L\to\infty}-\frac{1}{L}\log s_L(\tau/\sqrt L)
=J(\nu_t)-\Sigma(\lambda_t)+\frac{K_t}{2t}+\frac{3tP_t}{2},
\qquad t=4\tau^2.
$$

Section 1 defines every term through a single convex optimization over a probability law and a density and flux path with equal endpoints. Theorem 1 specifies the rate without a limit over stellar degrees. The code tests finite identities and low-degree signals. It does not compute the continuum optimizer.

## Proof guide

1. Sections 2–3 convert a Gaussian determinant into a variational problem using the unitary spherical integral. Reflection gives the even kernel and strict concavity selects one endpoint law.
2. Section 4 uses concentration of the two empirical measures to evaluate a polynomial insertion. The Gaussian inner product has variance $2\sigma^2$. The full reflected matrix has size $2m$, so $h=4m\sigma^2$.
3. Section 5 sums logarithmic determinant differences at fixed physical width. Degree and width monotonicity recover the individual rate at every parameter, including possible corners of the free energy.
4. Section 6 transfers the result to the unit-field constraint. Section 7 checks both ends of the transition and the scale on an equally spaced grid.

The result concerns continuous observations on the whole velocity line. A finite set of pixels or noise in the original spectrum would require a separate analysis.

## Reproduce the checks

Use Python 3.12 and run these commands from the repository root in an environment of your choice.

```sh
python -m pip install -r requirements.txt
python verify.py
```

The expected last line is `PASS (local checks only)`. The process exits unsuccessfully if either suite fails. No data downloads are needed after installing NumPy.

| Script | Scope |
| --- | --- |
| [check.py](check.py) | 59 finite checks using 110-digit decimal arithmetic. Includes a discrete Gram example, the signed matrix factorization and telescoping. Standard library only. |
| [independent.py](independent.py) | Direct Gaussian quadrature, deliberately incorrect scales as controls, eight grid products, disk integration and singular values for degrees 2, 4 and 8, and a scalar QR check at degree 4. |
| [verify.py](verify.py) | Runs both scripts in separate Python processes. Also used by [GitHub Actions](.github/workflows/verify.yml). |

The numerical checks use tolerances. Last digits may vary across platforms. The finite reference intervals come from Section 22 of the pinned note below. The convergence proof is analytic. These scripts are local diagnostics and carry no Physics Commons verdict.

To rebuild the PDF, run `tectonic Article.tex` with Tectonic installed. The first compilation may download TeX support files.

## Sources and attribution

- Xinglang Zhang and Zhiqing Cui, [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/10728) and [The weakest stellar magnetic signal, revision b1fd6318](https://github.com/DelicateNorman/stellar-field-sensitivity/blob/b1fd6318e099da8f44ab633c9c47eba221dd1708/proof.md). They supplied the physical model, polynomial reduction, finite enclosures and the earlier bounds.
- Serban Belinschi, Alice Guionnet and Jiaoyang Huang, [Large Deviation Principles via Spherical Integrals](https://arxiv.org/abs/2004.07117v3), equation (1.3) and Theorems 2.1 and 2.3.
- Colin McSwiggen, [The Harish-Chandra integral: An introduction with examples](https://arxiv.org/abs/1806.11155v2), equation (1.3).

OpenAI Codex (GPT-6) assisted with the literature search, mathematical development, technical review, code and writing. The two test implementations were developed in the same session.

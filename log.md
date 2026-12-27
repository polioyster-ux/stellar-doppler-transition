# Technical work log

27 December 2026 · Physics Commons [proposal #10728](https://github.com/OpenRSI-Foundation/physics-commons/issues/10728)

This is a technical summary of the work. The original conversation and tool history are excluded from the public files.

## Starting point

We searched public GitHub discussions and the literature for the problem title, stellar-field sensitivity, cumulative Stokes V and Gaussian Doppler resolution. We found no prior solution of the stated transition in those searches. We used the [pinned note](https://github.com/DelicateNorman/stellar-field-sensitivity/blob/b1fd6318e099da8f44ab633c9c47eba221dd1708/proof.md) to identify the scalar extremal problem and its two constraints.

## Derivation

A leading estimate for each log determinant has an error too large to subtract at adjacent degrees. We kept the physical width fixed across a range of degrees and telescoped the differences. The determinant limit then required a unique maximizing law to evaluate the insertion. Reflection, the unitary integral and the equal-endpoint fluid action gave the needed strict concavity. We checked the action constant against the exact product on a regular grid. Degree monotonicity recovers the individual limits at differentiability points. Width monotonicity rules out any jumps of the free-energy derivative.

## Correction found during review

An early draft used $t=\tau^2$. Two separately tested pieces had incompatible parameters. For $D_N$ the Gaussian coefficient is $N/(2h)$. Here $N=2m$, so the coefficient must be $m/h$. Integration over the observed velocity gives the same coefficient as $1/(4\sigma^2)$. Consequently $h=4m\sigma^2$, hence $t=4\tau^2$. The paper uses this scale throughout, including in the averaging argument.

All 59 original finite tests passed before the correction because those tests never linked the width to the signed matrix size. We added direct integration against the observation variable and negative controls. The new tests distinguish both incorrect parameter choices. The direct disk calculation uses the gradient of each Legendre potential and a singular value decomposition. It bypasses the lowering map and Gram determinant ratio.

## Reproduction and interpretation

Commands used for the final checks include `python verify.py`, `ruff check .`, `ruff format --check .` and `tectonic Article.tex`. The two Python suites can also be run separately. See [check_output.txt](check_output.txt) for the numerical transcript.

- The largest discrepancy in the 59 decimal checks was about $2.64\times10^{-78}$.
- The largest absolute error for the normalized Gaussian matrices in 12 quadrature cases was below $1.3\times10^{-14}$. Both incorrect scales were detected in every case.
- The physical rates at $\tau=1$ were approximately 1.48785130, 2.17443295 and 2.87549399 for $L=2,4,8$. The scalar rate at degree 4 was approximately 4.20416135. Both quadrature orders gave values inside the intervals in Section 22 of the pinned note.

The velocity quadrature uses the interval from $-1-11\sigma$ to $1+11\sigma$ only for the diagnostics. These floating-point results provide consistency checks without certified error bounds. The theorem uses the entire real line and does not rely on the numerical observations. No official checking program accompanied the proposal at preparation time.

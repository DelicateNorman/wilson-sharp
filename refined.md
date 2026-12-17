# A narrow enclosure and two independent integrations

The [first certificate](bounds.md) suffices for existence, the dual formula, uniqueness, the strict scale inequality and evaluation to arbitrary precision. The [refined witness](candidate.json) instantiates the interval test at a higher precision. Only the two integers at each end of the final interval after scaling by $10^{20}$ are relevant to the stated digits.

## Data and checks

Use the integer list $c$ for the normalized Hermite direction $a$ on orders $0,2,\ldots,268$. Each triple $(j,k,b)$ in the potential list gives coefficient $b/\mathrm{den}$ on $B_{jk}$ and, if $j\ne k$, separately on $B_{kj}$. The checker [certify.py](certify.py) uses the [interval test](precision.md) with the first excluded shell $l=18$ and 1536-bit balls. The exchange symmetry restriction of this file format is harmless even for the limit: conjugation by the scaled Fourier transform interchanges the two indices up to sign, so uniqueness makes $V_*$ exchange symmetric.

For this file the residual squared is below $7.48\cdot10^{-21}$ and the first weighted density defect is below $6.41\cdot10^{-11}$. The interval test gives
$$
 1.02037267018399506699<E<1.02037267018399506704
$$
and $\min_\pm\|a\pm w\|_H<3.8\cdot10^{-10}$. The finite vector need not itself satisfy the constraints. For an admissible approximation apply the smooth correction in the first certificate.

The optional [search](refine.py) keeps only orders divisible by four and finds approximate multipliers in a finite subspace. It varies the lowest eigenvalue, differentiating the eigenvector equation in the excited-state basis to estimate its Hessian, and adjusts the multipliers toward zero displacement means. No property of the floating-point eigensolver, mode cutoff or Newton iteration is assumed in the proof.

## Integration in the original coordinate

The independent [direct calculation](direct.py), also used in certify.py, writes each Hermite sum as $p(X)e^{-X^2/2}$, $X=\sqrt\pi f$. The explicit Hermite polynomials have normalization $1/\sqrt{2^n n!}$. On the polynomial factors, the operators become
$$
 H p=p+2Xp'-p'',\qquad L p=2X^2p-Hp.
$$
For real polynomials $p,q$, completing the square gives the matrix element of $D_{jk}$ as
$$
 e^{-\pi(j^2+k^2)}
 \int_{\mathbb R}p(X+z)q(X-\overline z)e^{-X^2}\,\frac{dX}{\sqrt\pi},
 \qquad z=\sqrt\pi(j+ik).
$$
The constant phase $e^{2\pi i jk}$ equals one; shifting the contour back is justified by Gaussian decay for fixed imaginary height. Odd moments vanish; even moments are $(2i)!/(4^i i!)$. The program takes real parts (all polynomials are even), pairing every pair of translated terms via the **difference** of their indices. For the initial constants this checks both central norms, the four-mode response, all twelve outer nodes and the density sums through shell 13 inclusive. It uses neither the old matrix recurrence nor truncated matrix products.


## A second check of the refined endpoints

[Bargmann check](bargmann.py) recomputes the interval without using the preceding Gaussian polynomial code. Form the polynomial $F(X)=\sum_n a_n X^n/\sqrt{n!}$ from the normalized coefficients at the actual Hermite indices. For $G=F$ or $G=(1+2X\partial_X)F$ and now $z=\sqrt{2\pi}(j+ik)$ the required real matrix element between the corresponding vector of $G$ and $a$ is
$$
 e^{-|z|^2/2}\sum_{p=0}^{268}(-1)^p p!\,
 \operatorname{Re}\big([X^p]G(X+z)\ \overline{[X^p]F(X+z)}\big).
$$
This follows by expanding the $XY$ exponential in the [generating function](bounds.md), using evenness for the derivative at $-\overline z$. Exchange of the lattice indices preserves the real part because both vectors use only orders divisible by four.

For this check the sum of absolute character coefficients of the refined potential is verified below 1.1. Thus one may use second eigenvalue floor $5-1.1=3.9$ directly and bound the energy increment by $2rd_0+D_0^2+1.1d_0^2$ with the notation of the precision test. This check uses 1024 bits, includes shell 18 and covers all later shells by $10^{-81}$ using the same analytic majorant. It independently gives both displayed endpoints. The two integrations share the input data and the ball arithmetic library.


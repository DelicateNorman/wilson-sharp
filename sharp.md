# The sharp Wilson window on the real even lattice

**Claim for review.** For the problem in [Physics Commons proposal #2133](https://github.com/OpenRSI-Foundation/physics-commons/issues/2133), take frequency step one. The admissible set consists of real even Schwartz functions $w$ satisfying
$$
 \sum_{l\in\mathbb Z} w(x+l)w(x+l+2j)=\delta_{j0}
 \qquad (x\in\mathbb R,\ j\in\mathbb Z).
$$
Use the Fourier kernel $e^{-2\pi i ft}$. The window is normalized by integration, and both centroids vanish. The functional is $J(w)=4\pi\sigma_f\sigma_t=2\|fw\|_2\|w'\|_2$.

## Theorem

There is exactly one minimizer up to sign. With either sign it satisfies
$$
 w(f)=2^{-1/2}\widehat w(f/2).
$$
The sharp value $J_*=\min_w J(w)$ satisfies
$$
 1.02037267018399506699<J_*<1.02037267018399506704 .
$$
The following is an exact characterization independent of the displayed precision. Put
$$
 H=-\partial_f^2/\pi+\pi f^2,\qquad
 D_{jk}w(f)=e^{2\pi i k f} w(f-2j).
$$
Let $\mathcal V$ be the real smooth mean-zero functions on the unit two-torus even in each variable. Interpret the character $e^{2\pi i(jy+kx)}$ as $D_{jk}$. Then
$$
 J_*=\max_{V\in\mathcal V}\lambda_{\min}^{\rm even}(H+V).
$$
The maximizing potential is unique; the minimizing window is the normalized even ground state for that potential, chosen real. Finite rational trigonometric potentials give the same supremum. There is a terminating procedure for certified intervals of arbitrarily small prescribed positive rational width and for approximating the window in oscillator form norm up to sign.

## Proof plan and scope

The key step is turning near agreement of the previous upper and lower certificates at one scale into an exact supporting potential. The constraint is a pointwise sphere constraint in two dimensions. After proving existence and smoothness, we show the actual normal multiplier is close enough in $L^2$ to the trial multiplier to preserve a spectral gap. A separate response calculation rules out better products off the symmetric scale. The symmetry of the optimum is a conclusion.

* [Coordinates and existence](section.md) and [regularity](smooth.md).
* [Finite data used in the proof](bounds.md).
* [Multiplier control and exact duality at the middle scale](normal.md).
* [Strict scale comparison](scales.md) and [certified evaluation](precision.md).
* [Refinement to the displayed interval and independent checks](refined.md).

This concerns the fixed class in the proposal, motivated by [Pearson et al., (A1), (12) and Section V](https://arxiv.org/pdf/2609.05601v1). Earlier communications results and the much better benchmark of Kurt are discussed in the [proposal supplement](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/5e8d1dae90b995ee3831de51b9ffb780181dfd40/kurt/reconstruction.md). Beating the orthogonalized Gaussian is not the claim of novelty. We do not address arbitrary complex windows, other lattices, different localization functionals or the efficiency of signal reconstruction.


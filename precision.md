# Certified evaluation at any precision

This part gives a terminating algorithm. It makes no assumption that finite-dimensional optimizers converge or that any particular numerical search succeeds. The [exact ground-state identity](normal.md) and the [scale comparison](scales.md) are essential.

## Certificates

Take a real trigonometric polynomial $P$ with rational Fourier coefficients, zero constant coefficient and separate sign symmetry. Require
$$
 \|P-V\|_{L^2(\mathbb T^2)}<.01
$$
by an exact finite squared sum, with $V$ the fixed trial potential. Then $P-V$ has relative form bound $.05$ by the $L^4$ estimate and hence the second even eigenvalue of $H+P$ is at least $.95\cdot5-1.2=3.55$. Take a nonzero real rational even Hermite vector and normalize to $a$. Let $m$ and $r$ be its mean and full residual norm for $H+P$, computed as in the [finite checks](bounds.md). For $0<m<3.55$,
$$
 m-r^2/(3.55-m)\le\lambda_{\min}^{\rm even}(H+P)\le E=J_*.
$$

Use the same vector $a$ in the density test and binomial correction from the finite checks. Require certified upper bounds $\eta<1$ and $\tau$ on the two sums there. The corrected $q$ is admissible and with $d_0,D_0$ computed for this trial,
$$
 J_*\le\|q\|_H^2\le m+2rd_0+2.25D_0^2.
$$
Indeed the form of $H+P-m$ on $q-a$ is at most $(1+.05+1.2)\|q-a\|_H^2$ by $m>0$ and $H\ge1$. This defines a single interval test. One may combine lower and upper bounds from different trials.

Given rational width $\epsilon>0$, enumerate all such pairs of rational arrays together with a positive integer shell cutoff $l$ and a precision in bits. For example use increasing sum of dimensions, absolute numerators, positive denominators, cutoff and bit count. Include all shells before $l$ and charge $2F_l$ to both sums, requiring $t_l>2n+1$ and the shell ratio bound below $1/2$. Use outward intervals; a failed or undecided strict check, zero-containing denominator, or indeterminate arithmetic simply discards **this tuple**, not other precisions. Upper endpoints for nonnegative squared norms may be used for upper square roots. Return rational outward endpoints when their difference is strictly less than $\epsilon$.

## Why the search must stop

The smooth separately even potential $V_*$ has distance less than $.004$ from $V$ in $L^2$. It admits uniform approximations by the allowed rational polynomials by Fourier truncation and rounding, with zero constant term. Thus the stated supremum over rational potentials equals the maximum over smooth ones, also directly by the variational principle.

The real even Schwartz minimizer $w$ has normalized rational-direction Hermite approximants converging in the Schwartz topology. Indeed its Hermite coefficients decay faster than every power by applying $H^k$ for any $k$ and taking inner products. The basis vectors grow only polynomially in each Schwartz seminorm by raising and lowering for derivatives and powers of the coordinate followed by the one-dimensional Sobolev bound. Round finite coefficients with successively sufficient accuracy and normalize.

Consequently along suitable pairs, $m\to E$ and $r\to0$ by $Hw+V_*w=Ew$. The section intensities converge smoothly to one, by differentiating the defining rapidly converging series for $Z$. Thus both absolute defect sums go to zero (e.g. integrate by parts four times in the larger Fourier direction). For each fixed trial there are arbitrarily good finite upper estimates on the sums by the shell bound and arbitrarily precise interval evaluations of the finite expressions. The gap therefore tends to zero on a subsequence, with slack in all required checks. Enumeration eventually finds a successful tuple. This is a computability argument, not a running-time estimate.


## Recovering the window

For an interval of width $\delta$ coming from the test, decompose $q=cw+y$ with $y\perp w$. Then
$$
 .52\|y\|_H^2\le\langle q,(H+V_*-E)q\rangle=\|q\|_H^2-E\le\delta .
$$
Since $1-|c|\le1-c^2=\|y\|_2^2$, the actual finite Hermite vector satisfies
$$
 \min_{\pm}\|a\pm w\|_H\le D_0+\sqrt{\delta/.52}+\sqrt{1.021}\,\delta/.52.
$$
Include an arbitrarily small requested upper bound on this expression as an additional strict check. The same subsequence proves termination. Fixing the overall sign by the zeroth Hermite coefficient is unambiguous once the error is less than $1/2$.


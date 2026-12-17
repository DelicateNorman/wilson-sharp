# From a weak unit section to a Schwartz window

We give a local argument for the [balanced minimizer](section.md), including the critical two-dimensional step. It uses the sphere conservation-law idea of Hélein and the logarithmic-potential estimate of Wente; for background see [Di Fratta, introduction, pp. 2–3](https://arxiv.org/pdf/2606.22468v2). Here there is also a magnetic connection, so we give the details rather than invoking the unforced harmonic-map theorem.

## A conserved current

On a small disk write the section as a unit quaternion $w=w_0+w_1\mathbf j$, with complex coordinates using $\mathbf i$. Then $D_i=\partial_i+A_i$ with left multiplication by $A_1=0$, $A_2=\pi x\mathbf i$. Only local coordinates are needed. Let
$$
 \alpha_i=\overline w D_iw
$$
where the bar now means quaternion conjugation. These $L^2$ currents are imaginary since $w$ has unit norm. For any compactly supported smooth imaginary quaternion $\xi$, use the test $w\xi$ in the weak equation. It is tangent, and $D_i(w\xi)=(D_iw)\xi+w\partial_i\xi$. The first term is orthogonal to $D_iw$, so $\int\sum_i\alpha_i\cdot\partial_i\xi=0$. Thus the current is divergence free. On a smaller disk write $\alpha=(-\partial_2 b,\partial_1 b)$ with $b\in H^1$. For example mollify in the original disk, integrate the resulting curl-free rotated field on the smaller disk, subtract each potential's mean and pass to the $H^1$ limit by Poincaré.

Since $\partial_iw=w\alpha_i-A_iw$, distributionally
$$
 \Delta w=-(\partial_1 w)(\partial_2 b)+(\partial_2 w)(\partial_1 b)
            -\sum_i\partial_i(A_iw).
$$
The product rule for the divergence of $w\alpha$ follows by smooth approximation of $w$ in $H^1$ and the $L^2$ current bound. The first terms are sums of scalar Jacobians and the last term is locally $L^2$.

## Continuity

Cut the Jacobian factors off outside a smaller disk, retaining them on a neighborhood of the point of interest. For smooth compactly supported real factors $a,c$ the potential of $a_1c_2-a_2c_1$ with kernel $\log|z|/(2\pi)$ is bounded in absolute value by $\|\nabla a\|_2\|\nabla c\|_2/(2\pi)$. Indeed, in polar coordinates around any evaluation point it equals
$$
 -\frac{1}{2\pi}\int_0^\infty \int_0^{2\pi}
       (a-\overline a(r))\,c_\theta\,d\theta\,\frac{dr}{r},
$$
with circular mean $\overline a(r)$. Integrate the radial derivative of $\int a c_\theta\,d\theta$ against $\log r$ (the inner boundary term vanishes by smoothness). Apply circle Poincaré and Cauchy–Schwarz. By bilinearity, smooth compact approximations converging in $H^1$ give uniformly convergent continuous potentials, with the intended Laplacian since the Jacobians converge in $L^1$. The potential of the cut-off $L^2$ term is continuous by local square integrability and translation continuity of the log kernel. The remaining distribution is harmonic on the inner disk. This proves continuity of $w$.


## Smoothness

On a relatively compact patch, expansion of the equation gives $\Delta w=F$ with $|F|\le C(1+|\nabla w|^2)$. Write $I(r)=\int_{B_r}|\nabla w|^2$ for disks there, and let $h$ be the componentwise harmonic function with trace $w$ on the disk. It minimizes ordinary Dirichlet energy for that trace and is continuous up to the boundary by the Poisson representation. The maximum principle gives $\|w-h\|_\infty\le\operatorname{osc}_{B_r}w$ using the diameter of the image. Testing with $w-h$ gives
$$
 \int_{B_r}|\nabla(w-h)|^2\le C\,\operatorname{osc}_{B_r}w\,[I(r)+r^2].
$$
Indeed $w-h$ is bounded and has zero trace; extend by zero, using the bounded $H^1$ test identity above. The harmonic part contributes zero. Subharmonicity of $|\nabla h|^2$ yields for $0<\theta<1$
$$
 I(\theta r)\le 2\theta^2 I(r)+2 C\,\operatorname{osc}_{B_r}w\,[I(r)+r^2].
$$


Choose $\theta=1/64$, then take the radius uniformly small on compact subsets so the coefficient of $I(r)$ is at most $\theta^{3/2}$. Iteration gives $I(r)\le C' r^{3/2}$: after dividing by $(\theta r)^{3/2}$, the additive errors sum as a geometric series in $\sqrt r$; use monotonicity between successive radii. In particular the same growth bound holds for the integral of $|F|$ on small disks.

The gradient of the logarithmic potential of $F$ cut off inside the patch is locally bounded near points where the cutoff equals one. Indeed the kernel is bounded by a constant times reciprocal distance, so the annuli of radii $2^{-j}r$ contribute at most $C''(2^{-j}r)^{1/2}$ each, uniformly on a compact subpatch. This integral represents the distributional gradient by local integrability. The remaining harmonic function is smooth. Therefore $\nabla w$ is locally bounded and so is $F$. Interior Poisson $W^{2,p}$ estimates for finite $p>2$ and Sobolev embedding give $C^{1,\alpha}$ locally for some $\alpha>0$. The expression for $F$ is smooth in position, $w$ and $\nabla w$; interior Schauder estimates now iterate to all orders. Returning via [coefficient extraction](section.md) proves the asserted Schwartz regularity.


# A sphere in every fiber

Use the notation of the [theorem](sharp.md). For $r=0,1$ write
$$
 (Zw)_r(x,y)=\sum_{l\equiv r\ (2)}w(x+l)e^{\pi i l y}.
$$
This is a unitary identification of $L^2(\mathbb R)$ with pairs of complex $L^2$ functions on a unit square: at fixed $x$ each congruence class gives an orthonormal Fourier basis on $0<y<1$. Extend a pair $u=Zw$ by
$$
 u(x+1,y)=e^{-\pi i y}P u(x,y),\qquad
 u(x,y+1)=Q u(x,y),
$$
where $P$ interchanges the entries and $Q=\operatorname{diag}(1,-1)$. The rules are compatible since $PQ=-QP$. Call such pairs sections. The operators
$$
 D_1=\partial_x,\quad D_2=\partial_y+i\pi x,\quad
 D=(D_1,D_2)
$$
respect these transitions. In this notation single-index $D$ denotes differentiation; double-index $D_{jk}$ denotes a displacement. We use the same letter for a vector and its section where unambiguous. Scalar products in real variations are real parts of complex scalar products.

The displacements become precisely the characters specified in the theorem. They give a commutative representation and compose by adding indices. The $j$-th Fourier coefficient in $y$ of $|u(x,y)|^2$ is the window sum with one factor conjugated. In particular the window condition is $|u|^2=1$. Equivalently,
$$
 \langle w,D_{jk}w\rangle=\delta_{j0}\delta_{k0}
$$
by Fourier uniqueness. For a general section the intensity is in $L^1$; equality almost everywhere suffices. For smooth sections the equality is pointwise. Reality and evenness of the window are precisely invariance under
$$
 Cu(x,y)=\overline{u(x,-y)},\qquad Ru(x,y)=u(-x,-y)
$$
respectively. These are commuting real isometric involutions preserving the transition rules.

## Regularity of coordinates

The Schwartz class corresponds exactly to smooth sections. In one direction differentiate absolutely convergent sums. Conversely, extract the $l$-th coefficient of component $r=l\bmod 2$ on $0\le x\le1$ by integrating against $e^{-\pi i l y}$ over a unit $y$ interval. Integration by parts in $y$ has no boundary terms by the second transition rule; all $x$ derivatives of these coefficients decrease faster than any power of $|l|$, uniformly in $x$. The first rule matches the endpoint derivatives of consecutive intervals of the recovered window.

The oscillator form domain corresponds exactly to locally $H^1$ sections, and
$$
 \|w\|_H^2:=\langle w,Hw\rangle=\pi^{-1}\|Du\|_2^2,\qquad
 H=-\pi^{-1}(D_1^2+D_2^2).
$$
Indeed $D_1$ gives the derivative and $D_2$ the multiplier $i\pi f$ under the identification. For the forward form-domain statement approximate by smooth compactly supported windows using cutoffs and smoothing. The local $H^1$ norms of sections on bounded sets are controlled by the form norm (the oscillator has bottom one). Conversely, coefficient extraction gives functions in $H^1(0,1)$ with matching traces, hence a global weak derivative by summing over intervals. Parseval applied to the two covariant derivatives proves the identity. The same identity follows by integration by parts on sections, with canceling boundary terms. Both $C$ and $R$ preserve the form.

## Minimizing the balanced energy

Let $E$ be the infimum of $\langle w,Hw\rangle$ on locally $H^1$ unit sections fixed by $C,R$. This is a relaxation of the balanced Schwartz problem. There is a competitor: the explicit corrected trial in the [finite data](bounds.md) uses no existence theorem. Alternatively normalize the section of $h_0=e^{-\pi f^2/2}$ by its pointwise length. The nonconstant coefficients of $|Zh_0|^2$ have absolute sum $\sum_{(j,k)\ne0}e^{-\pi(j^2+k^2)}<1$ by Gaussian integration and a geometric majorant.


By weak compactness and compact embedding on bounded squares, a minimizing sequence has a subsequence converging weakly in local $H^1$ and strongly in local $L^2$. One can work on a square with a full cell of overlap in each direction and then extend. The symmetries, transition rules and unit length survive. Lower semicontinuity yields a minimizer, denoted by $w$ in either representation.

For bounded $H^1$ test sections $\varphi$ the derivative at zero of the energy of
$(w+t\varphi)/|w+t\varphi|$ exists by the Sobolev chain rule and dominated convergence, since the denominator stays bounded below. The derivative vanishes for tests fixed by both involutions. It is a real linear functional invariant under the two involutions, so averaging each test over the four group elements proves vanishing on **all** such tests. Thus locally, even in disks crossing a seam or a symmetry line,
$$
 \int Dw\cdot D\varphi=\int |Dw|^2 (w\cdot\varphi).
$$
Here the dots are real inner products, summed over derivative directions on the left. Indeed $w\cdot D_iw=0$; a compactly supported test on a disk of diameter less than one extends by the transitions. This gives the weak equation
$$
 Hw=M w,\qquad M=|Dw|^2/\pi,\qquad \int M=E.
$$
Initially $M$ is only integrable. The [regularity argument](smooth.md) proves $w$ is a smooth section, hence corresponds to an admissible Schwartz window. This proves attainment for $H$; a separate [scale comparison](scales.md) is required for $J$.


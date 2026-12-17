# Controlling the normal multiplier

Let $w$ be a [smooth balanced minimizer](smooth.md) of energy $E$, with $Hw=Mw$, $M=|Dw|^2/\pi$. Throughout, use the [finite estimates](bounds.md) on the unit trial $u$, the operator $A=H+V$ and its trial mean $\mu$. The function $V$ is real, smooth, separately even and mean zero. Thus $\langle w,Aw\rangle=E$ by the constraint. We will control the true supporting potential
$$
 V_*=E-M
$$
in $L^2$ on the unit torus. It belongs to $\mathcal V$ by the two symmetries and its definition.

## A small error in energy norm

Write $w=a u+p$, $p\perp u$, choosing sign so $a\ge0$, and let $t=\|p\|_2$. Both windows are real and even. Since $\langle h_0,u\rangle>.998$, the squared ground-state component of $p$ is at most $(1-.998^2)t^2$. The next even level of $H$ is 5. Thus
$$
 \langle p,Hp\rangle>4.98t^2\quad(t>0),\qquad
 \langle p,(A-\mu)p\rangle\ge2.7t^2,
$$
using $\|V\|_\infty<1.2$ and $\mu<1.021$. It follows that
$$
 2.7t^2-2\cdot10^{-6}t\le E-\mu\le3\cdot10^{-12},
$$
by the residual bound $\|(A-\mu)u\|_2<10^{-6}$. Hence $t<2\cdot10^{-6}$ and
$$
 \|p\|_H^2\le 3\cdot10^{-12}+2\cdot10^{-6}t+2.221t^2<16\cdot10^{-12}.
$$

Setting $g=w-u$ and using $1-a\le t^2$ and $\|u\|_H^2<1.03$ gives
$$
 \|g\|_2<3\cdot10^{-6},\qquad \|g\|_H<10^{-5}.
$$
In particular $\langle h_0,w\rangle>.997$, so $\|z\|_H^2\ge4.9\|z\|_2^2$ for every even $z\perp w$ in the form domain, including complex $z$. Also $|E-\mu|<3\cdot10^{-12}$ by the two-sided quadratic estimate (minimize the left side in $t$; the upper bound is strict by the finite check).

## Two differential estimates

For any smooth section or list of sections $z$, its length is periodic, with gradient bounded by $|Dz|$ almost everywhere. On the unit torus
$$
 \|z\|_4^2\le\|z\|_2(\|z\|_2+2\|Dz\|_2).
$$
Indeed bound $|z(x,y)|^2$ by its horizontal average plus the horizontal integral of $2|z||D_1z|$; use the vertical version for the other factor in $|z|^4$ and integrate. In particular $\|z\|_4^2\le5\|z\|_H^2$ for one section by $H\ge1$, extending by density.


Also
$$
 \|D^2g\|_2^2:=\sum_{i,j}\|D_iD_jg\|_2^2
 =\pi^2\big(\|Hg\|_2^2+2\|g\|_2^2\big).
$$
Move $\pi H$ past $D_j$ in $\sum_j\langle D_jg,\pi H D_jg\rangle$. Since $[D_1,D_2]=i\pi$, the commutators are $2i\pi D_2$ and $-2i\pi D_1$; integration by parts gives the extra $2\pi^2\|g\|_2^2$.


## An $L^2$ bound, without assuming small second derivatives

Put $m_0=\mu-V$, $d=\|M-m_0\|_2$, and $R=(A-\mu)u$. Pointwise,
$$
 |Du|^2/\pi=m_0|u|^2+u\cdot R+\Delta |u|^2/(2\pi).
$$
By the [density sums](bounds.md), $\||u|^2-1\|_\infty\le\eta$ and $\|\Delta |u|^2\|_\infty\le4\pi^2\tau_2$. Hence
$$
 \||Du|^2/\pi-m_0\|_2
 \le 2.221\eta+\sqrt{1+\eta}\,10^{-6}+2\pi\tau_2<.00015,
 \qquad \|Du\|_4/\sqrt\pi<1.5 .
$$
The identity $Hg=(M-m_0)w+m_0g-R$ and **pointwise** $|w|=1$ give $\|Hg\|_2<d+10^{-5}$. Define $\xi=\|Dg\|_4/\sqrt\pi$. Apply both differential estimates above to obtain
$$
 \xi^2\le \|g\|_H\left(\|g\|_H+
 2\sqrt\pi\sqrt{\|Hg\|_2^2+2\|g\|_2^2}\right)
 \le 4\cdot10^{-5}(d+2\cdot10^{-5}).
$$
On expanding $|Dw|^2$ we now have
$$
 d\le .00015+3\xi+\xi^2 .
$$
This forces $d<.002$: otherwise divide by $d$ and insert the upper bound on $\xi$. Each term on the right after division is nonincreasing for $d\ge.002$, and the sum at $.002$ is below $.51$. It follows that
$$
 \|V_*-V\|_2\le d+|E-\mu|<.004.
$$


## Simple ground state and duality

Put $A_*=H+V_*$. For the perturbation the form bound is
$$
 |\langle z,(V_*-V)y\rangle|
 \le .02\,\|z\|_H\|y\|_H
$$
by Hölder and the first differential estimate. We have $A_*w=Ew$. On the even form domain perpendicular to $w$,
$$
 \langle z,(A_*-E)z\rangle\ge .98\|z\|_H^2-2.221\|z\|_2^2
 \ge .52\|z\|_H^2 .
$$
Consequently $w$ spans the even ground space. Every balanced minimizer has this ground energy for $A_*$ by the constraint, hence equals $\pm w$ in the real class. For any $V'\in\mathcal V$, testing on $w$ gives $\lambda_{\min}^{\rm even}(H+V')\le E$. Equality forces $(V'-V_*)w=0$ by ground-state equality, so $V'=V_*$ by unit length and continuity. This proves the balanced dual formula and uniqueness on both sides. To identify $E$ with $J_*$ see the [scale comparison](scales.md).


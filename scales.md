# Why the scale is exactly balanced

Use $w,E,A_*,V_*$ from the [balanced proof](normal.md). Set
$$
 L=\partial_f^2/\pi+\pi f^2,\qquad H_s=H+sL.
$$
For any admissible $z$ the product satisfies
$$
 J(z)=\min_{-1<s<1}\frac{\langle z,H_sz\rangle}{\sqrt{1-s^2}} .
$$
Indeed for $x=\sqrt{(1+s)/(1-s)}$ the quotient is
$\pi x\|fz\|_2^2+(\pi x)^{-1}\|z'\|_2^2$. Both summands have positive coefficients and $x$ runs through all positive scales.

The unitary $\mathcal Fz(f)=2^{-1/2}\widehat z(f/2)$ interchanges the two terms of $H$, preserves the real even subspace and sends $D_{jk}$ by conjugation to $D_{k,-j}$. In particular it preserves feasibility and is an involution on the even subspace. By uniqueness $\mathcal Fw=\pm w$ and the sign is positive by nonzero overlap with $h_0$, fixed by $\mathcal F$. Hence $J(w)=E$. We still have to rule out a better or equal product at **any other scale**, also for other windows.

## Small scales of imbalance

Take $B=L+V_1$, where $V_1=.85(B_{01}-B_{10})$ uses the [sign averages](bounds.md). Then $\mathcal F B\mathcal F^{-1}=-B$ and $\langle w,Bw\rangle=0$. Also
$$
 |\langle y,Bz\rangle|\le2.7\|y\|_H\|z\|_H
$$
by Cauchy–Schwarz for the two form components and $\|V_1\|_\infty\le1.7$. Let $|s|\le .01$ and put $T=A_*+sB-E$. For even $y\perp w$,
$$
 \langle y,Ty\rangle\ge .97\|y\|_H^2-2.238\|y\|_2^2\ge .5\|y\|_H^2 ,
$$
since $H_s\ge .99 H$ and $\|y\|_H^2\ge4.9\|y\|_2^2$.


Use the four-mode response $v$ from the finite data. Its indices are $2\bmod 4$, so $\mathcal Fv=-v$ by the Hermite Fourier rule (or conjugate the raising operator). Hence $v\perp w$. With $A=H+V$ and the trial $u,\mu$, we have
$$
 \|v\|_H^2<.4,\quad
 \|(A-\mu)v+Bu\|_2<.1,\quad
 \langle v,(A-\mu)v\rangle+2\langle v,Bu\rangle>-.32.
$$
The form norm of $T-(A-\mu)$ relative to $H$ is less than $.048$ by $.02+.027+|E-\mu|$. Moreover $|\langle y,B(w-u)\rangle|\le 2.7\cdot10^{-5}\|y\|_H$. Thus
$$
 \begin{aligned}
 |\langle y,Tv+Bw\rangle|
 &\le (.1+.048\sqrt{.4}+2.7\cdot10^{-5})\|y\|_H\le .14\|y\|_H,\\
 \langle v,Tv\rangle+2\langle v,Bw\rangle
 &\ge -.32-.048\cdot .4-5.4\cdot10^{-5}\sqrt{.4}>-.34 .
 \end{aligned}
$$

Write a real even admissible $z$ as $z=a(w+sv)+y$ with $a=\langle w,z\rangle$, $y\perp w$. Then $|a|\le1$. Since $Tw=sBw$,
$$
 \langle z,Tz\rangle\ge
 .5\|y\|_H^2-2|as|\cdot .14\|y\|_H-.34a^2 s^2
 \ge-(.34+2\cdot .14^2)s^2\ge-.38s^2 .
$$


Both potentials $V_*$ and $V_1$ have zero expectation on $z$. For $0<|s|\le.01$,
$$
 \langle z,H_sz\rangle\ge E-.38s^2>E(1-s^2/2)\ge E\sqrt{1-s^2}
$$
using $E\ge1$. For $|s|\ge.008092$ the independent [outer certificate](bounds.md) gives a normalized value greater than $1.020373>E$. The two ranges overlap. Thus equality in the product optimum requires $s=0$, where the only real even minimizers are $\pm w$. This completes the scale argument and proves the [theorem](sharp.md) apart from its [evaluation procedure](precision.md).


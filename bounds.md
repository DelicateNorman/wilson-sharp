# Finite certificate and its interpretation

The following specifies all numerical inputs. The two unchanged files [verify.py](verify.py) and [witness.json](witness.json) are from the [earlier interval proof](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/69ebd4dd758c175cccdfca1662ab0e73c9f5b938/wilson/proof.md). Run [constants.py](constants.py) for the checks in this proof, including extra estimates not needed there. All displayed terminating decimals are exact.

Use the even Hermite basis $h_{2i}$ of $H$ with $h_0=e^{-\pi f^2/2}$ and normalized powers of $(\sqrt\pi f-\partial_f/\sqrt\pi)/\sqrt2$ as raising operator, so $Hh_n=(2n+1)h_n$. Let $B_{jk}$ be the average of $D_{\pm j,\pm k}$ over four equally weighted choices, including repetitions. The real polynomial potential $V$ has the following coefficients multiplying the indicated averages, with a separate copy for each listed pair.

| Pairs | Coefficient |
|:--|--:|
| $(1,0),(0,1)$ | $.4689576$ |
| $(1,1)$ | $.11042868$ |
| $(2,0),(0,2)$ | $-.0118604$ |
| $(2,1),(1,2)$ | $-.00232644$ |
| $(2,2)$ | $-.00011003$ |
| $(3,0),(0,3)$ | $.00020371$ |
| $(3,1),(1,3)$ | $.00005348$ |

Write
$$
 A=H+V,\quad V_1=.85(B_{01}-B_{10}),\quad
 B=L+V_1,\quad A+sB=H_s+V+sV_1
$$
with $L=\partial_f^2/\pi+\pi f^2$, $H_s=H+sL$. The sum of absolute coefficients of $V+sV_1$ is convex and less than 1.2 at $s=0,.6$; negative $s$ gives the same bound by transposition. Every such potential has mean zero. Each row of the witness lists $10^6s$ and integer coefficients on indices $0,2,\ldots,118$ to be divided by their Euclidean norm. The zero row defines $u$; put $\mu=\langle u,Au\rangle$.

## Full-space moment checks

Define
$$
 v=(-2143 h_2+825h_6+320h_{10}+83h_{14})/10000 .
$$
The code verifies:
$$
 \begin{gathered}
 \langle h_0,u\rangle>.998,\qquad \langle u,Hu\rangle<1.03,\qquad
 1.0203726701839<\mu<1.0203726701840,\\
 \rho:=\|(A-\mu)u\|_2<10^{-6},\qquad
 \mu-\rho^2/(5-1.2-\mu)>1.0203726701835,\\
 \|v\|_H^2<.4,\qquad
 \|(A-\mu)v+Bu\|_2^2<.01,\qquad
 \langle v,(A-\mu)v+2Bu\rangle>-.32.
 \end{gathered}
$$


Here is how finite arithmetic suffices. In the section representation, displacements multiply as characters. For finite polynomials in them use full convolution **before** taking matrix elements. The differential terms are finite because $L$ connects $n$ to $n+2$ with coefficient $\sqrt{(n+1)(n+2)}$ and to $n-2$ by the transpose; we keep index 120. For example the response norm is the norm of $p+Vv+V_1u$ with $p=(H-\mu)v+Lu$. After squaring the three purely potential contributions are
$$
 \langle v,V^2v\rangle+2\langle v,VV_1u\rangle+\langle u,V_1^2u\rangle.
$$
In particular no displacement tail is lost by squaring a finite block.

For $z=\sqrt{2\pi}(j+ik)$ the generating function for $M_{ab}=\langle h_a,D_{jk}h_b\rangle$ is
$$
 \sum_{a,b}\frac{M_{ab}X^aY^b}{\sqrt{a!b!}}=
 e^{-|z|^2/2}\exp(XY+zX-\overline zY).
$$
Indeed the Gaussian ground overlap has phase $e^{2\pi i jk}=1$, and commuting the lowering operator through the displacement adds $z$; the two derivative equations have factors $Y+z$ and $X-\overline z$. These identities give the recurrences used by the checker. On even indices taking the real part implements the sign average since reflection reverses both signs and conjugation reverses $k$.

## A trial satisfying every constraint

For $r_{jk}=\langle u,D_{jk}u\rangle$ define the three absolute sums over nonzero pairs with weights $1$, $|j|+|k|$ and $j^2+k^2$, respectively. The verified inequalities are
$$
 \eta<1.8\cdot10^{-7},\quad \tau<8.15\cdot10^{-7},\quad \tau_2<2\cdot10^{-5}.
$$


The checker sums the square $|j|,|k|\le12$. Here and in the [precision procedure](precision.md) the following tail bound applies to any unit trial with $N$ available even modes up to $n=2(N-1)$. On shell $l=\max(|j|,|k|)$ put $t_l=2\pi l^2$. For $t_l\ge 2n+1$ an upper bound for **each** of the three shell sums is
$$
 F_l=8l(2l)^2 N\,e^{-t_l/2+n^2/t_l}t_l^n/n!.
$$
Indeed in the generating function expansion the term with $p$ copies of $XY$ has modulus at most that of the zero-copy term times $(n^2/|z|^2)^p/p!$. The factors $|z|^a/\sqrt{a!}$ increase to index $n$ on these shells. Sum with the unit vector's absolute coefficient sum at most $\sqrt N$, then use decrease of the majorant with $|z|^2\ge t_l$. The next-shell ratio is at most $\exp((2n+3)/l-\pi(2l+1))$, a decreasing bound. For $n=118$ and $l=13$ this is below $1/2$ and $2F_{13}<10^{-40}$.

Now $|Zu|^2=1+R$ where the Fourier coefficients of $R$ are these nonconstant correlations (signs immaterial by symmetry). Define $q$ by $Zq=(1+R)^{-1/2}Zu$. The symbol is smooth, positive and separately even, so $q$ is real, even, Schwartz and feasible. The binomial expansion in absolutely summable coefficients gives
$$
 \|q-u\|_2\le d_0=(1-\eta)^{-1/2}-1,\quad
 \|q-u\|_H\le D_0=d_0\|u\|_H+
 \frac{\sqrt\pi\,\tau}{(1-\eta)^{3/2}} .
$$


Indeed the first weighted coefficient sum of $R^p$ is bounded by $p\tau\eta^{p-1}$ by subadditivity, and a displacement increases the form norm by at most $2\sqrt\pi(|j|+|k|)$ on a unit vector by differentiating its character. Since $A$ has the same expectation as $H$ on feasible windows and both $u,q$ have norm one, expansion with $A-\mu$ yields
$$
 E\le \langle q,Hq\rangle
 \le \mu+2\rho d_0+D_0^2+1.2d_0^2 .
$$
The excess bound is strictly less than $3\cdot10^{-12}$ and the total is below $1.0203726701865$.

## Outer scales and the central lower bound

On the even space the normalized oscillator $H_s/\sqrt{1-s^2}$ has eigenvalues $1,5,9,\ldots$ by dilation. Thus the second eigenvalue of $A+sB$ is at least $\beta_s=5\sqrt{1-s^2}-1.2$ for $|s|\le.6$, by min-max. For each trial row let $\mu_s$ and $\rho_s$ denote its mean and residual norm for $A+sB$. We check $\mu_s<\beta_s$ at the nodes used below. The ground eigenvalue is at least
$$
 b_s=\mu_s-\rho_s^2/(\beta_s-\mu_s),
$$
since the polynomial $(X-\lambda_{\min})(X-\beta_s)$ is nonnegative on the spectrum; take its trial expectation. At zero this gives the displayed central lower bound on $E$.


For each consecutive pair of nodes from $.008092$ to $.6$, let $m$ be their midpoint. At both endpoints $s$, the checker verifies
$$
 b_s>1.020373\, (1-ms)/\sqrt{1-m^2}.
$$
This is the tangent majorant of $1.020373\sqrt{1-s^2}$. Every fixed unit vector expectation of $A+sB$ is affine, hence exceeds the tangent on the entire interval. On feasible vectors all multiplier terms drop out.

For $.6\le s<1$ the normalized ground vector is $h_x(f)=x^{1/4}e^{-\pi x f^2/2}$ for $x=\sqrt{(1+s)/(1-s)}\ge2$. Its $D_{01}$ expectation is $e^{-\pi/x}$, versus zero on an admissible $z$. The difference is at most $2\sqrt{1-|\langle z,h_x\rangle|^2}$, the trace norm of the difference of their projectors by diagonalization on their span. The normalized oscillator gap 4 therefore gives energy at least $1+e^{-2\pi/x}\ge1+e^{-\pi}>1.020373$. Negative $s$ follows by the [scaled Fourier symmetry](scales.md).


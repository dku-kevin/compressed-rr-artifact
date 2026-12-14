# A lower bound for five-bit reports on 128 coordinates

Under the uniform prior on distinct pairs we prove
\(10^6 I(X;T\mid Y)>7.99388\), where \(T\) is the transcript and \(Y\)
the decoded report. This bounds the maximum over priors from below.
The proof conditions on the public state and compares the posterior given
the transcript with the posterior given the report. A common function of
row weight lets us average bounds from different tests, even though the
distribution of weights within a state need not be binomial.

This note expands the lower-bound argument in Parts A and B of the electronic supplement. Section labels A1–B3 and equation numbers are local to this note.

Run `python -IB verify.py` in this directory. The [verifier](verify.py) uses the
Python standard library and exact rational arithmetic. It checks the following
finite inequalities in the argument.

| Section | Check | Rectangles in \((\ell,x)\) |
|---|---|---:|
| A1 | Unscaled posterior test | 140 |
| A2–A3 | Scaled test with diagonal tensor entries | 1,190 |
| B1–B3 | Repeated tensor indices in the central region | 152 |

The verifier also computes the row bounds on all 129 possible weights.
Each rectangle covers its entire continuum by inequalities. The numerical
enclosure at the end concerns the value of the lower bound.

<a id="a1"></a>

## A1. Entropy and weighted column moments

Take the uniform prior on the unordered pairs. The only assumptions are the prescribed output law, the transcript likelihood ratio bound \(H^2/L^2\), public randomness independent of the input and at most 32 addresses per state. A full-domain protocol restricted to pairs still satisfies these hypotheses. The argument first gives a posterior test valid in every state. Include independent decoder coins in the public state. Conditional on the original transcript and the report, these coins are independent of the input, so this does not change the conditional information. We always use natural logarithms in the test and measure mutual information in bits.

The function **verify_moments** implements the estimates in A1. A square root in an upper bound is enclosed using \((1+\lfloor10^{12}\sqrt u\rfloor)10^{-12}\), computed by integer square root. Subtracting \(10^{-12}\) gives a lower enclosure.

### 1. State measure and entropy test

Use \(n=128,\ r=31,\ H=21/19,\ L=11/13,\ g=H-L,\ b=HL,\ h=H^2,\ U=H^2+L^2,\ p=19/32,\ c=1-2p\). Write \(\langle F\rangle=n^{-2}\sum_{i\ne j} F_{ij}\), using ordered pairs. Write \(E_i,E_{ij}\) for uniform averages with replacement, hence including the diagonal. A uniformly chosen ordering of the input pair adds no information.

In a state, let \(y_{ai}\) be the bit at column \(i\) in address row \(a\), padding to 32 rows. Put
\[
 p_a=E_i y_{ai},\quad c_a=1-2p_a,\quad l_a=p_a(1-p_a),\quad
 v_{ai}=L+g y_{ai},\quad m_{aij}=v_{ai}v_{aj},\quad
 Z_a=\tfrac{n}{n-1}\langle m_a\rangle .
\]
The prescribed law for input \(\{i,j\}\) assigns probability \(Q(y_a)m_{aij}\) to row \(y_a\), where \(Q=\mathrm{Ber}(p)^{\otimes n}\). The native posterior given this report is proportional to \(m_a\). Weight the joint state and address law under the pair prior by \(1/Z_a\). The new measure has total mass one and report marginal \(Q\), since the original report probability is \(Q(y_a)Z_a\). Distinct addresses that return the same report remain distinct under this weighting. Let \(\rho_a\) be the new conditional address probabilities in the state, and \(E_a\) the average with these weights. Write \(E_s\) for the new state law. Thus \(E_s E_a\) on functions of \(p_a\) is exactly the binomial average with parameter \(p\).

For a row with two or more ones and two or more zeros, the transcript posterior divided by the native posterior is constant across all matching pairs (00 and 11). Indeed the extremal 11 to 00 privacy ratio is attained after decoding, so every nonnegative transcript slack for each such comparison vanishes almost surely. A superscript star replaces an array by its weighted mean with weights \(m_{aij}\) on the matching class of row \(a\), leaving mixed entries unchanged. On weights \(0,1,127,128\), temporarily use the identity instead.

Let \(t=2\cdot.0574/(n\lambda_0)\), with \(\lambda_0\) defined below, and take any symmetric state-dependent arrays \(f,G\) with \(\langle f\rangle=0\). Use a correction \(\chi_a\) depending only on the input and report. Set \(F_a=f^*-\chi_a\) and \(\bar G=n\langle G\rangle/(n-1)\). The posterior KL variational bound with test \(-t F_a-t^2 G^*/6\) gives
\[
 \frac{n-1}{n}\ln(2)\,I(X;T\mid Y)
 \ge E_s E_a\left[
 t\langle m_a\chi_a\rangle-\frac{t^2}{6}\bar G\langle m_a\rangle+
 \left\langle m_a(1-\exp(-t F_a-t^2G^*/6))\right\rangle\right]. \tag{1}
\]
Indeed the actual posterior expectation of a test determined by the state averages to its uniform input average within each state under the original law. The star operation preserves this average because on matching pairs the actual posterior is proportional to \(m_a\). The expectation of \(\chi\) is prescribed by exactness. The posterior inequality is \(D(P\Vert B)\ge -E_P u-\ln E_B e^{-u}\), obtained by comparing \(P\) to the normalized exponential tilt of \(B\). Using \(-\log u\ge 1-u\) on the native exponential average gives the displayed linearized version.

### 2. Weighted column quantities

Until averaging over states, fix one state and use its conditional address distribution. Use
\[
 \ell=E_a l_a,\quad \ell_0=p(1-p)(n-1)/n,\quad
 \lambda=\ell/r,\quad \lambda_0=\ell_0/r,\quad m=1/(n-1),\quad
 u=\lambda_0+m(\ell-\ell_0),\quad u_*= \lambda_0-m\ell_0.
\]
Define 32-vectors \(X_i=(\sqrt{\rho_a}(y_{ai}-p_a))_a\),
\(v=(\sqrt{\rho_a}c_a)_a,\ w=(\sqrt{\rho_a}(L+gp_a))_a\).
Set
\[
 C=E_i X_i X_i^\top,\quad \mathcal T=E_i X_i^{\otimes 3},\quad
 K_{ij}=X_i^\top X_j,\quad d_i=v^\top X_i=K_{ii}-\ell,\quad s_i=w^\top X_i.
\]
The vectors \(X_i\) have mean zero, norm at most one, and \(C\) has trace \(\ell\). Put
\[
 \alpha=1/(n-2),\quad \beta=.019,\quad
 a_i=\alpha d_i+\beta s_i,\quad a_\infty=\alpha+\beta H .
\]
The subscript \(i\) distinguishes this additive correction from the row index \(a\). Use
\[
 f_{ij}=K_{ij}+a_i+a_j+m\ell,\qquad
 f^0_{ij}=K_{ij}+a_i+a_j+u,\qquad G_{ij}=(f^0_{ij})^2.
\]
In particular \(\langle f\rangle=0\). Write \(J_a=\langle m_a 1_{\rm match}\rangle\ge j_0=b^2/U-h/n>0\), by minimizing \(H^2 p_a^2+L^2(1-p_a)^2\) and subtracting diagonal mass. Take \(\chi_a=-u_*\) on mixed pairs and \(U l_a u_*/J_a\) on matching pairs. Then \(F_a=f^0\) on mixed pairs.

The verifier checks \(|t F_a+t^2G^*/6|\le.14\) by the triangle inequality using \(|K_{ij}|\le1,\ |a_i|\le a_\infty,\ |\chi_a|\le u_*\max(1,U/(4j_0))\). Therefore using the matching average on **all** rows in (1) loses at most one per exceptional row in the measure \(E_s E_a\), since \(h(e^{.14}-e^{-.14})<1\). We subtract this exceptional mass once at the end.

With matching averages now used in every row, write \(M=E_a\langle 1_{\rm mix}G\rangle,\ S=E_a\langle m_a f\rangle,\ A_G=E_a\langle m_a(G-\bar G)\rangle\), and
\[
 V^2=E_a\left(\left\langle m_a1_{\rm match}
          (f-\chi_a+tG/6)\right\rangle\right)^2 .
\]
For all real \(x\), \(e^{-x-x^2/6}\le 1-x+x^2/3\), as the log ratio of right to left has derivative \(x^3/[9(1-x+x^2/3)]\). Use this on mixed pairs. On matching pairs use \(e^{-x}\le1-x+1.05x^2/2\) at \(|x|\le.14\), by summing the geometric tail with ratio \(.14/3\). In units of \(t^2 b/2\), the contribution in (1) is at least
\[
 \mathcal B=\frac{2S}{t b}-M+\frac{A_G}{3b}
                    -\frac{1.05}{j_0 b} V^2 .                       \tag{2}
\]
The \(G\) term accounts for both mixed and matching entries, including the cost of subtracting its uniform average.

### 3. Scalar variables

Let \(q=w/\|w\|\), \(\Pi=I-qq^\top\) of rank \(r\), and set
\[
 \Delta=C-\lambda\Pi,\quad x=\|\Delta\|_F,\quad y=\sqrt{E_i s_i^2},\quad
 z=\|v-cw\|,\quad A=|\ell-\ell_0|,\quad
 \eta_0=q^\top Cq\le y^2/L^2 .
\]
Here \(\Pi\) is in address space. No subspace containment of the reports is required. Directly
\[
 z^2=E_a (H+L)^2(p_a-p)^2,\qquad
 C_2=\operatorname{tr}(C^2)=\ell^2/r+x^2-2\lambda\eta_0 .
\]
Use any \(R\ge \lambda+x\) to bound the operator norm of \(C\). By splitting \(v=(v-cw)+cw\),
\[
 \|d\|_{L^2(i)}\le D=\sqrt R z+|c|y,\qquad
 \|a_i\|_{L^2(i)}\le T=\alpha\sqrt R z+|\alpha c+\beta|y .
\]
Since \(E_a m_{aij}=\|w\|^2+g(s_i+s_j)+g^2K_{ij}\), subtracting diagonal terms gives exactly
\[
 S/g^2=C_2-m\ell^2-\frac{1+2\alpha}{n} E_i d_i^2
       -\frac{2\beta}{n}E_i d_i s_i+
           \frac{2\beta(1-2/n)}{g}y^2.                             \tag{3}
\]
In particular the term with \(y^2\) pays for the rank-one direction discarded in \(\Pi\).

### 4. Mixed pairs and the cubic moment

The weighted fraction of rows mixed on a column pair is
\(H_{ij}=2\ell+d_i+d_j-2K_{ij}\), identically zero on the diagonal. Thus \(M=E_{ij} H_{ij}(f^0_{ij})^2\). Write \(a'=\alpha v+\beta w\), \(v'=v-4a'\), and let \(\mathcal T(v')=E_i(v'^\top X_i)X_iX_i^\top\). Expanding the square gives
\[
\begin{split}
 M={}&(2\ell-4u)C_2+2\ell u^2-2\|\mathcal T\|_F^2+
 2\langle\mathcal T(v'),C\rangle_F+4v^\top C^2 a'\\
 &+4u E_i d_i a_i+E_{ij} H_{ij}(a_i+a_j)^2 .                       \tag{4}
\end{split}
\]
Indeed \(E K_{ij}^3=\|\mathcal T\|_F^2\), and the term \(-8 E_{ij}a_i K_{ij}^2\) produces the \(-4a'\) in \(v'\).

Define \(Z(\ell)=[(1-4\alpha)\sqrt{1-4\ell}+4\beta H]^2\ge\|v'\|^2\). On an interval for \(\ell\) use \(Z=Z(\ell_{\min})\), \(k=.34,\ \theta=\max(k,Z/2)\). Split \(C=\lambda I-\lambda qq^\top+\Delta\). For the identity term use \(\operatorname{tr}\mathcal T(v')=E_i(d_i-4a_i)d_i\). For the \(qq^\top\) term use \(|v'^\top X_i|\le\sqrt Z\). The pairing with \(\Delta\) is at most \(\theta x^2+Z(\ell)\|\mathcal T\|_F^2/\theta\) after including the factor 2. Using \(0\le H_{ij}\le1\), (4) gives
\[
\begin{split}
 M\le{}&(2\ell-4u) C_2+2\ell u^2+\theta x^2+2\lambda D^2
 +(8\lambda+4R+4u)DT+2\lambda\sqrt Z\,\eta_0+2T^2\\
 &-\big(2-Z(\ell)/\theta\big)\|\mathcal T\|_F^2.                   \tag{5}
\end{split}
\]
For the cross term we used \(|v^\top C^2 a'|\le RDT\).

The diagonal tensor coordinates are \(\mathcal T_{aaa}=\rho_a^{3/2}c_a l_a\). With \(f_a=(|c_a|l_a)^{2/3}\), convexity of the cube on nonnegative arguments yields
\[
 \|\mathcal T\|_F^2\ge\sum_a (\rho_a f_a)^3
 \ge (E_a f_a)^3/1024\ge L_T(E_a f_a),\qquad
 L_T(v_0)=.115^2(3v_0-2\cdot.115)/1024.
\]
The coefficient in (5) is nonnegative and at least \(2-Z(\ell)/k\), a convex function. Let \(\gamma\) be its value at \(\ell_0\) for the latter function, and \(\kappa\) its derivative there. Let \(T_{\rm lin}=L_T(.211)\). All 129 possible \(f_a\) are less than .211 by exact verification. Applying the tangent inequality when \(L_T(E_a f_a)>0\), and using nonnegativity otherwise, proves
\[
 (2-Z(\ell)/\theta)\|\mathcal T\|_F^2\ge
 \gamma L_T(E_a f_a)-\kappa T_{\rm lin}(\ell_0-\ell)_+.               \tag{6}
\]
The verifier uses a positive lower bound for \(\gamma\) and an upper bound for \(\kappa\). If \(L_T(E_a f_a)<0\), the right side with these replacements is still nonpositive.

### 5. Bounding the quadratic test

Let \(B_i^K=E_j K_{ij}^2\), \(B_i=E_j[1_{i\ne j}G_{ij}]\), \(B=E_i B_i\). Use
\[
 b_K=\lambda D+x/2+\lambda y/L,\qquad
 b_F=b_K+2D/n+(4/n+2R+2u+2a_\infty)T .
\]
Then \(B_i^K\) and \(B_i\) have standard deviations at most \(b_K,b_F\), respectively. Indeed
\(B_i^K=X_i^\top C X_i=\lambda(\ell+d_i)-\lambda(q^\top X_i)^2+X_i^\top\Delta X_i\).
Use \(E_i\|X_i\|^4\le\ell\le1/4\) and \(E_i(q^\top X_i)^4\le\eta_0\). On including the diagonal in \(B_i\), the difference from \(B_i^K\) is \(2X_i^\top Ca'+(u+a_i)^2+E_j a_j^2\). Its standard deviation is bounded using \(\|X_i^\top Ca'\|_{L^2(i)}\le RT\). Removing the diagonal changes the bound by at most \(2(D+2T)/n\), since
\[
 |(\ell+d_i+u+2a_i)^2-(\ell+u)^2|\le2|d_i+2a_i|.
\]

Expanding \(A_G\) gives
\[
 A_G=2g E_i s_i B_i+g^2(\langle K G\rangle+m\ell B).
\]
The full average \(E_{ij}K_{ij}G_{ij}\) is
\(\|\mathcal T\|_F^2+2u C_2+4E_i a_i B_i^K+2a'^\top C^2 a'\).
For the diagonal, expand
\(E_i(\ell+d_i)(\ell+d_i+u+2a_i)^2\)
and use \(|d_i|\le1,\ 0\le\ell+d_i\le1\). Dropping nonnegative terms leaves
\[
\begin{split}
 A_G/(3b)\ge{}&-\frac{2g}{3b} y b_F+
 \frac{g^2}{3b}\left[2u C_2-4T b_K-
 \frac{\ell(\ell+u)^2+(3\ell+2u+1)D^2+4(2\ell+u+1)DT+4T^2}{n}\right].
                                                                    \tag{7}
\end{split}
\]
These standard deviation estimates use zero means of \(s_i,a_i\), avoiding a penalty for their correlation with constants.

### 6. Matching pairs

Fix row \(a\), write \(\nu_i=y_{ai}-p_a,\ Q_a=E_{ij}\nu_i\nu_j K_{ij},\ D_a=E_i\nu_i d_i,\ S_a=E_i\nu_i s_i\). Remove \(\beta(s_i+s_j)\) from \(f\). In row \(i\), the off-diagonal
sum of the remaining array is
\(-(\ell+d_i)+(n-2)\alpha d_i+(n-1)m\ell=0\).
By symmetry the column sums vanish as well. Thus each within-class sum
equals the pairing of this array with \(\nu_i\nu_j\). Subtracting the diagonal, using \(\nu_i^2=l_a+c_a\nu_i\), gives
\[
 \langle m_a 1_{\rm match}(f-\chi_a)\rangle
 = U[Q_a-\lambda l_a+(1/r-m)(\ell-\ell_0)l_a-\alpha c_a D_a]
       +\beta B'_a S_a ,
\]
where \(B'_a=2[h(p_a-1/n)-L^2(1-p_a-1/n)]\) and \(|B'_a|\le2h\).
The norms of \(D_a,S_a\) in \(L^2(\rho)\) are at most \(\sqrt R D,\sqrt R y\). For \(Q_a\), let \(\mathcal K\) be the integral operator on columns with kernel \(K_{ij}\) and uniform measure. Cauchy-Schwarz with \(\|\nu\|^2=l_a\le1/4\) implies
\[
 E_a(Q_a-\lambda l_a)^2\le
 \tfrac14\operatorname{tr}[\mathcal K(\mathcal K-\lambda I)^2]
 =\tfrac14\operatorname{tr}[C(C-\lambda I)^2]
 \le \tfrac14(\sqrt R x+\lambda y/L)^2 .
\]
Indeed \(E_a\nu_i\nu_j=K_{ij}\), the nonzero spectra coincide, and \(C-\lambda I=\Delta-\lambda qq^\top\).
For a cell \(x\le x_{\max}\), the full second moment of \(f^0\) gives
\[
 B\le \ell^2/r+u^2+x_{\max}x+2a_\infty T .
\]
Consequently
\[
 V\le U\left[\tfrac12\sqrt R x+\tfrac12\lambda y/L+
       (1/r-m)A/4+\alpha\sqrt R D\right]+2h\beta\sqrt R y+th B/6 .     \tag{8}
\]

### 7. Exact scalar certificate for \(0\le x\le .085\)

Let \(\sigma=2g^2/(tb)\), \(\psi(\ell)=\sigma(\ell^2/r-m\ell^2)-(2\ell-4u)\ell^2/r-2\ell u^2\), and put \(\psi_0=\psi(\ell_0),\ \psi_1=\psi'(\ell_0)\). Our state lower bound in the units of (2) is
\[
 \begin{split}
 P={}&\psi_0+\psi_1(\ell-\ell_0)-.0205 A^2-.00000260
             -.00020 z^2-.004 z^4\\
    &+\gamma L_T(E_a f_a)-\kappa T_{\rm lin}(\ell_0-\ell)_+.             \tag{9}
 \end{split}
\]
Here and below \(\gamma,\kappa\) can be replaced by the verifier's directed rational approximations as in (6).

The checker verifies \(\mathcal B\ge P\) on 140 rectangles in \((\ell,x)\) using (3), (5), (6), (7), (8). It handles all \(y,z\) by completing squares. For clarity the following details describe the finite verification.

* The arrays MOMENT_L and MOMENT_X partition \([0,1/4]\) and \([0,.085]\). For a rectangle with endpoints indicated by minus and plus signs use \(R=\ell_+/r+x_+\). The central expression \(\psi\) has exact remainder
\[
 \frac{\psi(\ell)-\psi_0-\psi_1(\ell-\ell_0)}{A^2}=
 \sigma(1/r-m)-(2-4m)2\lambda_0-(2\ell-4u)/r-4m\lambda_0-2\ell m^2 ,
\]
by continuity also at \(A=0\). Its lower bound takes \(\ell_+\) and \(u_-\).
* The other terms in \(2S/(tb)-(2\ell-4u)C_2-2\ell u^2\) contribute at least
\[
 (\sigma-2\ell_++4u_-)x^2+
 \left[\frac{-2\lambda_+\sigma+2\lambda_+\min(0,2\ell_- -4u_+)}{L^2}
 +\frac{2\sigma\beta(1-2/n)}g\right]y^2
 -\frac{\sigma(1+2\alpha)}{n}D^2-\frac{2\sigma\beta}n Dy .
\]
* For \(2u C_2\) in (7) use \(2u_-\ell_-^2/r-4u_-\lambda_+y^2/L^2\), since \(C_2\ge0\). For all remaining negative terms take upper endpoints in positive coefficients. The tensor term cancels (6) against (9). Square roots in upper bounds are rounded up to the next multiple of \(10^{-12}\).
* After subtracting (9), the polynomial lower bound is a symmetric quadratic form in \((x,y,z,A,1)\), plus \(.004 z^4\). The function `prod` adds individual products to the lower triangle of its matrix. Eliminate \(y,A\) by Schur complements with positive pivots. For the resulting positive coefficient \(d\) of \(x^2\), use \(d x^2\ge d x^2/5+4d x_-^2/5\) before eliminating \(x\). For the last two coordinates \((z,1)\), the verifier finds a rational \(s\) for which replacing \(z^4\) by \(2s z^2-s^2\) gives a positive definite matrix. Every pivot, determinant and endpoint check is rational.

### 8. The region \(x\ge .085\)

Use the same \(\chi\) in (1), with state test \(d_* f\), \(d_*=.36\), and \(G=0\). Let \(\epsilon=.15,\ P_{\rm hi} =1.05h(1+\epsilon)d_*^2/b,\ C_*=\sigma d_*-P_{\rm hi}\). Use \(e^{-v}\le1-v+1.05 v^2/2\) throughout. Averaging over a matching class decreases the weighted square. Young's inequality separates \(d_* f\) from \(\chi\), with
\[
 E_a\langle m_a\chi_a^2\rangle\le
 (b/2+U^2/(16j_0))u_*^2 .
\]
Since \(E_i d_i^2\le\|C\|_{\rm op}\|v\|^2\le\ell(1-4\ell)\le1/16\), the full square of \(f\) is at most \(C_2+\alpha^2/4+4\beta^2 y^2+(m/4)^2\). In (3) apply \(|E_i d_i s_i|\le H/4\) and
\(m\ell^2+D_{\rm diag}\ell(1-4\ell)\le D_{\rm diag}^2/[4(4D_{\rm diag}-m)]\), \(D_{\rm diag}=(1+2\alpha)/n\).
The checker verifies \(C_*>0\) and nonnegativity of the remaining \(y^2\) coefficient after using \(C_2\ge x^2-y^2/(2rL^2)\). Thus the contribution in the units of (2) is at least
\[
 C_* (.085)^2-\sigma d_*\left[\frac{D_{\rm diag}^2}{4(4D_{\rm diag}-m)}+
     \frac{\beta H}{2n}\right]-P_{\rm hi}\left[\alpha^2/4+(m/4)^2\right]
 -\frac{1.05}{b}(1+1/\epsilon)(b/2+U^2/(16j_0))u_*^2 .
\]
The function **high_bound** checks this exceeds \(\psi_0+\psi_1(1/4-\ell_0)+\gamma T_{\rm lin}\), hence also (9).

<a id="a2"></a>

## A2. State scaling and the diagonal estimate

We now derive a common lower bound for the expression in (1), conditional on a public state. Throughout A2 and A3 the units are \(t^2b/2\). The single deduction for the exceptional reports in A1 is applied in the original units after averaging. Write \(a\) for a row or address. A subscript \(a\) on a function of its weight means evaluation at \(np_a\).

### 1. A common target

Write \(d=\ell/\ell_0,\ \lambda=\ell/r,\ \lambda_0=\ell_0/r,\ j=g^2/(3b)\), in the notation of [A1](#a1). Define
\[
 \begin{split}
 K_G&=-j\ell_0^3\left[
 \frac{2}{r^2}-\frac{(1+1/r)^2}{n}
 +m\left(\frac1r+\frac1{r^2}-\frac{(1+1/r)^2}{n}\right)\right],\\
 t_G&=j(4\ell_0)^2,\qquad
 L_T(s)=.115^2(3s-2\cdot .115)/1024 .
 \end{split}
\]
Here \(m=1/(n-1)\). Write \(L_a=L_T((|c_a|l_a)^{2/3})\) and let \(P_a\) denote the tensor bound from Section 4 below. Our state target is
\[
 \begin{split}
 P_*={}&(\psi_0-K_G)d-.000000045-.00020 z^2-.004z^4\\
        &+E_a(P_a+t_G L_a)-.019(.195-\ell)_+.                      \tag{10}
 \end{split}
\]
The same correction \(t\chi\) is used in all states. Keep the exceptional-row subtraction unchanged.

In A3 we obtain (10) with an additional positive constant when \(x>.004\)
or \(\ell<.19\). The last term in (10) allows the comparison with A1 for
small \(\ell\).

### 2. Scaling and cancellation

On \(\ell\ge.19,\ x\le.085\) retain \(\beta=.019\).

In (1) choose the state-only linear array \(f/d\) and quadratic array
\[
 G'_{ij}/d^2,\qquad G'_{ij}=(K_{ij}+a_i+a_j+\lambda)^2 .
\]
The correction remains exactly \(\chi\). Equivalently the linear array inside the test is \(f\) with effective parameter \(t'=t/d\) and effective correction \(\chi'=d\chi\). Then \(t'\chi'=t\chi\), so its actual-posterior expectation can still be prescribed by exactness. The mixed entries of \(f-\chi'\) equal \(K_{ij}+a_i+a_j+\lambda\), since \(m\ell+d(\lambda_0-m\ell_0)=\lambda\).

In the estimates of A1 use \(u=\lambda\), \(t'=t/d\) in place of \(t\) and \(\sigma d\) in place of \(\sigma\). Put \(F_{\max}=1+2(\alpha+\beta H)+1/(4r)\) and \(t_{\max}=t\ell_0/.19\), which bounds both \(t\) and \(t'\). The function **verify_states** verifies
\[
 t_{\max}\big[F_{\max}+u_*\max(1,U/(4j_0))\big]+t_{\max}^2 F_{\max}^2/6\le .165.
\]
Thus the matching bound holds with coefficient \(1.06\), since \(1/(1-.165/3)<1.06\). The exceptional loss is still at most one per such row since \(h(e^{.165}-e^{-.165})<1\).

In (8) the term \((1/r-m)A/4\) vanishes. Indeed the matching correction now subtracts \(U l_a d u_*= U l_a(\lambda-m\ell)\), leaving exactly \(U[Q_a-\lambda l_a-\alpha c_a D_a]+\beta B'_a S_a\). The bound on the diagonal difference in A1, Section 5 remains valid with \(u=\lambda\le1/(4r)\). Use the same substitutions in (3)–(5), (7) and (8).

Returning from effective units \(t'^2 b/2\) to the fixed units multiplies the lower bound by \(1/d^2\). Its central polynomial before this multiplication is exactly
\[
 \sigma d(\ell^2/r-m\ell^2)-(2\ell-4\lambda)\ell^2/r-2\ell\lambda^2
 = d^3\psi_0 .
\]
The resulting bound is linear in \(\ell\).

In the scaled test \(u=\lambda\). Before taking absolute values in (5) of A1, combine three terms from (4). For \(a'=\alpha v+\beta w,\ v'=v-4a'\),
\[
 2\lambda\operatorname{tr}\mathcal T(v')+
     4v^\top C^2 a'+4\lambda E_i d_i a_i
 = 2\lambda E_i d_i^2+4v^\top C(C-\lambda I)a'.
\]
Indeed \(E_i d_i a_i=v^\top Ca'\). Since \(0\preceq C\preceq(\lambda+x)I\), we have \(\|C-\lambda I\|_{\rm op}\le\max(\lambda,x)\). Cauchy-Schwarz on \(C^{1/2}v,C^{1/2}a'\) now bounds the last term by \(4\max(\lambda,x)DT\). Hence the coefficient \(8\lambda+4R+4u\) of \(DT\) in (5) is replaced by \(4\max(\lambda,x)\), evaluated at the two upper endpoints. The separate terms involving \(\mathcal T(v')\) paired with \(\Delta\) and \(qq^\top\) are unchanged.

### 3. The cubic contribution of the quadratic test

Use the identities in A1 for \(A_G/(3b)\) with \(u=\lambda\) before dropping any nonnegative terms. Retain \(j\|\mathcal T\|_F^2\) and \(jm\ell B\). Here \(B=\langle(f^0)^2\rangle\) has the lower bound
\[
 B\ge \ell^2/r+\lambda^2-2\lambda y^2/L^2-
       \frac{(\ell+\lambda)^2+(D+2T)^2}{n}.
\]
Indeed the full second moment is \(C_2+\lambda^2+2E_i a_i^2\), and the diagonal second moment is \((\ell+\lambda)^2+E_i(d_i+2a_i)^2\). Use \(C_2=\ell^2/r+x^2-2\lambda\eta_0,\ \eta_0\le y^2/L^2\).

Combine the central terms of this estimate with those of \(2j\lambda C_2\) and \(-j\ell(\ell+\lambda)^2/n\) in (7). Their sum before dividing by \(d^2\) is exactly
\[
 j\left[\frac{2\lambda\ell^2}{r}
 -\frac{\ell(\ell+\lambda)^2}{n}
 +m\ell\left(\frac{\ell^2}{r}+\lambda^2-
                   \frac{(\ell+\lambda)^2}{n}\right)\right]=-K_G d^3.
\]
This contributes \(-K_G d\) to (10). The remaining penalties from these terms in effective units are bounded below by
\[
 -4j\lambda_+^2 y^2/L^2
 -2jm\ell_+\lambda_+ y^2/L^2
 -jm\ell_+(D+2T)^2/n ,
\]
where the plus signs in subscripts mean interval upper endpoints. All other penalties in (7) are retained.

For the positive tensor term, the diagonal-moment inequality in A1, Section 4 gives \(\|\mathcal T\|^2\ge E_a L_a\). Since \(1/d^2\ge (4\ell_0)^2\), nonnegativity gives \(j\|\mathcal T\|^2/d^2\ge t_G E_a L_a\), even when the latter expression is negative. This term comes from the uniform-mean subtraction for the quadratic test and its linear pairing with the native law in \(A_G\). The other tensor terms below come from the mixed square \(M\) in (2). Their coefficients are separate terms of that identity.

### 4. Completing the square on the diagonal

Use \(\theta=k d\) with \(k=.32\) when \(\ell<.20\) and \(x\le.017\), and \(k=.28\) otherwise. Either adjacent choice is valid at a common endpoint where both have been checked. For the diagonal tensor estimate on \(x\le.017\), partition \([.19,.25]\) into intervals \([L_*,U_*]\) of width .001, using \(k=.32\) on those below .20.

Before applying the last estimate on the tensor in (5), retain the exact expression
\[
 \mathcal R=2\|\mathcal T\|_F^2-2\langle\mathcal T(v'),\Delta\rangle+\theta x^2
 = 2\|\mathcal T-v'\otimes\Delta/2\|_F^2+
   (\theta-\|v'\|^2/2)x^2 .
\]
Here \((v'\otimes\Delta)_{abc}=v'_a\Delta_{bc}\). The scalar check enforces \(k\ell_-/\ell_0>Z(\ell_-)/2\). Thus \(\mathcal R\ge0\), since \(\|v'\|^2\le Z(\ell)\le Z(\ell_-)\). In (5), replace the subtracted final term by \(-\mathcal R\), retaining \(+\theta x^2\) exactly as before. This follows directly from the expansion in (4).

Put \(m_a=L+g p_a\), \(l_a=p_a(1-p_a)\), \(c_a=1-2p_a\). Since the row entries are binary,
\[
 C_{aa}=\rho_a l_a,\qquad
 \mathcal T_{aaa}=\sqrt{\rho_a}\,c_a C_{aa},\qquad
 v'_a=\sqrt{\rho_a}\,[(1-4\alpha)c_a-4\beta m_a].
\]
The defining equation for \(\Delta\) gives
\[
 C_{aa}=\lambda(1-\rho_a m_a^2/\|w\|^2)+\Delta_{aa}.
\]
For \(l_a>0\) this is equivalently \(C_{aa}=b_a(\lambda+\Delta_{aa})\), where
\[
 b_a=\frac{l_a}{l_a+\lambda m_a^2/\|w\|^2}.
\]
Consequently the diagonal of the tensor remaining after completing the square is
\[
 \mathcal T_{aaa}-v'_a\Delta_{aa}/2
 =\sqrt{\rho_a}\big[c_a b_a\lambda+
       (c_a(b_a-1/2+2\alpha)+2\beta m_a)\Delta_{aa}\big].
\]

Let \(m_a=L+gp_a,\ W=\|w\|^2=E_a m_a^2\), and \(P=E_a p_a\). Concavity implies \(\ell\le P(1-P)\), so
\[
 W\ge (L+gP)^2\ge W_-=
 \left[L+\frac{g}{2}(1-\sqrt{1-4L_*})\right]^2,\qquad W\le H^2 .
\]
The verifier rounds the square root up, keeping the quantity inside the square positive. For an address with \(l_a>0\), the factor \(b_a=l_a/(l_a+\lambda m_a^2/W)\) used in the tensor completion lies between
\[
 b_-=\frac{l_a}{l_a+(U_*/r)m_a^2/W_-},\qquad
 b_+=\frac{l_a}{l_a+(L_*/r)m_a^2/H^2}.
\]
By taking the two endpoints define
\[
 M_a=\max_{B\in\{b_-,b_+\}}
       |c_a(B-1/2+2\alpha)+2\beta m_a|,\qquad
 R_a=\min(1,(U_*/r+.017)/l_a),\quad
 \epsilon=k L_*/\ell_0-Z(L_*)/2 .
\]

The diagonal bound on \(C\) gives \(\rho_a l_a\le U_*/r+.017\), justifying \(R_a\). For \(A,B\in\mathbb R\), \(\rho\ge0\) and \(\epsilon>0\),
\[
 2\rho(A+Bu)^2+\epsilon u^2\ge
 \frac{2\rho A^2}{1+2\rho B^2/\epsilon}
\]
by minimizing over \(u\). Apply this to the diagonal coordinate with \(u=\Delta_{aa}\). The verifier checks \(\epsilon>0\). Since \(\lambda/d=\lambda_0\), the contribution of that coordinate to \(\mathcal R/d^2\) is at least \(\rho_a\) times

\[
 \frac{2 c_a^2\lambda_0^2 b_-^2}{1+2R_aM_a^2/\epsilon}.
\]

For each weight take the minimum across all 60 intervals and the cap \(T_{\max}=.000106^2/(4\cdot .000108)\), then round down on a \(10^{-16}\) mesh. Call this \(P_a\), setting \(P_a=0\) if \(l_a=0\). Its conditional average is covered using only the diagonal tensor and diagonal \(\Delta\) terms.

For \(x>.017\) we simply bound \(E_aP_a\le T_{\max}\).

<a id="a3"></a>

## A3. Uniform scalar estimates

### 1. The scaling region

We claim the bound \(P_*\) for every state, with a further
\(b_*=.342\cdot .17/n^2\) when \(x>.004\) or \(\ell<.19\).
Only one test is needed per state. As in A1, we defer the exceptional
deduction until the last step.

The function **verify_states** partitions \([.19,.25]\) into 35 intervals and \([0,.085]\) into 34, with boundaries at \(.20\) in the first variable and \(.004,.017\) in the second. Write \(d_\pm=\ell_\pm/\ell_0\). On every rectangle compare the estimates of A2 with \(d^2\) times the target above. The term \((\psi_0-K_G)d^3\) cancels. The nonpositive hinge in (10) may be dropped.

* Use \(R=\ell_+/r+x_+\). In the coefficient of (3) use \(\sigma d_-\) for positive terms and \(\sigma d_+\) for negative terms. Use \(u_\pm=\ell_\pm/r\), \(\theta\le k d_+\) and the coefficient \(4\max(\lambda_+,x_+)\) from A2. Retain the penalties for \(A_G\) from A2, Section 3.
* In (8) omit the \(A\) term as proved in A2, bound \(t'\le t/d_-\) and subtract \(1.06V^2/(j_0 b)\). Bound remaining negative terms using upper endpoints for nonnegative factors as in A1, Section 7.
* Add \(d_-^2(.000000045+.00020z^2+.004z^4)\). If \(x_+>.004\) subtract \(b_*d_+^2\). When \(x_+>.017\) also subtract \(T_{\max} d_+^2\). The adjacent bounds at a closed endpoint are both valid. At \(x=.004\) use the first region for the stated claim.
* Apart from the quartic term the result is a quadratic form in \((x,y,z,1)\). Eliminate \(y\) with a positive Schur pivot, split the positive \(x^2\) coefficient as in A1, Section 7, then eliminate \(x\).

Let \(p_a\) be the row frequency, \(p=19/32\). Recall that \(z^2=(H+L)^2 E_a(p_a-p)^2\). For a cell \(\ell\le\ell_+\),
\[
 z\ \ge\ \frac{H+L}{2}\max(0,\sqrt{1-4\ell_+}-|1-2p|).
\]
Indeed the reverse triangle inequality in \(L^2(\rho)\) bounds the norm of the difference of \(1-2p_a\) and the constant \(1-2p\). The squared norm of the first is \(1-4\ell\). The verifier rounds the square root down by integer square root, giving an endpoint \(z_*\) no larger than this bound. This step requires no restriction on the state distribution.

After the Schur eliminations and the lower endpoint bound for \(x^2\), the remaining polynomial is
\[
 P(z)=C_4z^4+qz^2+2az+u,\qquad C_4=.004d_-^2>0.
\]
If \(P(z_*)\ge0,\ P'(z_*)\ge0,\ P''(z_*)\ge0\), then \(P(z)\ge0\) for every \(z\ge z_*\), since \(P'''(z)=24C_4z\ge0\) there. The code verifies the last two comparisons after dividing by two. In all remaining cells it uses the quartic tangent test of A1, Section 7. This checks all 1,190 scalar cells.

### 2. Complementary regions and averaging

For \(\ell\le.19\), use the unscaled bound (9). Replace its tensor contribution by the lower bound from \(L_T(0)\). Bound \(P_a\le T_{\max},\ L_a\le L_T(.211)\) on the target side. The common \(z^2,z^4\) costs cancel. The difference between the available lower bound and the target plus \(b_*\) is a concave quadratic in \(\ell\), with the hinge now affine, so check 0 and .19. At \(x\ge.085\) compare the estimate of A1, Section 8 with \(\psi_0/(4\ell_0)+T_{\max}+t_G L_T(.211)+b_*\).

The latter comparison suffices since \(0<K_G<\psi_0\).

For a row weight \(i\), put
\[
 p_i=i/n,\quad \ell_i=p_i(1-p_i),\quad c_i=1-2p_i,\quad
 m_i=L+gp_i,\quad Z_i=(H+L)^2(p_i-p)^2 .
\]
Here \(i\) indexes weights when used in these quantities. Let \(i_a=np_a\)
be the weight of address \(a\). Thus \(E_a\ell_{i_a}=\ell\) and
\(E_a Z_{i_a}=z^2\). The normalizer \(Z_a\) in A1 is distinct from the
squared deviation \(Z_{i_a}\). Index \(P_i,L_i\) by weight as in A2,
with the cube root in \(L_i\) rounded down to a multiple of \(10^{-12}\).
Define \(B_0=.000000045,\ B_2=.00020,\ B_4=.004\) and
\[
 F_i=(\psi_0-K_G)\ell_i/\ell_0-B_0-B_2 Z_i-B_4 Z_i^2
     +P_i+t_G L_i-.019(.195-\ell_i)_+ .
\]
Convexity of the positive part and \(E_a Z_{i_a}^2\ge z^4\) give
\(E_a F_{i_a}\le P_*\). This is the bound evaluated by **row_price**,
which also applies the exceptional deduction in the original units.

## B1. A second test in the central region

We derive a second bound for states with
\[
 .212\le\ell\le .25,\qquad x\le .004,\qquad z\le .24.
\]
We will use
\[
 D_*=\frac{10^6nt^2b}{2(n-1)\cdot.693147180559946},\qquad \omega=1.25.
\]
The denominator uses an upper bound on \(\ln 2\). We apply it to the
total positive average in B3.

### 1. Invariance of the correction

Use
\(d=\ell/\ell_0,\ \tau=1/31,\ \lambda=\ell\tau,\ m=1/(n-1)\).
Set
\[
 \xi=1.013,\quad t'=\xi t/d,\quad \chi'=(d/\xi)\chi,\quad
 \tau_q=m+(\tau-m)/\xi,\quad u=\ell\tau_q .
\]
In particular \(t'\chi'=t\chi\) identically. The arrays in (1) can depend on the state. Only the correction has to be the same function of input and report for every state. Since \(u_*=\ell_0(\tau-m)\),
the mixed part of \(f-\chi'\) is
\[
 K_{ij}+a_i+a_j+m\ell+(d/\xi)u_*
 =K_{ij}+a_i+a_j+u.
\]
Use its square for \(G\) and take \(\alpha=1/(n-2),\ \beta=.069\)
in \(a_i=\alpha d_i+\beta s_i\).

In the central region \(t'\le \xi t\ell_0/.212\). This upper bound
also covers \(t\) in the product \(t\chi\).
The function **fixed_checks** verifies the exponent bound .165 exactly
as in A2, using \(0<u\le\lambda\) and \(\beta=.069\). The matching
coefficient is again \(1.06\) and one unit per exceptional row suffices
since \(h[(1-.165)^{-1}-(1-.165)]<1\).

### 2. The terms independent of the error variables

Work in effective units \(t'^2 b/2\) for the posterior test.
Multiplication by \(\xi^2/d^2\) returns to fixed units.
The signal coefficient \(\sigma=2g^2/(tb)\) is replaced by
\(\sigma d/\xi\). Keep \(j=g^2/(3b)\). The terms independent of
the error variables in the linear, mixed and quadratic estimates of Part A are
\[
\begin{aligned}
 &(\sigma d/\xi)\ell^2(\tau-m)
 -(2\ell-4u)\ell^2\tau-2\ell u^2\\
 &\quad+j\left[2u\ell^2\tau-\ell(\ell+u)^2/n
      +m\ell\big(\ell^2\tau+u^2-(\ell+u)^2/n\big)\right].
\end{aligned}
\]
After conversion this equals \(d\,C_\xi\), with
\[
 C_\xi=\xi^2\ell_0^2\left[\frac{\sigma}{\xi}(\tau-m)
 +\ell_0\left(-2\tau+4\tau\tau_q-2\tau_q^2
 +j\left(2\tau\tau_q-\frac{(1+\tau_q)^2}{n}
 +m\left(\tau+\tau_q^2-\frac{(1+\tau_q)^2}{n}\right)\right)\right)\right].
\]
Here \(C_{\xi=1}=\psi_0-K_G\) is the constant used in Part A.
Put \(\Delta_P=D_*(C_\xi-C_{\xi=1})\).
We retain \(\Delta_P d\) in B3.

The scalar comparison uses lower and upper subscripts \(-,+\) for interval endpoints. The bounds below specify its dependence on \(u\), on \(t'\) and on the central range of \(\ell,z\).
* In the mixed cost use \(u_\pm=\ell_\pm\tau_q\) in the two central
  coefficients of \(x^2\) and \(y^2\). In the cancellation involving
  \(a'=\alpha v+\beta w,\ v'=v-4a'\), one now has
  \[
  \begin{aligned}
   &2\lambda\operatorname{tr}\mathcal T(v')+
      4v^\top C^2a'+4uE_i d_i a_i\\
   &=2\lambda E_i d_i^2+4v^\top C(C-\lambda I)a'
                +4(u-\lambda)E_i d_i a_i .
  \end{aligned}
  \]
  Thus the coefficient multiplying \(DT\) in the upper bound
  is \(4(\max(\lambda_+,x_+)+\lambda_+-u_+)\).
* The bounds for the quadratic correction use the actual \(u_+\)
  in the diagonal estimates and the bound for \(B_i\). In the term
  \(-4ju\lambda y^2/L^2\) one may retain \(-4j\lambda_+^2y^2/L^2\).
  All the other estimates for the residual terms of this correction
  still hold, since the uniform mean \(m\ell\) is unchanged.
* In the numerator for matching entries the
  correction now subtracts \(U (u-m\ell)l_a\). The complete expression
  before the \(G\) term is
  \[
   U\,[Q_a-\lambda l_a+(\lambda-u)l_a-\alpha c_a D_a]
                 +\beta B'_a S_a .
  \]
  Therefore \(U(\lambda_+-u_+)/4\) bounds the contribution of the middle summand in brackets after multiplication by \(U\). Use
  \(t\xi/d_-\) in the \(G\) term. The bound on the second moment
  of the array uses \(u_+^2\), or the larger \(\lambda_+^2\).

The triangle inequality around the constant \(p>1/2\) gives
\[
 \|X_j\|\le p+z/(H+L),\qquad \|X_j\|^2\le K_*=.52.
\]
Indeed \(|y_{aj}-p|\le p\) and \(E_a(p_{i_a}-p)^2=z^2/(H+L)^2\). With \(R_0=\lambda+x\), we have \(\|C\|_{\rm op}\le R_0\). In the standard deviation estimate \(b_K\) in Part A the term \(x/2\) can thus be replaced by \(\sqrt{R_0 K_*}\,x\) because
\[
 E_j(X_j^\top\Delta X_j)^2\le K_* \operatorname{tr}(C\Delta^2)\le K_*R_0 x^2 .
\]

The function **central_cell** applies these inequalities to the quadratic form in \((x,y,z,1)\). Each constant in fixed units is multiplied by \(d^2/\xi^2\) in effective units. The favorable terms \(B_0,B_2 z^2\) use \(d_-^2/\xi^2\). The separate positive term \(j\|\mathcal T\|^2\) gives the same lower bound \(t_G E_a L_{i_a}\) as in Part A, since \(\xi^2/d^2\ge(4\ell_0)^2\) and the squared norm is nonnegative. We next bound the remaining tensor terms.

## B2. Repeated tensor indices

### 1. Separating the component along \(w\)

Set \(\eta=.342,\ \kappa=1.75,\ M_*=.015\) in this section.
After separating the identity and \(qq^\top\) terms from \(C\) in the mixed square, the remaining tensor contribution in effective units is
\[
 U_T=2\|\mathcal T\|^2-2\langle\mathcal T(v'),\Delta\rangle,
 \qquad v'=(1-4\alpha)v^{\rm addr}-4\beta w .
\]
Here \(v^{\rm addr}=v\) from A1, with \(v_a^{\rm addr}=\sqrt{\rho_a}c_{i_a}\), \(w_a=\sqrt{\rho_a}m_{i_a}\), \(q=w/\|w\|\). Write
\[
 v'_a=\sqrt{\rho_a}\chi_{i_a}+u_\parallel w_a,\qquad
 \chi_i=(1-4\alpha)(c_i-cm_i),\quad u_\parallel=(1-4\alpha)c-4\beta .
\]
By Cauchy–Schwarz in the column coordinate,
\[
 |\langle\mathcal T(w),\Delta\rangle|
 =|E_j s_j X_j^\top\Delta X_j|\le y\sqrt{K_*R_0}\,x .
\]
Since \(v-cw\) has norm \(z\), the squared norm of the remaining address vector is \((1-4\alpha)^2 z^2\). On every tensor coordinate \((a,b,c')\) except \(a=b=c'\), apply
\[
 2T^2-2T V\ge \kappa T^2 -4 V^2,
 \quad T=\mathcal T_{abc'},\quad V=\sqrt{\rho_a}\chi_{i_a}\Delta_{bc'} .
\]
The quantity \(\chi_i\) here is a scalar indexed by row weight, distinct from the correction in (1). The bound follows by completing the square, since \(2-\kappa=1/4\).
The total cost of the negative squares is at most \(4(1-4\alpha)^2z^2x^2\). Discard the remaining nonnegative terms on coordinates with three distinct indices. To control the diagonal add \(\eta\omega d^2 x^2\) to \(U_T\) and subtract it in the scalar bound. We use only its diagonal part \(\eta\omega d^2\sum_a\Delta_{aa}^2\).

Put \(W=\|w\|^2\), \(i=i_a\), \(\lambda=\ell/r\), \(e=\Delta_{aa}\). Since the bits are binary, their centered squares obey \((y_{aj}-p_a)^2=\ell_i+c_i(y_{aj}-p_a)\). Hence for every \(b\), including \(b=a\),
\[
  \mathcal T_{aab}=\sqrt{\rho_a} c_i C_{ab}.
\]
For \(b\ne a\) the three placements of \(b\) have the same value. The contribution at address \(a\) after these deductions is at least
\[
 \rho_a\left(2 c_i^2 C_{aa}^2-2 c_i\chi_i C_{aa}e+
      3\kappa c_i^2\sum_{b\ne a} C_{ab}^2\right)
       +\eta\omega d^2 e^2.                                      \tag{B.1}
\]

### 2. Diagonal and repeated coordinates

For \(\ell_i>0\) put
\[
 M_i=\min(1,(1/(4r)+.004)/\ell_i),\quad
 t_i=\min(c_i^2,M_* |c_i|/(M_i m_i)),\quad
 B=\frac{\ell_i}{\ell_i+\lambda m_i^2/W}.
\]
Then \(\rho_a\le M_i,\ C_{aa}=B(\lambda+e)\), and \(q_a^2=(1-B)(1+e/\lambda)\) by the diagonal covariance identity. We may replace \(c_i^2\) in the repeated-coordinate sum by \(t_i\). The square of \(C_{ab}+\lambda q_a q_b\) for \(b\ne a\) gives
\[
 \sum_{b\ne a} C_{ab}^2
 \ge 2\lambda q_a^2 C_{aa}-\lambda^2 q_a^2(1-q_a^2)-2\lambda q_a(Cq)_a .
\]
For any subset of retained addresses, the last term costs at most
\[
   6\kappa\lambda M_*\sqrt{1-4\ell}\sqrt{R_0}\,y/L^2.                \tag{B.2}
\]
Indeed \(\|Cq\|^2\le R_0 y^2/W\) and
\(\sum_a (\rho_a t_{i_a}q_a)^2\le M_*^2\sum_a\rho_a c_{i_a}^2/W\)
by construction, with \(W\ge L^2\).

After the deduction in (B.2), the remaining lower bound on (B.1) is
\[
 \rho_a(\lambda^2 m_0+\lambda e m_1+e^2 m_2)+\eta\omega d^2e^2,
\]
where
\[
\begin{split}
 m_0&=2 c_i^2B^2+3\kappa t_i B(1-B),\\
 m_1&=4 c_i^2B^2-2c_i\chi_i B+3\kappa t_i(1-B)(1+2B),\\
 m_2&=2 c_i^2B^2-2c_i\chi_i B+3\kappa t_i(1-B)(1+B).
\end{split}
\]
For example, the coefficients of the repeated-coordinate estimate after the last term is removed follow from
\((1-B)(\lambda+e)[B\lambda+(1+B)e]\).

### 3. Uniform estimates in each interval of \(\ell\)

For each interval \([l,h]\) of width .002 in \([.212,.25]\), put
\[
 \pi_{\pm}=(1\pm\sqrt{1-4l})/2,\qquad
 \pi_*=(h+.24^2/(H+L)^2-p^2)/c.
\]
Here \(c=1-2p<0\). For \(\pi=E_a p_{i_a}\), concavity gives \(\pi_-\le\pi\le\pi_+\). Expanding the mean square gives \(c\pi=\ell+z^2/(H+L)^2-p^2\), hence \(\pi\ge\pi_*\). Since \(\operatorname{Var}_a p_{i_a}=\pi(1-\pi)-\ell\), we have
\[
 W_-=\max\big((L+g\pi_-)^2,(L+g\pi_*)^2\big)\le W
 \le W_+=(L+g\pi_+)^2+g^2(1/4-l).
\]
Use the upper square-root enclosure for \(\sqrt{1-4l}\), making these bounds weaker. All lower bases \(L+g\pi_-,L+g\pi_*\) are positive in this range. The bounds on \(B\) use \(h,W_-\) for its lower endpoint and \(l,W_+\) for its upper endpoint. The function **row** uses interval products on these endpoints, and the lesser endpoint value of the concave function \(B(1-B)\) in \(m_0\). Denote the corresponding lower and upper bounds by \(m_{j,-},m_{j,+}\).

Put \(\epsilon=\eta\omega(l/\ell_0)^2+M_i\min(0,m_{2,-})\). When \(\epsilon>0\), minimizing in \(e\) gives the lower estimate \(\rho_a d^2\) times
\[
 \mathcal D_i(l)=\lambda_0^2\left[m_{0,-}-
 \frac{M_i\max(m_{1,-}^2,m_{1,+}^2)}{4\epsilon}\right].
\]
If \(\ell_i=0\), or if any cell has \(\epsilon\le0\) or \(\mathcal D_i(l)\le0\), take \(T_i=0\) and use zero as a lower bound for (B.1) at each address of weight \(i\). Indeed, \(\rho_a\chi_{i_a}^2\le \sum_b\rho_b\chi_{i_b}^2=(1-4\alpha)^2z^2\). In (B.1), bounding its diagonal cross term by completing the square leaves
\(\eta\omega d^2-\rho_a\chi_i^2/2\ge \eta\omega(.212/\ell_0)^2-(1-4\alpha)^2(.24)^2/2>0\)
as the coefficient of \(e^2\). For other rows let \(T_i\) be the minimum \(\mathcal D_i(l)\) rounded down to the mesh \(10^{-15}\), capped by \(P_i+.0000013\).

### 4. Contribution to the scalar bound

On a box with \(x_+\le.004\) the preceding inequalities together with (B.2) require subtracting at most
\[
 \eta\omega d_+^2 x^2+4(1-4\alpha)^2x_+^2 z^2
 +2|u_\parallel|\sqrt{K_*R_{0,+}}xy
 +6\kappa \lambda_+M_*\sqrt{1-4\ell_-}\sqrt{R_{0,+}}\, y/L^2
\]
in effective units. The remaining contribution is at least \(d^2 E_a T_{i_a}\) in effective
units, hence \(\xi^2 E_a T_{i_a}\) in fixed units.

## B3. One bound for all states

### 1. The three cases

Set \(\nu=.03898,\ f_0=.0009,\ s=.10\).
In the units of \(D_* F_i\), let \(J_i\) be the minimum of
\[
 D_* b_*,\qquad .6(\nu-Z_i),\qquad
 D_*\left[\xi^2 T_i-P_i-(\xi^2\omega-1) B_4 Z_i^2\right]-f_0+sZ_i .
\]
We claim that a test in each state gives at least
\(E_a[D_* F_{i_a}+J_{i_a}]\) before the exceptional deduction.
Since the expectation of a minimum is bounded above by the expectation
of each term, it suffices to use one term per state.

* If \(x>.004\) or \(\ell<.19\), the first term is covered by A3.
* Otherwise, if \(\ell<.212\) or \(z>.24\), the second term has nonpositive
  expectation. Indeed the bound on \(z\) in A3 at \(\ell_+=.212\)
  gives \(z^2>\nu\) in the first case, and \(.24^2>\nu\) in the second.
* In the remaining region use the third term. It cancels \(P_i\) and
  changes the coefficient of \(Z_i^2\) to \(-\xi^2\omega B_4\).
  Use \(E_a Z_{i_a}^2\ge z^4\) and omit the nonpositive hinge in the
  target. The tensor terms are supplied by B1 and B2.

### 2. The central comparison

The matrix in **central_cell** represents the lower bound from B1 and B2
minus the target in effective units before the following three
adjustments. It includes \((B_0+B_2z^2)d_-^2/\xi^2\).
The remaining terms to add are
\[
 \omega B_4d^2 z^4+\frac{d^2}{D_*\xi^2}(f_0+\Delta_P d-s z^2).
\]
The verifier checks \(\Delta_P<0\) and \(f_0+\Delta_P d_+>0\).
It uses \(d_-^2\) for the positive terms, \(d_+\) inside
\(f_0+\Delta_P d_+\), and \(d_+^2\) for the negative quadratic.

Use 19 intervals of width .002 for \(\ell\) and eight of width .0005
for \(x\). Eliminate \(y\) by a positive Schur pivot. Before eliminating
\(x\), keep one tenth of its positive quadratic coefficient on \(x^2\)
and use \(x_-^2\) for the other nine tenths. What remains is
\(a z^4+b' z^2+2e z+g'\) with \(a>0\). The lower endpoint for \(z\)
is obtained from both sides of the reverse triangle inequality in A3,
\[
 z\ge\frac{H+L}{2}\max\{0,\sqrt{1-4\ell_+}-|c|,\ |c|-\sqrt{1-4\ell_-}\}.
\]
Round the first square root down and the second up. The verifier uses
the derivative test of A3 or finds a rational \(v\) with
\(b'+2av>0\) and \((b'+2av)(g'-av^2)>e^2\), which suffices by
\(z^4\ge 2v z^2-v^2\). This proves the comparison on all 152 rectangles.

### 3. Averaging over weights

Write \(W\sim\mathrm{Bin}(128,19/32)\). The marginal law in (1) yields
the rational lower certificate
\[
 R=E[D_*F_W+J_W]
   -\frac{2D_*}{t^2b}\Pr\{W\in\{0,1,127,128\}\}.
\]
This subtracts the exceptional mass exactly once, allowing the choice of
test to vary with the state. The verifier sums all 129 terms and checks
\[
 7.993888564338\ \le R < 7.993888564339 .
\]
For the logarithm use
\(\ln 2=2\sum_{j\ge0}3^{-(2j+1)}/(2j+1)\).
After 20 terms the remainder is at most \(9/(4\cdot 3^{41})\) by a
geometric series. The upper enclosure in \(D_*\) follows. Thus (1)
implies \(10^6 I(X;T\mid Y)\ge R>7.99388\) microbits.
The separate upper bound \(9.43075\) gives a ratio below \(1.18\).

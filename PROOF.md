# A disk of section from the velocity of the regularized particle

**Theorem.** In the planar circular restricted three-body problem with two strictly positive primary masses, at every energy strictly below the first collinear critical value, the Levi–Civita double cover of each bounded component admits a smooth embedded closed disk of section. Its boundary is a simple periodic orbit, its interior is transverse to the flow, and every other trajectory hits its interior in both time directions.

The proof constructs a periodic graph in the ratio of regularized velocity to regularized position. Subtracting this graph from the velocity, with a cutoff near collision, gives a complex coordinate. Its argument decreases strictly. The estimates below include a finite arithmetic verification, specified in Section 5. In particular the construction does not assume an index bound for unknown periodic orbits.

## 1. Normalization and coordinates

Use unit angular speed and distance, with the orientation chosen so that the Coriolis acceleration is \(2i\) times velocity. Choose the primary of interest, translate it to \(0\), and rotate the other to \(1\). Write their masses as \(A=1-m\) and \(m\), respectively. In complex notation \(q=r\exp(i\theta)\), put
\[
 W=(1-2r\cos\theta+r^2)^{-1/2}-1-r\cos\theta,\qquad
 H=A/r+r^2/2+mW.
\]
The equations in physical time \(\sigma\) are \(q_{\sigma\sigma}=2i q_\sigma+\nabla H\), \(|q_\sigma|^2/2=H-c\). Indeed the centrifugal potential is \(|q-m|^2/2\), so \(c=-E-m-m^2/2\) in the usual barycentric normalization. Let \(p\) be the first collinear point's distance from the chosen primary. It is the unique critical point of \(H(r,0)\) in \(0<r<1\), since this function is strictly convex and diverges at both ends. We have \(c>C=H(p,0)\). Here the second argument of \(H,W\) is the angle, while the appendix uses its cosine.

Define
\[
 s=A/(2c),\quad e=\sqrt{s^3/A},\quad t=r/s,\quad
 \mathcal W(t,\theta)=W(st,\theta)/s^2,\quad
 \mathcal G=\mathcal W+t\mathcal W_t,\quad \mathcal H=\mathcal W_\theta .
\]
Introduce the following real quantities
\[
 b^2=2/t-1+e^2t^2+2me^2\mathcal W=(H-c)/c,\quad
 g=1-3e^2t^2-2me^2\mathcal G,\quad h=-2me^2\mathcal H .
\]
Thus \((tb^2)_t=-g\) and \((b^2)_\theta=-h\). For \(0<r<p\), \(g>0\) by the collinear estimate in the appendix, even without assuming \(H\ge c\). Also \(H(p,\theta)\le C\). Hence \(tb^2\) decreases from 2 to its unique zero on each ray of the bounded region. For points in this region the appendix proves
\[
 |h|\le .65g,\qquad g\ge b\,Z(t),\qquad
 Z(t)=(3+t)\sqrt{t/[3(6+t)]}.                                      \tag{1}
\]

For completeness let \(s_c=A/(2C),\,R=p/s_c,\,e_c^2=s_c^3/A\). The collinear formula \(W(r,0)=r^2/(1-r)\) gives
\[
 e_c^2(1+2m/(1-p))=(R-2)/R^3\le 1/27.
\]
Moreover \(s<s_c\le1/3\), since \(R=2+(p^3/A)(1+2m/(1-p))\ge 2+p^3\ge 3p\). In particular \(e<1/\sqrt{27}\), \(me^2<1/54\), and
\[
 0<t<3,\qquad b^2\le 2/t-1+t^2/27.                                \tag{2}
\]
Indeed \(W(r,\theta)\le W(r,0)\) gives a strict upper bound \(2/t-1+t^2/27\) for all \(0<r\le p\), which precludes crossing \(t=3\) when \(3s\le p\).

Pass to \(q=s z^2\), \(d\sigma/d\tau=2et\), \(t=|z|^2\), and \(\beta=z'\), with a prime denoting \(d/d\tau\). The regularized equations are
\[
 z'=\beta,\qquad \beta'=4iet\,\beta-(g+ih)z,\qquad |\beta|^2=t b^2.     \tag{3}
\]
To see this, use \(q_\sigma=s\beta/(e\bar z)\) and \(2e^2t \bar z\,\nabla H/s=(t(b^2)_t+i(b^2)_\theta)z\). All terms extend smoothly through \(z=0\), since \(W\) and its radial and angular Euler derivatives are smooth functions of \(q\) there. The velocity coordinate is nonsingular in the regularized phase space. Multiplying physical velocity by \(\bar z\) differs from multiplying canonical momentum by \(\bar z\) by a smooth function of \(z\), and the resulting variable is proportional to \(\beta\). Thus (3) gives the required regularized flow up to a positive change of speed. The energy surface is compact and smooth by the radial derivative above and \(|\beta|^2=2\) at collision.

Off collision use \(\varphi=\arg z,\ \theta=2\varphi,\ u=\beta/z=X+iY\). Then
\[
 |u|=b,\quad \theta'=2Y,\quad
 u'=4iet\,u-g-ih-u^2.                                               \tag{4}
\]
The pair \((\varphi,u)\) is a global coordinate on this complement with \(u\) ranging over the whole complex plane. In fact \(t|u|^2=tb^2\) determines \(t\) uniquely and smoothly because the derivative of the difference is \(|u|^2+g>0\).

## 2. Periodic graph equations

Let \(T+2eT^{3/2}=1\), \(T>0\), and set
\[
 j=eT^{3/2},\quad a=(1+j)/\sqrt T,\quad
 D=(1-j)/(1+j),\quad L=1/(1-j^2),\quad
 B=4ea-6e^2T,\quad \rho=BLT^2/2.
\]
Here \(.86<\sqrt T\le1,\ 0<j<.14,\ 1\le a<1.33,\ 0<\rho<1\), and \(L=D+\rho\). For \(\mathcal W=0\) the circular solution has \(t=T,u=ia\), as follows from \(a^2=2/T-1+e^2T^2\) and \(a^2-4eTa=1-3e^2T^2\).

Seek a graph in (4) given by
\[
 S=T+e d,\qquad \mathcal A=P+iQ=eU+i(a+eV)
\]
with \(d,V\) even and \(U\) odd, all real and \(2\pi\)-periodic in \(\theta\). Functions of \(S\) below are evaluated at \((S(\theta),\theta)\). Write \(\Delta J=(J(S)-J(T))/e\) for \(J=\mathcal W,\mathcal G,\mathcal H\). The speed constraint is equivalent to
\[
\begin{split}
 R_d={}&L\left[\tfrac12 e^2T(3T+ed)d^2
 +meT(d\mathcal W(S)+T\Delta\mathcal W)
 -Ta dV-\tfrac12 TS(U^2+V^2)\right],\\
 d={}&LT^2(-aV+me\mathcal W(T))+eR_d .                              \tag{5}
\end{split}
\]
Indeed subtract the unperturbed speed constraint and multiply by \(TS/2\), using \(1-e^2T^3=1/L\). In (4) the graph condition is
\[
 2Q\mathcal A_\theta=4ieS\mathcal A-g(S)-ih(S)-\mathcal A^2.
\]
Define
\[
 f_0=\frac{m}{a}(\mathcal G(T)-\rho\mathcal W(T)),\qquad
 h_0=\frac{m}{a}\mathcal H(T).
\]
Expanding the real and imaginary parts and inserting (5) gives
\[
\begin{split}
 U_\theta-LV&=e(f_0+F),& V_\theta+DU&=e(h_0+J),\\
 2Q F&=-B R_d+(1-2L)V^2-U^2-4edV+3e^2d^2
       +2me\Delta\mathcal G-2eVf_0,\\
 2Q J&=-2(1-D)VU+4edU+2me\Delta\mathcal H-2eVh_0.                    \tag{6}
\end{split}
\]
For instance, before eliminating \(d\) the terms of degree one in \(eU,eV,ed\) in the real numerator are \((2a-4eT)eV-Be d\). The term \(BLT^2a eV\) from substitution raises the linear coefficient after division by \(2a\) from \(D\) to \(L\).

## 3. Existence by Fourier majorization

Use absolutely convergent Fourier series, with norm the sum of absolute coefficients in the complex exponential basis. For the real even or odd series here this is also the sum of absolute cosine or sine coefficients, counting the constant once. It is a Banach algebra by convolution. A majorant \((x,y,c_0,w)\) bounds, respectively, total even frequency mass, total odd frequency mass, absolute constant term, and weighted odd mass. Weight the frequencies \(\pm1\) by 1 and the remaining odd frequencies by \(1/10\). In a pair \([x,y]\) the omitted bounds are \(c_0=x,w=y\). Numerical constants denote constant series bounds. Add bounds componentwise and scale all four entries under scalar multiplication.

For multiplication take
\[
 x_{AB}=x_Ax_B+y_Ay_B,\quad y_{AB}=x_Ay_B+y_Ax_B,\quad c_{0,AB}=x_{AB},
\quad w_{AB}=M(A,B)+M(B,A),
\]
where
\[
 M(A,B)=.55 x_A y_B+c_{0,A}\max(0,w_B-.55y_B).
\]
In a product of a nonconstant even frequency pair and an odd frequency pair, at most one of the sum and absolute difference is 1. The two contributions have equal absolute majorants by conjugate symmetry, giving weight at most \(.55\) on average. A constant factor preserves the weighted odd bound. Splitting off the actual constant mass of the even factor proves the displayed rule. When \(x+y<1\), write
\[
 I(A)=\frac{[1-x,y]}{(1-x)^2-y^2}.
\]
This bounds \((1-A)^{-1}\) by summing all monomials of the geometric series in the two parity classes.

For cosine and sine forcing \(f,h\) the operator \(\mathscr S(f,h)\) inverts the left sides of (6) with right sides \(ef,eh\). For frequency \(n\ge1\) its sine and cosine outputs are
\[
 U_n=e\frac{nf_n-Lh_n}{n^2-DL},\qquad
 V_n=e\frac{Df_n-nh_n}{n^2-DL},\qquad V_0=-ef_0^{\rm const}/L.         \tag{7}
\]
Here \(DL=(1+j)^{-2}=\omega^2<1\). Introduce
\(\gamma=e/(1-\omega^2)=(1+j)^2/((2+j)T^{3/2})\).
For estimates define \(\mathscr B(f,h)\) by the following bounds, with the constant bound on \(U\) set to zero
\[
 \begin{split}
 U&:\ [e(2x_f+Lx_h)/(4-\omega^2),\ \gamma(w_f+Lw_h)],\\
 V&:\ [e(x_f+2x_h/(4-\omega^2)),\ \gamma(Dw_f+w_h)] .
 \end{split}                                                        \tag{8}
\]
Indeed \(n/(n^2-\omega^2)\) decreases for \(n\ge1\) and
\(3(1-\omega^2)/(9-\omega^2)<1/10\) for \(j\le.14\). These facts bound higher modes in (7). The bound for \(V_0\) uses \(L\ge1\).

Here and below majorants of functions with angle-dependent argument are obtained by absolute series expansion. In particular
\[
 \mathcal W(t)=\sum_{n\ge2}s^{n-2}t^n P_n(\cos\theta),\qquad
 P_n(\cos\theta)=\sum_{\ell=0}^n
 4^{-n}{2\ell\choose \ell}{2n-2\ell\choose n-\ell}\exp(i(2\ell-n)\theta),
\]
with \(i\) the imaginary unit. This follows by multiplying the two binomial expansions of \((1-st \exp(\pm i\theta))^{-1/2}\). Each \(P_n\) has mass 1, of parity \(n\). Its angular derivative has mass at most \(n\), and \(P_2=1/4+(3/4)\cos(2\theta)\).

The following rules specify all bounds used in the finite calculation.

* For \(2\le n\le6\), collect the cosine coefficients of \(P_n\). For each \(k=|2\ell-n|\), \(\ell\ge n/2\), use the displayed binomial coefficient product including \(4^{-n}\), doubled when \(k>0\), denoted \(c_{nk}\). Add the masses
\[
 f=(m/a)T^2(sT)^{n-2} c_{nk}(n+1-\rho),\quad
 h=(m/a)T^2(sT)^{n-2} c_{nk} k
\]
to the \(k\)-parity component of \(f_0,h_0\), tracking the constant when \(k=0\). Also accumulate absolute values in (7) using these masses with addition in each numerator, using \(\gamma\) at \(k=1\) and \(ef\) as a bound for the output at zero. For the omitted tail put \(z_0=sT\) and
\[
 C_*=(m/a)T^2\frac{z_0^5}{1-z_0}\left(8+\frac{z_0}{1-z_0}\right),\qquad C_*'=[C_*,C_*].
\]
This sums the majorant \(n+1\) from \(n=7\) on. Add \(C_*'\) to both forcing bounds and \(\mathscr B(C_*',C_*')\) to the output bounds. Call the final forcing bounds \(f_i,h_i\) and output bounds \(U_i,V_i\).

* For trial bounds \(U,V,d\) use the following majorants, now interpreting all operations as operations on bounds. Set \(M=[0,s],\ t_+=T+ed,\ I=I(t_+M),\ I_0=I(TM)\). Use
\[
 \mathcal W(T)\preceq T^2(1,0,.25,0)+T^3 M I_0,\qquad
 \mathcal W(S)\preceq t_+^2 I.
\]
The notation \(\preceq\) means bounded in the four indicated quantities. To bound the differences put
\[
 D_I=M I I_0d,\quad
 D_W=M((t_+^2+Tt_++T^2)dI+T^3D_I),\qquad
 A_*=MT^3 I_0D_I.
\]
Then use
\[
\begin{split}
 \Delta\mathcal W&\preceq D_W+(1,0,.25,0)(2Td)+e d^2,\\
 \Delta\mathcal G&\preceq(3+I)D_W+A_*+(3,0,.75,0)(2Td)+3e d^2,\\
 \Delta\mathcal H&\preceq(2+I)D_W+A_*+(1.5,0,0,0)(2Td)+1.5e d^2 .
\end{split}                                                       \tag{9}
\]
Indeed for \(n\ge3\) the scalar generating series for the three bounds are \(Mt^3 I(tM)\) times \(1,3+I(tM),2+I(tM)\), respectively. Subtract by factoring the difference of each power before taking absolute values. This is the origin of \(D_I,D_W,A_*\). In these formal parity series a factor \(M^{n-2}\) records a single arbitrary angular factor of parity \(n\) and mass at most \(s^{n-2}\). No relation between successive \(P_n\) is needed. For the three tails in (9) and the bound for \(\mathcal W(S)\), keep just the two parity sums and reset \(c_0=x, w=y\). Likewise, in the final term on each line of (9), compute the parity sums of \(d^2\) and reset \(c_0=x, w=y\) before scaling. Multiplication by \(P_2\) or its angular derivative preserves parity and costs at most the respective masses 1 or 1.5. The extra savings in (9) come from using their frequency distributions on the terms linear in \(d\).

* Apply (5) and (6) with all signs replaced by addition of absolute majorants. In \(R_d\) replace the prefactor \(T\) of the first term by 1 only, leaving \(3T+ed\) unchanged. Use \(2L-1\) for \(|1-2L|\), \(1-D\) for \(|1-D|\), and the majorant \(a^{-1}I(eV/a)\) for \(1/Q\). This yields \(d_{\rm new},F,J\). Put \((U_{\rm new},V_{\rm new})=(U_i,V_i)+\mathscr B(F,J)\).

Section 5 verifies that the three new bounds fit inside the trial bounds in the first three entries, with trial \(w=y\), and that \(e\) times each trial norm is at most \(.075\). We explain why these inequalities suffice. For fixed trial functions \(U,V\), the right side of (5) maps the closed trial set for \(d\) into itself and is a contraction. To see this use \(\delta=ed,\ \eta=eV,\ P=eU\). Each has norm at most \(.075\), and \(\|S\|\le1.075\). The binomial expansion gives \(\|\mathcal W(S)\|\le2\) and \(\|\mathcal W_t(S)\|\le5\) by the series \(u^2/(1-su)\) and its derivative at \(u=1.075\). The Lipschitz constant in \(\delta\) for \(e\) times the right side of (5) is at most
\[
 L\big[\tfrac12 e^2(6\cdot .075+3\cdot .075^2)
       +me^2(2+1.075\cdot5)+1.33\cdot .075+.075^2\big]<1/3 .
\]
The unique fixed point depends continuously on \(U,V\). The composition of this solution with the right sides in (6) and the inverse (7) is a continuous compact self-map of the closed convex product of the two trial sets. Compactness follows because the inverse coefficients tend uniformly to zero on the tail for fixed \(e>0\), and the forcing is bounded. The Schauder fixed point theorem yields a solution. Equivalently one can project this map to finitely many Fourier modes, use Brouwer's theorem there and pass to a convergent subsequence by the same uniform tail estimate.

Equations (6) yield continuously differentiable \(U,V\) by termwise differentiation. The constraint with \(S\) is on the chosen component since \(sS<p\) by \(s<p/R,\ R>2,\ S\le1.075\). Its nonzero radial derivative makes \(S\) smooth in \(U,V,\theta\), so ordinary differential equation regularity makes the graph smooth. Since \(Q>0\), following (4) on the graph through one full turn of \(\varphi\) gives one simple periodic orbit. We use the bounds
\[
 |S-T|\le d_*,\quad |P|\le r_*,\quad |Q-a|\le v_*,
 \quad |P_\theta|\le r'_*,\quad |Q_\theta|\le v'_* .                \tag{10}
\]
The first three are \(e\) times the respective trial norms for \(d,U,V\). For the last two take the total masses of \(e^2(f_i+F)+eLV\) and \(e^2(h_i+J)+eDU\) from (6).

## 4. Strict angular drift away from collision

Initially take \(w=\beta-z\mathcal A(\theta)\), and put
\(\delta=u-\mathcal A=x+iy,\ k=4et\).
For complex vectors let \([a,b]=\operatorname{Im}(\bar a b)\). Off the graph, the angular velocity is \(N/|\delta|^2\), where
\[
 N=[\delta,(ik-\mathcal A)u-g-ih-2Y\mathcal A_\theta].
\]
This follows by differentiating \(z(u-\mathcal A)\) using (4). Subtraction of the graph equation gives the useful identity
\[
 N=(k-Q)|\delta|^2+
 [\delta,(t-S)(-J_1+iK_1)-2y\mathcal A_\theta],                  \tag{11}
\]
where a subscript \([1]\) denotes the divided difference between \(t\) and \(S\) at fixed angle, with derivative at equality, and
\[
 J_1=4eQ-3e^2(t+S)-2me^2\mathcal G_{[1]},\qquad
 K_1=4eP+2me^2\mathcal H_{[1]} .
\]
Write \(q_-=a-v_*,\ q_+=a+v_*,\ A_*=(r_*^2+q_+^2)^{1/2}\) in this section, \(S_+=T+d_*\), and \(D_*=r'_*+\sqrt{(r'_*)^2+(v'_*)^2}\). The last term with \(\mathcal A_\theta\) in (11) is bounded above by \(D_*|\delta|^2\), by the larger eigenvalue of the quadratic form \(2P_\theta y^2-2Q_\theta xy\).

**Inner estimate.** Choose the cut \(b_c\) to be \(1.50\) or \(1.70\) as in Section 5. For \(t\le l\), with \(l=1.05\) or \(b_c\), set
\[
 f=(1-sl)^{-1},\quad h_+=(1-s S_+)^{-1},\quad
 W_1=(l+S_+)f+S_+^2 s f h_+,
\quad G_1=(2+f)W_1+S_+^2 s f h_+^2,\quad
 H_1=(1+f)W_1+S_+^2 s f h_+^2 .
\]
These majorize the three absolute divided differences by the generating series \(t^2/(1-st)\) and its companions multiplied by \(2+(1-st)^{-1}\) and \(1+(1-st)^{-1}\). The bounds use monotonicity in both nonnegative endpoints of the divided difference of each positive power. Define
\[
 K=4e r_*+2me^2H_1,\quad J=4e q_++2me^2G_1,\qquad
 C_1=\frac{S_+}{2-lS_+[e^2(l+S_+)+2me^2W_1]} .
\]
Check that this denominator is positive and \(4q_-\ge3e(l+S_+)+2meG_1\), giving \(0\le J_1\le J,\ |K_1|\le K\). Subtracting the two speed equations gives
\[
 t-S=-t C_2 (b^2-|\mathcal A|^2),\qquad
 C_2=\frac{S}{2-tS[e^2(t+S)+2me^2\mathcal W_{[1]}]}\in(0,C_1].
\]
Thus the \(K_1\) term in (11), divided by \(|\delta|^2\), is bounded above by \(t C_1K(b+A_*)\). For the \(J_1\) term use
\[
 -\frac{y(b^2-|\mathcal A|^2)}{|\delta|^2}
 =\frac{-y(|\delta|^2+2Px+2Qy)}{|\delta|^2}
 \le\frac{(b+A_*+2r_*)^2}{8q_-}.
\]
This maximizes a quadratic in \(|y|/|\delta|\). When \(t\ge1.05\), (2) gives \(b<.992<q_-\), so \(y<0\) and \(b^2-|\mathcal A|^2<0\), making the term nonpositive.

From (2) we have \(tb^2\le2,\ tb\le1.04\) on \(t\le1.70\). For the second bound, \(2t-t^2+t^4/27\le1+1.2^4/27\) up to \(1.2\), then the polynomial decreases to \(1.70\) as its derivative is negative there. Thus the two strict checks are
\[
 4el+D_*+C_1K(1.04+l A_*)+
 \mathbf 1_{\{l=1.05\}} C_1 J
 \frac{2+2.08(A_*+2r_*)+l(A_*+2r_*)^2}{8q_-}<q_- .                 \tag{12}
\]
They bound the angular velocity strictly away from zero on the negative side throughout this region, including as the binding is approached.

**Outer estimate.** For \(b_c\le t<3\) put \(\kappa=.65\) and let \(Z\) be any positive lower bound on \(Z(t)\) from (1). Check
\[
 q_->\kappa r_*+b\sqrt{1+\kappa^2}.
\]
At \(b=0\) the original numerator is \(Ph-Qg<0\). For \(b>0\), write \(\xi=Y/b,\ \zeta=|X|/b\), so \(\xi^2+\zeta^2=1\). Direct expansion gives
\[
 N=(k-Q)b^2+Ph-Qg+(g+P^2+Q^2-kQ)Y-(h+kP)X
 -2Y[(X-P)Q_\theta-(Y-Q)P_\theta].
\]
The coefficient of \(g/b\) in the upper bound on \(N/b\), after using \(|h|\le\kappa g\), is at most \(-Q+b\xi+\kappa(r_*+b\zeta)<0\). Consequently
\[
 \frac Nb\le
 (k-Q)b+r_*^2+2(r_*v'_*+Q r'_*)-Z(Q-\kappa r_*)
 +(Zb+Q^2-kQ-2br'_*)\xi
 +(\kappa Zb+kr_*+2bv'_*)\zeta.                                   \tag{13}
\]
We used \(|\xi|\le1\) on the outside of the derivative term and \(Q-b\xi>0\) inside. For fixed \(\xi,\zeta\) this expression is affine in \(b\) and quadratic in \(Q\) with quadratic coefficient \(\xi\). For \(Q\in[q_-,q_+]\), subtracting the endpoint chord from the quadratic gives \(-\xi(Q-q_-)(q_+-Q)\le(q_+-q_-)^2/4\). This bound holds also for enlarged endpoints enclosing a whole parameter box. On each interval \(l\le t\le h_t\) use \(Z=Z(l)\) and check the endpoints \(b=0,\sqrt{2/l-1+l^2/27}\) and \(Q=q_-,q_+\). The speed bound decreases on \((0,3]\). At each endpoint pair add \((q_+-q_-)^2/4\) and the Euclidean norm of the last two coefficients in (13) to its constant part and check strict negativity.

## 5. Reproducible finite inequalities

Here are details of the finite calculation for (5)–(13), including a subdivision algorithm so that the inequalities can be checked without a search for good trial functions. The auxiliary variable \(p\) is the collinear distance, independent of energy. Put \(u_p=1-p,\ f_p=1+p+p^2,\ j_p=1+u_p+u_p^2\). The collinear equation gives
\[
 m=\frac{u_p^3 f_p}{u_p^3 f_p+p^3j_p},\qquad
 R=2+p^3+u_p^2(2+u_p)f_p/j_p,\qquad
 e_c^2=(p^3+u_p^3f_p/j_p)/R^3.
\]
The mass decreases with \(p\), since the ratio \(A/m\) increases, as is also seen from \(A=p^3(1+m(2-p)/(1-p)^2)\).

Start at \([0,1]\times[0,.193]\) in \((p,e)\). A box is checked by the following procedure. Use upper endpoints for positive majorants and lower endpoints for subtracted quantities and positive divisors, with the details below. The closed enlargement at \(e=0\) uses the nonsingular expression for \(\gamma\) in Section 3.

1. Bound \(m\) above at the left endpoint. Bound \(R\) below termwise by the displayed formula with independent ranges for \(p,u_p,f_p,j_p\). Bound \(s\) above by the smaller of \(1/3\) and \(p_{\max}/R_{\min}\). Bound \(e_c\) above termwise and cap the upper \(e\) by this and by \(.192451\). Discard if the lower \(e\) exceeds this cap.
2. Enclose \(\sqrt T\) by 19 bisections of \(q^2+2eq^3=1\) on \([.86,1]\) at both endpoints, decreasing the lower result by \(10^{-19}\) and checking its polynomial value is below 1. Bound \(j=(1-T)/2\) and derive bounds for \(a,D,L,B,\omega^2,\gamma\) by the indicated formulas. For the lower bound of \(\rho\) use \(\max(0,4e_{\min}a_{\min}-6e_{\max}^2T_{\max})T_{\min}^2/2\).
3. Start at \(U_i,V_i,[0,0]\). At each trial check that the three norms times the upper \(e\) are at most \(.075\). Compute the three new majorants by Section 3. Accept the trial as soon as each new \(x,y,c_0\) is at most the corresponding trial entry. Otherwise replace the trial bounds by the new ones, resetting \(w=y\) and multiplying all entries by \(1.08\) on steps \(3,7,11,15,19\) (steps counted from 1). Stop unsuccessfully after 22 steps or if the norm check fails.
4. Use (10), with lower and upper \(a\) in \(q_-,q_+\) respectively. For interpolation in (13), use \((q_+-q_-)^2/4\) for this enlarged interval, since the interval now incorporates variation in \(a\) as well as \(Q-a\). Set \(b_c=1.70\) when \(e_{\min}<.06\), and \(1.50\) otherwise. Check the inner estimates including \(q_->.992\). Start the outer test on \([b_c,3]\), bisecting any unsuccessful \(t\)-interval up to depth five. For \(k\) use \([4e_{\min}l,4e_{\max}h_t]\) on each interval, maximizing the absolute first linear coefficient of (13) over these endpoints.
5. If the trial search or angular test fails, bisect the parameter box along \(e\) if five times its width in \(e\) exceeds the width in \(p\), and along \(p\) otherwise. Check both children.

With 80 significant decimal digits and outward rounding this gives the following finite results. The verifier rounds upper arithmetic toward positive infinity and obtains lower products and quotients by negation. Square roots are bracketed by the adjacent decimals on each side of a correctly rounded value. Subdivision endpoints are terminating decimals. For the mass inputs the endpoints have at most 13 fractional digits, so the products up to degree five there are exact. All checks terminate before needing to split a parameter box at depth 20.

| Terminal box type | Number |
|---|---:|
| Above critical parameter range | 62 |
| Invariant bounds and both angular checks verified | 152 |
| Unresolved | 0 |

This calculation encloses all parameters in the boxes and sums the omitted Fourier tail. It requires no trajectory integration.

## 6. Collision, topology and return

The angular function so far is defined away from collision and the periodic graph. We remove the angular dependence in the correction near collision. For a smooth cutoff \(\chi(t)\) which is zero for \(t\) sufficiently small and 1 for \(t\ge t_0\), replace \(\mathcal A\) by
\[
 \widehat{\mathcal A}=ia+\chi(t)(\mathcal A-ia),\qquad
 \widehat w=\beta-z\widehat{\mathcal A}.
\]
Take \(0\le\chi\le1\). The quantity \(\sup|t\chi_t|\) can be made arbitrarily small for any \(t_0>0\) by using a sufficiently long transition in \(\log t\). For \(t_0\) sufficiently small the new zero locus is unchanged since \(b\) grows without bound uniformly as \(t\) tends to zero.

Here is the transversality check in the transition. The numerator before (11), with the hatted correction, has the additional term
\[
 [u-\widehat{\mathcal A},-2tX\chi_t(\mathcal A-ia)]
\]
since \(t'=2t X\). Divide by \(b^2\). The other terms have upper bound
\[
 -q_-+D_*+o(1)
\]
uniformly as \(t\) tends to zero. Indeed \(k\) tends to zero, \(g,h\) are bounded, the correction remains bounded with imaginary part at least \(q_-\), and the leading derivative term is the quadratic form \(2\chi(P_\theta Y^2-Q_\theta XY)/b^2\) from (11). The additional term after division is bounded above by \(2(1+A_*/b)|t\chi_t|\,|\mathcal A-ia|\). By (12), \(D_*<q_-\). Choose \(t_0\) small and then the logarithmic transition long enough to preserve strict negativity. At collision \(\widehat w=\beta,\ \widehat w'=-ia\beta\), so the angular velocity is \(-a<0\).

The normalized map
\[
 (z,\beta)\longmapsto \frac{(z,\widehat w)}
 {\sqrt{|z|^2+|\widehat w|^2}}
\]
is a diffeomorphism to the unit three-sphere. Indeed off collision in the coordinates \((\varphi,u)\) it keeps \(\varphi\) and replaces \(u\) by \(u-\widehat{\mathcal A}\). At fixed \(\varphi\) the derivative in \(u\) of the subtracted function has norm at most
\[
 |\mathcal A-ia|\cdot|t\chi_t|\frac{2b}{g+b^2}
\]
by implicit differentiation of the speed equation. This is zero away from the transition and can be made smaller than \(1/2\) there. The resulting map of the plane has a smooth inverse by contraction and the inverse function theorem. At \(z=0\), the circle of velocities of length \(\sqrt2\) maps bijectively to the second coordinate circle. The derivative in the \(z\)-plane of the first output is multiplication by \(1/\sqrt2\), and the velocity angle is preserved along the circle, giving local invertibility there too.

Pull back the closed hemisphere on which the second complex coordinate is real and nonnegative. It is a smooth embedded disk bounded by the periodic graph. Its interior is transverse by strict angular drift. This drift is bounded away from zero in absolute value off the binding, by (12) near the binding and compactness elsewhere. Every trajectory other than the binding exists for all regularized times, avoids the binding by uniqueness, and has a lifted argument decreasing at least at this uniform rate. It therefore crosses the interior in both time directions. The choice of primary was arbitrary, proving the theorem.


## Appendix. Outer estimates on the bounded component

Let \(x\) be the collinear distance from the selected primary, \(A=1-m\) its mass, \(y=\cos\theta\), \(D=(1-2ry+r^2)^{1/2}\), \(W=D^{-1}-1-ry\), and
\[
 H(r,y)=A/r+r^2/2+mW,\quad C=H(x,1),\quad c>C,\quad
 t=2cr/A,\quad b^2=(H-c)/c.
\]
Here \(0<r<x<1\), \(H\ge c\). In the notation
\[
 cg=c-\tfrac32r^2-m(W+rW_r),\qquad ch=-mW_\theta,
\]
we have
\[
 g>0,\qquad |h|\le \sqrt{7/17}\,g,\qquad
 g^2\ge \frac{(3+t)^2}{3(6+t)}\,t b^2 .
\]

**Reduction to the collinear ray.** Set \(a=1-x,\ u=1-r\). As functions of \(y\) on \([-1,1]\), both \(W\) and \(W+rW_r\) are convex and maximal at \(1\). Indeed
\(W+rW_r=(1-ry)D^{-3}-1-2ry=(D^{-1}+(1-r^2)D^{-3})/2-1-2ry\).
The differences of their endpoint values at \(1\) and \(-1\) are \(2r^3/(1-r^2)\) and \(4r((1-r^2)^{-2}-1)\), respectively. Also
\[
 |W_\theta|^2\le 2r(u^{-3}-1)\,[W(r,1)-W(r,y)] .
\]
For \(W_y\ge0\), convexity bounds the bracket below by \((1-y)W_y\). For \(W_y<0\), comparison first with \(-1\) instead gives \((1+y)|W_y|\). Use \(W_y=r(D^{-3}-1)\), \(|W_y|\le r(u^{-3}-1)\) by convexity of the inverse cube, and \(|W_\theta|^2=(1-y^2)W_y^2\).

The critical equation \(H_r(x,1)=0\) gives \(A=x^3(1+m(2-x)/a^2)\). Direct subtraction using \(W(r,1)=r^2/u\) gives
\[
 \begin{split}
 H(r,1)-C&=(x-r)^2 T,\qquad T=\frac{A}{rx^2}+\frac12+\frac{m}{a^2u},\\
 C-\tfrac32r^2-m(W+rW_r)(r,1)&=(x-r)G,\qquad
 G=\tfrac32(x+r)+m\left(\frac{u+a}{a^2u^2}-2\right)>0 .
 \end{split}
\]
In particular \(cg\ge(x-r)G\), and \(m[W(r,1)-W(r,y)]\le H(r,1)-C\).
Thus \((h/g)^2\le 2mr(u^{-3}-1)T/G^2\).

For the radial estimate it suffices to consider \(b>0\) and \(y=1\). Write \(R(t)=(3+t)^2/(3(6+t))\). At fixed \(r\), put \(B=\tfrac32r^2+m(W+rW_r)(r,1)>0\). On \(C\le c<H(r,1)\),
\[
 \frac{d}{d\log c}\log\frac{g^2}{tb^2}
 =\frac{2B}{c-B}+\frac{c}{H(r,1)-c}
 \ge \frac t2 \ge \frac{t(t+9)}{(t+3)(t+6)}
 =\frac{d}{d\log c}\log R(t).
\]
Here \(H(r,1)-c\le A/r\), since \(r^2/2+mr^2/u<C\). We need only show the estimate at \(c=C\). The two remaining inequalities are
\[
 34mr(u^{-3}-1)T\le7G^2,\qquad
 G^2 A/(2r C^2 T)\ge R(2Cr/A).
\]

**Finite coefficient calculation.** Put
\[
 f=1+x+x^2,\quad j=3-3x+x^2,\quad k=9-10x+3x^2+x^4,\quad
 p=a^3 f,\quad d=p+x^3j .
\]
Then \(m=p/d,\ A=x^3j/d,\ C=x^2k/(2d)\), and
\[
 U=2du^2G=3(x+r)du^2+2af(u+a-2a^2u^2),\quad
 V=2druT=2xju+dru+2afr.
\]
Clearing positive factors, the two polynomials required to be nonnegative are
\[
 P=7U^2-68p(1-u^3)V,\qquad
 Q=3(6xj+rk)j^2U^2-(3xj+rk)^2 k^2 V u^3 .
\]
Set \(x=(l+h z)/(2(1+z))\), \(r=x w/(1+w)\) with \(z,w>0\). Multiply by \(2^n(1+z)^n(1+w)^b\) for total degree \(n\) and degree in \(r\) equal to \(b\). The table gives the number of nonzero coefficients and the least such coefficient. It can be checked by adding, for each term \(c_{ij}x^i r^j\), with \(v=i+j\), the following contribution to the coefficient at \((H,J)\)
\[
 c_{ij}2^{n-v}{b-j\choose J-j}
 \sum_{\alpha=0}^v {v\choose\alpha}l^{v-\alpha}h^\alpha
 {n-v\choose H-\alpha}.
\]
Out-of-range binomial coefficients vanish. This is the expansion of \((l+hz)^v(1+z)^{n-v}w^j(1+w)^{b-j}\) with the indicated constant multiplier.

| Polynomial | \(l,h\) | \(n,b\) | Count | Minimum |
|---|---|---|---:|---:|
| \(P\) | \(0,1\) | \(14,6\) | 89 | 102816 |
| \(P\) | \(1,2\) | \(14,6\) | 93 | 102816 |
| \(Q\) | \(0,2\) | \(27,7\) | 129 | 391378894848 |

All coefficients are nonnegative on the indicated subdivisions. Continuity covers \(x=1/2\). This proves both inequalities without discretizing the mass, angle or energy.


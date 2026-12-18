# A time-ordered local model for entangled Werner states at every finite depth

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-7280 / Negative answer / 18 December 2026

**Answer to PC-7280 [9]: no.** The fixed entangled mixed state at visibility $37/100$ below is a counterexample to Barrett’s Hypothesis 2 [10]. The same theorem gives a partial exclusion for the different existence question PC-281. See §6 for precise scope and continuous outcomes.

## 1. Result

**Theorem 1.** On a single two-qubit Werner state
$$
 \rho_v=v|\psi^-\rangle\langle\psi^-|+(1-v)I_4/4,\qquad
 |\psi^-\rangle=(|01\rangle-|10\rangle)/\sqrt2,
$$
all finite sequences of local instruments on both sides have a time-ordered local model whenever
$$
                     \boxed{0\le v\le37/100.}                         \tag{1}
$$
The same uniform law on **15 shared labels** works at every depth. Alice uses a causal classical rule with private randomness. Bob uses the Born probabilities of a local hidden qubit, equivalently a classical simulation of those probabilities. The model works for arbitrary finite menus and outcomes, local adaptation and private quantum memories. No bound on one party's depth is required as a function of the other party's.

The state is entangled for $v>1/3$, since its partial transpose has eigenvalue $(1-3v)/4$. Thus (1) answers the single-copy question in §3 of Hirsch et al. [3] for the entire interval considered there (both 0.3636 at the end of §2 and 0.3656 near Theorem 1). They had a model depending on Alice's preliminary filter. Here a single prior is fixed before **either** first instrument is chosen. Conditioning on fixed local filter successes of positive joint probability reweights this law independently of later inputs, so the continuation remains time-ordered local. This also applies to coarse success events, by mixing over full preliminary records.

**Scope.** PC-281 [1] asks for the existence of a state satisfying three conditions [2, Open Problem 2]. We exclude an interval of candidates by proving that condition (iii) fails. We do not decide existence for other states, assert optimality of (1), or address joint operations across several copies. For background on hidden nonlocality see [4,5].

**Comparison.** Titov [6] proved a depth-$n$ bound $1/(3-(73/273)^{n-1})$ on one side, allowing arbitrary finite depth on the other. Our review [7] strengthened $73/273$ to $2-\sqrt3$. Both bounds tend to $1/3$. We use the reduction to prefix effects in [6], but replace the decreasing reserve with a polygon of allowed responses at each prefix. Every point of the polygon survives **every** next instrument choice, through a compatible choice of child points. We do not improve the one-round steering visibility $1/2$ [8].

## 2. Prefix effects and the lifting problem

Pull each prefix effect back to the input qubit by the adjoints of the local maps in reverse order, starting at the identity. Private ancillas are absorbed into the maps. Alice's effect is $a(I+u\cdot\sigma)$ with Pauli vector $\sigma$, mass $a\ge0$ and Bloch coordinate $|u|\le1$. The root has $(a,u)=(1,0)$. At positive mass, every next instrument gives children $(a_i,u_i)$ with
$$
 p_i=a_i/a,\qquad \sum_i p_i=1,\qquad \sum_i p_i u_i=u ,            \tag{2}
$$
because the sum over outcomes is trace preserving. Zero effects have only zero descendants and are assigned zero probability. All statements below omit zero-weight children. For Bob's effect $c(I+w\cdot\sigma)$ the joint probability is
$$
                     ac(1-v u\cdot w).                                \tag{3}
$$


We seek vectors $n_\lambda$ of norm one and positive densities $P_\lambda$ attached to each Alice prefix such that, for uniform $\lambda$,
$$
 \mathbb E_\lambda P_\lambda=1,\qquad
 \mathbb E_\lambda P_\lambda n_\lambda=-v u,\qquad
 \sum_i p_i P_{\lambda,i}=P_\lambda .                                 \tag{4}
$$
Take $P_\lambda=1$ at the root. Alice chooses child $i$ with probability $p_i P_{\lambda,i}/P_\lambda$. Products telescope to $aP_\lambda$. Bob applies his own instruments to $(I+n_\lambda\cdot\sigma)/2$, giving conditional prefix probability $c(1+n_\lambda\cdot w)$. Averaging the product proves (3) for each pair of histories. This works on adaptive paths as their settings are fixed once the path and the control rules are fixed. If deterministic local tables are desired for a given finite experiment, sample all the private random choices for all histories in advance. The count 15 refers to the shared label with stochastic local responses.

The last equality in (4) must hold separately for each next choice with the **same** parent. Recomputing the parent using the chosen continuation would not suffice.

## 3. A pentagon that can always be refined

First work in a fixed oriented Euclidean plane, projecting $u$ onto its closed unit disk. Use indices $j$ modulo 5. In this plane and a separate auxiliary plane, respectively, take
$$
 \theta_j=2\pi j/5,\qquad n_j=(\cos\theta_j,\sin\theta_j),\quad
 m_j=(-\sin\theta_j,\cos\theta_j),\qquad
 z_j=(\cos 2\theta_j,\sin 2\theta_j).
$$
Let $x_j=n_j\cdot u,\ y_j=m_j\cdot u$. All terminating decimals below denote exact rationals. Set
$$
 b=1.11,\quad \alpha=0.0732,\quad \ell=0.1845,\quad A=0.771,\quad t=5/8,
 \qquad h(x,y)=\alpha-\ell x+A\frac{y^2}{1+t x}.
$$
Use the auxiliary polygon
$$
 h_j(u)=h(x_j,y_j),\qquad
 K(u)=\{T\in\mathbb R^2:z_j\cdot T\le h_j(u)\text{ for all }j\}.   \tag{5}
$$
The function $h$ is convex on the disk: the last ratio is the supremum over real $q$ of $2q y-q^2(1+t x)$. The denominator is at least $3/8$. Write $\kappa=2\cos(2\pi/5)=(\sqrt5-1)/2$.

**Two scalar tests.** On the whole disk,
$$
 1-bx_j> h_j(u),\qquad
 h_{j-2}(u)+h_{j+2}(u)>\kappa h_j(u).                                \tag{6}
$$
We certify these in §5. The neighbors are $j\pm2$, since the normals use **twice** the physical angle. In particular some support values may be negative; absolute values cannot be inserted in (5).


**Lemma.** $K(u)$ is a nondegenerate pentagon with the indicated support values. Under every split (2),
$$
                       K(u)\ \subseteq\ \sum_i p_i K(u_i) .            \tag{7}
$$
Here the right side consists of all weighted sums of one point per child.

*Proof.* Order the five unit normals cyclically by angle, calling them $e_r$ with bounds $H_r$. Their spacing is $\gamma=2\pi/5$. Intersect the consecutive boundary lines $r,r+1$ at $V_r$. The displacement $V_r-V_{r-1}$ along the positive tangent at $e_r$ has signed length
$$
               (H_{r-1}+H_{r+1}-2\cos\gamma\,H_r)/\sin\gamma>0 .
$$
This follows by writing each intersection as $H_r e_r$ plus its tangent coordinate. All vertices satisfy all the half-spaces: along the cycle starting at $V_r$, projection on $e_r$ first decreases for two edges and then increases for two back to $H_r$ at $V_{r-1}$, since the increments have signs of $-\sin(j\gamma)$ for $j=1,2,3,4$. In the cone generated by $e_r,e_{r+1}$ every nonnegative combination of those two bounds is attained at $V_r$. These cones cover the plane, proving that the convex hull is exactly the intersection.

Thus in any fixed direction the support function of $K(u)$ is a nonnegative combination of two fixed neighboring $h_j(u)$, hence convex in $u$. Applying Jensen gives (7) by support comparison, since supports add under Minkowski addition. Equivalently, the polygon with bounds $\sum_i p_i h_j(u_i)$ contains $K(u)$ and has vertices $\sum_i p_i V_r(u_i)$ by linearity of line intersection. Write the parent point in barycentric coordinates of a triangle of these averaged vertices and use the same coefficients for each child. This gives a rule depending only on the current split and the parent; ties can be broken by the first feasible triangle in a fixed ordering. $\square$


## 4. The shared variable and the spin moments

Choose one of the three coordinate planes uniformly, then $j$ uniformly. The hidden Bloch vector is the corresponding $n_j$ embedded in that plane. For each plane Alice starts at $T=0\in K(0)$ and maintains $T\in K(u)$ by the lemma. Set
$$
                       P_j(u,T)=1-b x_j-z_j\cdot T .                   \tag{8}
$$
The first test in (6) gives strict positivity. The root value is 1. At a split choose $T_i\in K(u_i)$ with $\sum_i p_i T_i=T$. Since (8) is affine jointly in $u,T$, this proves pointwise conservation, including at repeated or rank-one effects. The choice of $T$ may depend on history. Indeed, an affine selection $T(u)$ on the whole disk would be impossible: $\sum_j z_j\cdot T(n_j)=0$ by Fourier orthogonality, but each summand would be at most $\alpha-\ell<0$.

With $\Pi$ the orthogonal projection on this plane, the fifth roots of unity give
$$
 \sum_j n_j=0,\quad \sum_j z_j=0,\quad
 \sum_j n_j z_j^{\mathsf T}=0,\quad \frac15\sum_j n_j n_j^{\mathsf T}=\Pi/2 .
$$
The mixed term has only frequencies 1 and 3. Thus the mean of (8) within the plane is one and its vector moment is $-b\Pi u/2$, independent of $T$. Averaging the planes gives $-bu/3$ because their projections sum to $2I_3$. This is (4) with $v=b/3=37/100$. At lower visibility Bob simply starts with Bloch vector $(3v/b)n_j$. This completes Theorem 1 subject to (6).

**Corollary (anisotropic correlations).** Let a physical two-qubit state have maximally mixed local states and real spin tensor $C$, so (3) reads $ac(1+u^{\mathsf T}C w)$. It also has a time-ordered local model at all finite depths if its singular values $s_i$ obey
$$
                   \max_i s_i\le b/2,\qquad \sum_i s_i\le b .           \tag{9}
$$
Indeed in singular vector frames the planar construction gives a diagonal correlation term of magnitude $b/2$ along each of two chosen axes, with either sign independently, by reflecting Bob's labels. Such a frame change need not be a physical channel: the reflected unit vectors still give valid local hidden qubits. These planar response tables need not separately be quantum joint states. Averaging signs cancels either or both axes. Finally $(2s_i/b)_i$ lies in the unit cube cut by coordinate sum at most two, whose vertices are exactly the binary vectors of weight at most two (a fractional vertex could be perturbed in one coordinate, or in two opposite directions at a tight sum). Mixing the tables accordingly proves the claim.


## 5. An algebraic certificate on the disk

For the first inequality, use $y^2\le1-x^2$ and multiply the gap by $1+tx$. It is bounded below by
$$
 (1-\alpha-(b-\ell)x)(1+tx)-A(1-x^2)
 =\frac{3081}{16000}x^2-\frac{277}{800}x+\frac{779}{5000}>0 ,
$$
whose discriminant is $-9271/80000000$.

For the second put $x=x_j,\ y=y_j,\ w=y^2$ locally, and write
$$
 d=\cos(4\pi/5)=-(1+\sqrt5)/4,\qquad e=1-d^2,\qquad
 U=1+tdx,\qquad D=U^2-t^2 e w.
$$
The neighboring coordinate pairs are $(dx\pm\sqrt e\,y,dy\mp\sqrt e\,x)$. Thus $D$ is the product of their positive denominators. Multiply the second gap in (6) by $(1+tx)D$. The result is
$$
 \begin{aligned}
 F(x,w)={}&(1+tx)\big\{[(2-\kappa)\alpha+\sqrt5\,\ell x]D\\
 &\qquad +A[2U(d^2w+ex^2)+4tdexw]\big\}-\kappa A w D .
 \end{aligned}                                                        \tag{10}
$$
Here $\kappa-2d=\sqrt5$. Write $w=(1-x^2)r$, $0\le r\le1$ (including $x=\pm1$), and set $G(x,r)=F(x,(1-x^2)r)$. This is quadratic in $r$. Its Bernstein form is
$$
 G=(1-r)^2 P_0+2r(1-r) P_1+r^2 P_2,\qquad
 P_0=G(x,0),\quad P_1=P_0+\tfrac12 G_r(x,0),\quad P_2=G(x,1).
$$
We give small integer bounds to check positivity of all three quartics. In each row let $q=x+\eta$. For $a_i$ defined by $10^6 P_j(x)=\sum_{i=0}^4 a_i q^i$, the entries $L_i$ satisfy $L_i\le a_i<L_i+1$:
$$
\begin{array}{c|c|rrrrr}
 j&\eta&L_0&L_1&L_2&L_3&L_4\\ \hline
 0&0.560&354&-1166&269444&153938&-102438\\
 1&0.860&9403&1839&1211403&-1119969&303708\\
 2&0.893&366&-2830&2780102&-2840209&774162
\end{array}
$$

These enclosures follow by expanding (10), reducing modulo $(\sqrt5)^2=5$ and using $22360679774<10^{10}\sqrt5<22360679775$ by squaring. For example the coefficient of $q^i$ is $10^6\sum_{k=i}^4 {k\choose i}(-\eta)^{k-i}[x^k]P_j$. No numerical root tests are required.

In every row $a_0+a_1 q+10^5 q^2>0$ since $(|L_1|+1)^2<4 L_0\,10^5$. The rest is $q^2$ times
$$
                   (a_2-10^5)+a_3 q+a_4 q^2 .
$$
In rows 1 and 2 this is a positive quadratic by $(|L_3|+1)^2<4L_4(L_2-10^5)$. In row 0 it is concave and at both endpoints $q=-0.44,1.56$ its lower bound $L_2-10^5+L_3 q-|q|+L_4 q^2$ is positive. This proves (6) everywhere, including the rim of the disk. The companion certificate script checks the exact identities and rational enclosures. Separate instrument simulations test the representation and the recursion, not the universal quantifier.

## 6. The quantifiers in PC-7280

**Counterexample.** Take the fixed mixed state $\rho_{37/100}$. Its three smaller eigenvalues are $63/400$ and its remaining eigenvalue is $211/400$; its partial transpose has eigenvalue $-11/400$. Theorem 1 gives a single prior and a causal rule for arbitrary finite depths. Thus the answer to [9] is **no**. This refutes Barrett's Hypothesis 2 [10] for single copies. It concerns panel (a) in [11], not the broadcast experiment in panel (c). The distinction from a one-round all-POVM model matters, as illustrated by [12]. No party needs the other party's choices, its own future choices, the total depth or the final branch on which one may later condition.

**Beyond finite lists.** For clarity, the rule also works for the usual continuous-outcome formulation (standard Borel records, measurable instruments and separable quantum memories). Arbitrary setting menus cause no difficulty since each step uses only the current choice. Here are details to avoid assuming that a single continuous record has positive probability.

Maintain on Alice's side the completely positive prefix map $\Phi$ from the **initial qubit** to the current memory, normalized by $\operatorname{tr}\Phi(I/2)=1$. Its effect is $I+u\cdot\sigma$. Start with the identity map. For the next instrument $\mathcal I$ use as reference outcome law
$$
             p(B)=\operatorname{tr}[\mathcal I(B)\Phi(I/2)].
$$
Write $\mathcal I(d\xi)\Phi=p(d\xi)\Phi_\xi$ for normalized CP map densities. To see existence, take the positive Choi operator measure obtained by applying the composed maps to one half of a unit maximally entangled qubit pair. Its trace is $p$. Take scalar Radon–Nikodym derivatives of its countably many matrix entries in a fixed basis. Positivity on finite rational vectors and trace one (by monotone convergence of partial diagonal sums) hold simultaneously almost everywhere. They give positive trace-class Choi densities, hence normalized CP maps from the qubit. Measurable versions in the past parameters are obtained by ratios on refining finite generating partitions, using the scalar martingale convergence theorem for each entry, with a fixed normalized default on the exceptional set. Thus the effects $I+u_\xi\cdot\sigma$ have $\int u_\xi\,dp=u$.

In (7) use averaged vertices $\int V_r(u_\xi)\,dp$ instead of finite sums. These exist since all vertices are continuous and bounded on the disk. Convexity and the same finite triangle rule give a measurable $T_\xi$ with $\int T_\xi\,dp=T$. Alice uses the probability kernel
$$
              p(d\xi)\, P_j(u_\xi,T_\xi)/P_j(u,T)
$$
and continues from $(\Phi_\xi,T_\xi)$, keeping one auxiliary point per plane. Null sets remain null. The product of reference kernels times the normalized prefix map gives the actual CP map measure by iteration, and the likelihood ratios telescope as before. Bob may simply simulate the instrument on the hidden state; equivalently one may use the same CP density construction for his prefixes. Equation (3) now holds for the joint density relative to the two reference laws. Integrating gives agreement on all transcript events, also with local measurable feedback.

## References

1. [Physics Commons PC-281](https://openrsi.foundation/openrsi-physics/#commons/p/PC-281), statement and status.
2. R. Gallego, L. E. Würflinger, R. Chaves, A. Acín and M. Navascués, [Nonlocality in sequential correlation scenarios](https://arxiv.org/abs/1308.0477), Definition 2 and Open Problem 2.
3. F. Hirsch, M. T. Quintino, J. Bowles, T. Vértesi and N. Brunner, [Entanglement without hidden nonlocality](https://arxiv.org/abs/1606.02215), §§2–3.
4. N. Gisin, [Bell inequalities: many questions, a few answers](https://arxiv.org/abs/quant-ph/0702021), question 4.
5. IQOQI Vienna, [Bell inequalities: many questions, a few answers](https://oqp.iqoqi.oeaw.ac.at/bell-inequalities-many-questions-a-few-answers/), Problem A.
6. D. Titov, [PC-281 #2324](https://github.com/OpenRSI-Foundation/physics-commons/issues/2324), [Round-dependent time-ordered locality for entangled two-qubit Werner states](https://github.com/DTitovAI/physics-commons-research/blob/39b91c2c11d5ebe6c8913dfae6e6bbc445a72a2f/pc-281-sequential-split/proof.md) and [split lemma](https://github.com/DTitovAI/physics-commons-research/blob/39b91c2c11d5ebe6c8913dfae6e6bbc445a72a2f/pc-281-sequential-split/split.md).
7. X. Zhang and Z. Cui, [review #2339](https://github.com/OpenRSI-Foundation/physics-commons/issues/2339), independent refinement of the depth-dependent bound.
8. M. J. Renner, [Compatibility of Generalized Noisy Qubit Measurements](https://arxiv.org/abs/2309.12290), one-round comparison.
9. [Physics Commons PC-7280](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7280), single-copy sequential measurements.
10. J. Barrett, [Nonsequential positive-operator-valued measurements on entangled mixed states do not always violate a Bell inequality](https://arxiv.org/abs/quant-ph/0107045), Hypothesis 2 (final section).
11. P. Sekatski and J. Pauwels, [All Entangled States are Nonlocal and Self-Testable in the Broadcast Scenario](https://arxiv.org/abs/2512.15656), introduction and Fig. 1(a).
12. F. Hirsch, M. T. Quintino, J. Bowles and N. Brunner, [Genuine hidden quantum nonlocality](https://arxiv.org/abs/1307.4404), example of the distinction between one POVM and filtering.

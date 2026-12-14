# An exact countable criterion at a prescribed covering radius

This supplement concerns [PC-90037, statement #727](https://github.com/OpenRSI-Foundation/physics-commons/issues/727). It gives a representation of the parameter set by a countable combination of finite real algebraic tests. Each test has a finite list of real variables, polynomial inequalities and Boolean operations. The two outer integer quantifiers remain. In particular this gives no terminating general decision procedure, elementary boundary law, or practical complexity bound. Sections 5 and 6 give quantitative error bars and a limiting construction of a particular ambiguous experiment. The [dense-momentum theorem](../stitch/theorem.md) and [finite-radius estimates](../research/proof.md) provide direct analytical tests in their respective regimes.

## 1. Statement

Use $x=k/(2\pi)$ on the unit flat torus, $\tau=t/T$ and $A=TH/\hbar$. The inputs to the algebraic tests are

$$
 w=\Omega T,\qquad \lambda=2\pi LT,\qquad
 d=\min(1,\Delta/T),\qquad R=\delta/(2\pi),\qquad
 \sigma=\sin(\gamma/2),\qquad \varepsilon .
$$

Write $D$ for Euclidean quotient distance on this torus. The stipulated bounds become $\|A\|\le w$, $\operatorname{Lip}_x A\le\lambda$ and $s_{\min}(I+U(x,1))\ge 2\sigma$. All matrix norms are operator norms. A common record at a sample exists exactly when $\|U_1-U_2\|\le 2\varepsilon$ by taking the midpoint. The inputs satisfy $w,\lambda,\varepsilon\ge0$, $0<d,\sigma\le1$, $R>0$.

Set $M=2\lceil 1/d\rceil-1$. For positive integers $n$ and integers $j\ge3$ define

$$
 N=j^2,\quad r=1/N,\quad C=w^2/N,\quad
 B=C+\lambda(j^{-1}+r)+6w/j,\quad
 \Xi=B+2\lambda r+w/N .
 \tag{1}
$$

Only use levels $j$ with $\Xi<\sigma^2/4$. These form an infinite tail, starting at an explicitly determined integer $J$. Let $F(n,j)$ denote the feasibility test in Sections 2 and 3. For a representation in the six normalized real inputs, split according to $\lceil1/d\rceil=h$ using $(h-1)d<1\le hd$. At each fixed $h,n,j$ the test uses real polynomial constraints with rational coefficients. Equivalently one can eliminate its finite list of real variables by real closed field quantifier elimination. This description assumes exact real comparisons. The change to normalized inputs itself uses $\pi$ and $\sin(\gamma/2)$.

**Theorem.** For the full measurable two-band model of #727, the precise identification set is

$$
 \boxed{\quad \forall n\ge1\quad \exists j\ge J\quad \neg F(n,j).\quad}
 \tag{2}
$$

For a fixed $n$, ambiguity using at most $n$ momentum sites is equivalent to feasibility for every $j\ge J$, or equivalently for arbitrarily large $j$. For any parameters in the complement of (2), Section 6 selects a net, schedule and two time-periodic Hermitian generators by a specified limit, with no relaxation of the input constraints. Determining that limit can require infinitely many tests. Section 8 gives a single finite certificate whenever the input noise lies strictly below the threshold. Section 9 characterizes attainment at the threshold by a geometric condition on the nearest sampled directions.

The order of quantifiers matters. Limit points of bounded-cardinality samples are still finite. Allowing cardinalities to diverge as the approximations improve could yield a continuum of sites at exact covering radius. Compactness alone gives no reduction of such a closed-ball cover to a finite subcover.

## 2. Finite variables and dynamics

Choose $q_1,\ldots,q_n$ in the closed unit square, identified modulo its sides, allowing repetitions. Require that their covering radius be at most $R$. This is a finite polynomial test. Use the $9n$ points $q_i+z$ for $z\in\{-1,0,1\}^2$ and their planar nearest-site cells clipped to the square. For each point, its cell is cut out by linear inequalities in the spatial coordinates, with polynomial coefficients in the sites. Test the squared distance to its site at every vertex of the cell against $R^2$. Enumerate intersections of nonparallel pairs of bounding lines including the square sides, keeping only intersections satisfying all the cell inequalities. This works also for degenerate nonempty cells and duplicate sites. A convex function on a bounded polytope attains its maximum at a vertex. The nine shifts realize all quotient distances needed for the square.

Choose $0=t_0\le \cdots\le t_M=1$ with $t_i-t_{i-1}\le d$. Repeated times are allowed. Any admissible schedule can be thinned to this form. Remove an interior sample whenever its adjacent intervals have sum at most $d$. For $m$ surviving intervals, the $\lfloor m/2\rfloor$ disjoint adjacent pairs each have sum greater than $d$, so $\lfloor m/2\rfloor<1/d$. Thus $m\le M$, and repeats pad the list. Removing samples preserves ambiguity. Conversely, removing repeats yields an admissible schedule.

Use the sites

$$
 Z=\{(a/N,b/N):0\le a,b<N,\ a,b\ \text{integers}\}\ \cup\ \{q_1,\ldots,q_n\}.
$$

Subdivide every schedule interval into $N$ equal steps, including zero steps for repeated times. For each of the two drives separately choose a Hermitian matrix $A_{z,h}=aI+v\cdot\boldsymbol{\sigma}$ at every site and step. Here $h$ labels a step and $\boldsymbol{\sigma}$ denotes the three Pauli matrices. Impose

$$
 |a|+|v|\le w,\qquad
 \|A_{z,h}-A_{z',h}\|\le\lambda D(z,z')
 \quad(z,z'\in Z).
 \tag{3}
$$

Keep all $N^2+n$ labels even for coincident coordinates, so the variable list has fixed dimension. The same absolute scalar plus Euclidean vector norm computes the norm of the difference. Quotient distances use minima over the nine shifts. Coincident sites automatically agree.

Represent a unitary as $U=cg$, where $|c|=1$ and a unit quaternion $g=(g_0,\mathbf g)$ represents $g_0 I-i\mathbf g\cdot\boldsymbol{\sigma}$. The quaternion product is the usual one with the positive cross product. Initialize $c=g=1$ and update by left multiplication at each site. For the step length $s$ use

$$
 c\longleftarrow \frac{1-(sa)^2/4-i sa}{1+(sa)^2/4}\,c,\qquad
 g\longleftarrow \frac{(1-|sv|^2/4,\ sv)}{1+|sv|^2/4}\,g .
 \tag{4}
$$

These rational Cayley factors are exactly unitary. Let $U^\circ=cg$ denote the computed matrix. Require

$$
\begin{aligned}
 s_{\min}(I+U^\circ(z,1))&\ge 2\sigma-C &&\text{for both drives at every site},\\
 \|U_1^\circ(q_i,t_b)-U_2^\circ(q_i,t_b)\|&\le2\varepsilon+2C &&\text{for every }i,b .
\end{aligned}
\tag{5}
$$

The singular-value inequalities are polynomial tests using positive semidefiniteness of the corresponding Gram matrix differences. All square roots used for vector norms can be represented by nonnegative auxiliary variables. The Cayley denominators are positive. The final condition of $F(n,j)$ is the unequal integer test below.

## 3. Recovering a signed integer with finite tests

### The endpoint sign

For the exact dynamics use $c=\exp(-i\int a)$ and let $g$ evolve from identity under $v\cdot\boldsymbol{\sigma}$. This works for bounded measurable time dependence and yields a continuous lift. A change of sign of both factors leaves $U$ fixed. The sign selected by the lifted endpoint is

$$
 p=\operatorname{sgn}(\operatorname{Re} c+g_0)\in\{1,-1\},\qquad
 \det(I+cg)=2c(\operatorname{Re} c+g_0).
 \tag{6}
$$

The gap and connectedness give one sign per drive. Regard $p$ also as a real unit quaternion. The distances from $c$ and $g$ to $p$ on the unit circle and three-sphere have sum less than $\pi$. Indeed their cosines are $p\operatorname{Re} c$ and $p g_0$, whose sum is positive. Contract both factors to $p$ along their short arcs. The product stays cut-free by (6) and ends at $I$.

Appending this product return gives the problem's winding. The cut-free set contracts in principal logarithm coordinates, so the return is homotopic to the principal one with fixed endpoints. Delaying the principal return until the physical evolution ends is a reparametrization homotopy of the two time arguments in $U(t)e^{itK}$.

Append two more slabs, moving $g$ from $p$ to the pure quaternion $\mathbf i=(0,1,0,0)$ and then to $1$ along fixed short arcs. Simultaneously return $c$ from $p$ to $1$ on any fixed circle path. Their product on these slabs is a momentum-independent loop at identity. Its winding is zero and both factors are now closed. A scalar factor on a closed map contributes nothing to the three-form by the trace of a commutator. For $g$ with the sphere oriented as the boundary of the unit ball in $(g_0,g_1,g_2,g_3)$, the normalized three-form at $1$ is $-dg_1\,dg_2\,dg_3/(2\pi^2)$ by the Pauli product. Left translations preserve the volume form. Consequently

$$
 W=-\deg(g_{\rm closed}).
 \tag{7}
$$

Smooth approximation extends the identity to the continuous loops here. This keeps the temporal scalar sector even when the two drives have different signs $p$.

### Polynomial degree count

For each drive of (4), require a common nonzero sign (6) at its terminal sites. Use only the square mesh for the degree. Give every time step its own slab of unit index width including repeated times. Add the three return slabs whose successive top layers are constant $p,\mathbf i,1$. Identify final and initial layers. On every mesh cube triangulate by the six coordinate orders, using the tetrahedra obtained by incrementing one coordinate at a time from the bottom corner to the opposite corner. Periodic faces match. Use the domain orientation $(x_1,x_2,\text{slab time})$ in unwrapped cube coordinates.

On each tetrahedron take the affine interpolation of the vertex quaternions in $\mathbb R^4$ and normalize. Require that their convex hull miss zero, a finite linear feasibility check on four barycentric coordinates, or equivalently strict separation by a linear functional. Write $V=[v_0,v_1,v_2,v_3]$ for the vertex columns in traversal order. Pick a ray $y=(1,u,u^2,u^3)$ outside the linear spans of the vertex triples of all triangular faces. With $f$ faces, some integer $1\le u\le3f+1$ works. Each span lies in a proper hyperplane, whose equation on this curve is a nonzero polynomial of degree at most three. Ranks of the augmented matrices test this condition even on degenerate faces.

Ignore singular $V$. Its span is generated by at most three vertex columns, so its tetrahedron misses the chosen ray. For each invertible $V$ count a contribution exactly when every entry of $V^{-1}y$ is strictly positive. Add

$$
 \operatorname{sgn}(\text{coordinate permutation})\,\operatorname{sgn}(\det V).
$$

Indeed the barycentric vector is $V^{-1}y$ divided by its sum, giving one interior preimage of $y/|y|$. The determinant of the affine value followed by the three affine edge derivatives is $\det V$ in reference simplex coordinates. Normalization preserves its sign after tangential projection. This proves the degree rule by counting oriented preimages. The rank, determinant and sign operations are finite polynomial cases. Finally require different counts for the two drives. This completes $F(n,j)$.

## 4. Every actual ambiguity passes all levels

Thin the schedule as in Section 2 and repeat sites as necessary. At each site take the mean generator on each positive step and zero on zero steps. Means satisfy (3) by convexity. For a step of duration $s$ let $\bar A$ be this mean. If $P$ starts at identity on this step, then the integral equation and $\|P(u)-I\|\le wu$ give

$$
 \|P(s)-(I-is\bar A)\|\le w^2s^2/2 .
$$

Each individual Cayley factor differs from its first-order approximation by at most half the square of its input norm, and from identity by at most its input norm. Expanding the product as identity, two increments and their product bounds its difference from $I-is\bar A$ by $s^2(|a|+|v|)^2/2$. Telescoping products of unitaries and using $\sum s^2\le 1/N$ gives error at most $C$ at every step boundary. This holds for $U$, for the scalar alone and for the quaternion alone, using the corresponding generators. Quaternion Euclidean distance equals the matrix operator distance in this representation. No temporal continuity estimate for the generator is needed. This proves (5).

We record the comparison for the integer test in a form that also works for the converse. Suppose exact paths have speed at most $w$, spatial generator bound $\lambda$, endpoint $s_{\min}(I+U)\ge\sigma$ and errors at the nodes at most $B$ in each of $c,g$. Then $|\operatorname{Re} c+g_0|\ge\sigma^2/2$ at the true endpoints by (6). Since $2B<\sigma^2/2$, the computed sign is correct. The exact terminal quaternion lies at angle at most $\pi-2\arcsin(\sigma/2)$ from $p$. To see this, write the distance angles of $c,g$ to $p$ as $a_0,b_0$. Their sum is less than $\pi$ and is the largest absolute principal eigenangle of $cg$. The singular-value bound then gives $a_0+b_0\le\pi-2\arcsin(\sigma/2)$.

On a physical slab, compare the unnormalized affine value with the exact quaternion at the same space and linearly rescaled time. The true quaternion is $\lambda$-Lipschitz in $x$ by the interaction picture and $w$-Lipschitz in time. Vertex distances within a spatial square are at most $2r$, and the time step is at most $1/N$. The comparison error is at most $\Xi$. This holds even on zero-duration steps. On the first return slab compare with the chord $(1-u)g(x,1)+up$ for vertical fraction $u$. Its norm is at least $\sigma/2$ by the preceding angle bound and its normalization traverses the short arc. The tetrahedral top weights sum to $u$, so the comparison error is at most $B+2\lambda r$. On the two fixed return slabs the chords agree exactly and never vanish.

These comparisons show that all affine tetrahedra miss zero and that straight interpolation to the reference values followed by normalization gives a homotopy. The true degree is therefore counted by Section 3. Applying this with error $C\le B$ to the means of any ambiguous drives proves necessity, including at the endpoints of every inequality.

## 5. Turning a feasible level into physical drives

A finite spatial assignment in (3) need not have an immediate extension preserving the matrix Lipschitz bound. The following construction gives an explicit approximation with both physical resource bounds exact.

For each step extend its assignment by the value at a nearest site, breaking ties by the first label, to obtain a periodic field $P$. The mesh fill distance is at most $r$. Thus

$$
 \|P\|_\infty\le w,\qquad
 \|P(x)-P(y)\|\le \lambda(D(x,y)+2r).
$$

On the periodic lift convolve with the radial probability density
$$
 \rho_\eta(u)=\eta^{-2}\rho(u/\eta),\qquad
 \rho(u)=\tfrac3\pi (1-|u|^2)_+^2,\qquad \eta=j^{-1}.
$$
Write $Q=\rho_\eta*P$. For every unit vector $e$ and $u_\perp=u-(u\cdot e)e$, the integral of $\partial_e\rho_\eta(u)P(x-u_\perp)$ vanishes by oddness along each line. Subtract it in the convolution derivative. The remaining matrix difference is at most $\lambda(|u\cdot e|+2r)$. Radial decrease and integration by parts give
$$
 \int |\partial_e\rho_\eta|\,|u\cdot e|\,du=1,\qquad
 \int |\partial_e\rho_\eta|\,du=\frac{32}{5\pi\eta}<\frac3\eta .
$$
For the second identity, each line contributes twice its central density. Hence $\operatorname{Lip} Q\le\lambda(1+6r/\eta)$. Put
$$
 \widehat A=Q/(1+6/j).
$$
It is Hermitian, has norm at most $w$, and has spatial Lipschitz constant at most $\lambda$. At any original site the error from its assigned value is at most $\lambda(\eta+r)+6w/j$, since all points averaged there have nearest sites within $\eta+r$. Use these controls on their respective steps, omitting repeats and extending periodically.

At the sites the interaction picture bounds the additional propagator error by the integrated generator error. Each scalar and vector part separately obeys the same estimate, by the norm formula in (3). Section 4 applied to the piecewise constant assigned controls gives total error at most $B$ for $U,c,g$ at the step boundaries. Moving the terminal matrix to an arbitrary momentum costs at most $\lambda r$ more. Thus the repaired experiment has
$$
\begin{aligned}
 \inf_x s_{\min}(I+\widehat U(x,1))&\ge 2\sigma-C-B-\lambda r,\\
 \max_{i,b}\tfrac12\|\widehat U_1(q_i,t_b)-\widehat U_2(q_i,t_b)\|
 &\le\varepsilon+C+B .
\end{aligned}
\tag{8}
$$

The first right side exceeds $\sigma$ since $C+B+\lambda r\le 2\Xi<\sigma^2/2$. The comparison of Section 4 proves that the repaired drives have exactly the counted windings. In particular they are different. The sites and times in (8) are the original finite variables, without changes of radius or time resolution.

**A sufficient finite ambiguity test.** If the right sides in (5) are replaced respectively by $2\sigma+B+\lambda r$ and $2\varepsilon-2B$, a feasible assignment gives an admissible counterexample directly by the same construction. A negative upper bound on a norm is infeasible. Whenever an actual finite witness has strictly larger endpoint margin and strictly smaller maximum measurement error than required, its means pass this stronger test at all sufficiently fine levels with its site count. The limiting argument below also handles exact saturation, including $\varepsilon=0$ and $\gamma=\pi$.

## 6. Constructing a witness on the complement, including equality

Suppose $F(n,j)$ holds along an unbounded sequence of levels for one fixed $n$. Select assignments and use the physical controls of Section 5. For each of the two repaired controls form its Hermitian primitive
$$
 P_j(x,t)=\int_0^t\widehat A_j(x,s)\,ds .
$$
Here $t\in[0,1]$ is normalized time. Both primitives are uniformly bounded, $w$-Lipschitz in time and $\lambda$-Lipschitz in space. Extract a common uniformly convergent subsequence by compactness, with site coordinates and schedule times converging as well. Write $P$ for either limiting primitive. It starts at zero and satisfies, for $t\ge u$,
$$
\begin{aligned}
 \|P(x,t)-P(x,u)\|&\le w(t-u),\\
 \|P(x,t)-P(x,u)-P(y,t)+P(y,u)\|
     &\le\lambda D(x,y)(t-u).
\end{aligned}
$$

Take the time derivative on a countable dense set of rational momenta. On a common full-measure set of times all these derivatives exist. The difference quotients there are uniformly $\lambda$-Lipschitz in space, so convergence on the dense set implies uniform convergence on the torus. This defines the derivative $A(x,t)$ at every momentum at those times, with norm at most $w$ and Lipschitz bound $\lambda$. Set it to zero at the remaining times. It is jointly measurable by taking limits along a fixed sequence of time increments on that measurable full-measure set. Absolute continuity gives $P(x,t)=\int_0^t A(x,s)\,ds$ for every $x$.

The associated propagators converge uniformly. In fact for the propagator $U$ of $A$ and $U_j$ of $\widehat A_j$,
$$
 \|U_j-U\|_\infty\le(1+2w)\|P_j-P\|_\infty.
$$
Differentiate $U_j^\dagger U$ and integrate by parts in $U_j^\dagger(P_j-P)'U$. The boundary term has norm at most $\|P_j-P\|_\infty$ and the two differentiated unitary factors each cost at most $w$.

The limiting sites cover at radius $R$ since the minimum distance to a finite list is continuous in the sites. Delete duplicate sites and times. The schedule still has maximum gap at most $d$. Equation (8) and uniform convergence give the exact endpoint gap and every required record inequality, including equality. At each surviving observed pair take the arithmetic midpoint of the two limiting propagators. The principal logarithm is continuous with the uniform endpoint gap, so the periodized maps also converge uniformly. Uniformly close unitary loops are homotopic using the short relative logarithm. The two limiting windings are therefore different, as they are for every sufficiently late repaired pair.

**A deterministic choice.** To specify a particular witness from just the parameters outside (2), take the least $n$ satisfying $F(n,j)$ for every $j\ge J$. At every such level take the lexicographically least list of sites, then times, then real coefficients $(a,v_1,v_2,v_3)$ in drive, site and step order. Use lexicographic grid order followed by the labeled sites. This minimum exists. Constraints (3)–(5) and coverage are closed on a compact box. At all such assignments, even before requiring different windings, the repair and comparison prove nonvanishing and sign separation. Hence the counts are locally constant there by continuity of the interpolants, and imposing their inequality leaves a compact set.

Take the compact nonempty cluster set of the resulting tuples of sites, times and repaired primitives, with uniform topology on the primitives. Minimize the site and time coordinates successively on it. Then successively minimize the real Pauli coefficients of the two primitives at all rational space-time points, ordered by increasing common denominator and then lexicographically, skipping duplicates. Each minimization retains a nonempty compact subset. The nested intersection contains exactly one tuple because continuous primitives are determined on that dense set. Apply the derivative construction above to these two selected primitives. In the original units take
$$
 H_a(k,t)=(\hbar/T) A_a\big(k/(2\pi),t/T\big),\qquad 0\le t<T ,
$$
extended periodically. Multiply the selected sites by $2\pi$ and times by $T$. This is a selection by limits of finite data. It need not be computable in finite time. The construction proves sufficiency of the complement and finishes (2).

## 7. A noise threshold with a precise equality rule

Fix the other parameters. At level $j\ge J$ let $e_{n,j}$ be the least $\varepsilon\in[0,1]$ making $F(n,j)$ feasible, and $+\infty$ when impossible. Compactness in Section 6 also applies with this extra bounded variable. Then
$$
 E_n=\lim_{j\to\infty}e_{n,j}
$$
exists and equals the minimum physical noise for ambiguity with at most $n$ sites, with $+\infty$ for an empty class. Indeed any actual pair supplies an upper bound at every level. A finite liminf gives a sequence of repaired pairs to which Section 6 applies with varying noise converging to that liminf. It therefore supplies an actual pair attaining the liminf. If the liminf is infinite, the class is empty. Larger input errors than one offer no additional pairs because unitary distances never exceed two.

The sequence $E_n$ is nonincreasing by repetition of sites. Write $E=\inf_n E_n$. Below $E$ there is identification, above $E$ there is ambiguity, and at finite $E$ there is ambiguity exactly when some $E_n=E$. This last point uses the finite-net requirement. No attainment assertion across unbounded cardinalities is needed for (2).

## 8. How many sites suffice away from equality?

For a pair of physical propagators with distinct windings and a padded schedule of Section 2, put
$$
 f(q)=\max_{0\le b\le M}\tfrac12\|U_1(q,t_b)-U_2(q,t_b)\|,
 \qquad
 b_R(f)=\max_x\min_{D(x,q)\le R} f(q).
$$
The interaction picture makes $f$ $\lambda$-Lipschitz. The inner minimum is a continuous function of $x$ because the balls are translates on the flat torus. The functional $b_R$ is 1-Lipschitz in $f$ for the uniform norm. Section 6 proves compactness of the propagator pairs also without any samples, by extracting primitives and using gap stability of the integer. Padded schedules are compact and the map to $f$ is continuous. Thus
$$
 E(R)=\min_{\text{such pairs and schedules}} b_R(f),
 \qquad
 E(R)\le E_{m^2}(R)\le E(R)+\lambda/m\quad(1/m\le R).
 \tag{9}
$$
Here $E(R)$ is the infimum over finite site counts from Section 7. The empty physical class gives $+\infty$ throughout.

To prove (9), a finite covering net always has maximum error at least $b_R(f)$. Conversely use the $m^2$ vertices of a square mesh. At each vertex choose a minimizer $q$ of $f$ within distance $R$. Move $q$ toward the vertex on a shortest path by the lesser of $1/m$ and its distance. The new distance is at most $R-1/m$, so the shifted sites cover the entire torus at radius $R$. Their error is at most $b_R(f)+\lambda/m$. Letting $m$ increase proves the claims. In particular any $\varepsilon>E(R)$ with $E(R)<\infty$ admits an explicit site-count bound by choosing $m$ with $1/m\le R$ and $\lambda/m\le\varepsilon-E(R)$. Shifting a minimizer within a ball in the same way when its radius decreases proves that the finite function $E(R)$ is nonincreasing and $\lambda$-Lipschitz in $R$.

**A single finite certificate for strict identification.** Let $G(j,\varepsilon)$ denote $F(N^2,j)$ with its noise input increased to $\varepsilon+\lambda r$, for $j\ge J$ with $r\le R$. Then
$$
 \boxed{\quad \varepsilon<E(R)\quad\Longleftrightarrow\quad
 \exists j\ge J\ \text{with}\ r\le R\ \text{and}\ \neg G(j,\varepsilon).\quad}
 \tag{10}
$$
In one direction, if $E(R)\le\varepsilon$, (9) gives a true finite pair for the enlarged noise at each level, and Section 4 applies. For the other direction suppose $G$ is feasible along any unbounded sequence. Repair as in Section 5. Extract convergent primitives and schedules as in Section 6, without extracting the growing site lists. The limiting pair has the input gap and different windings. The corresponding sample error functions $f_j$ of the repaired experiments converge uniformly to the limiting $f$ by uniform convergence and the common time speed bound. Their nets give $b_R(f_j)\le\varepsilon+\lambda r+C+B$ by (8), so $b_R(f)\le\varepsilon$. This proves (10). In fact every sufficiently fine level rejects when the inequality on the left is strict. One finite rejection establishes universal identification over arbitrarily large finite nets.

## 9. Geometric criterion at the threshold

Suppose $E(R)$ is finite. For any minimizing pair and schedule in (9), put $S=\{q:f(q)\le E(R)\}$. It is compact, and every $x$ is within distance $R$ of $S$. At a point $x$ with $D(x,S)=R$ take all shortest displacements from $x$ to $S$, including every periodic tie,
$$
 \mathcal V_x=\{v\in\mathbb R^2: |v|=R,\ x+v\bmod\mathbb Z^2\in S\}.
$$

**Equality rule.** Ambiguity at $\varepsilon=E(R)$ occurs exactly when at least one such minimizer satisfies
$$
 0\in\operatorname{int}_{\mathbb R^2}\operatorname{conv}\mathcal V_x
 \quad\text{for every }x\text{ with }D(x,S)=R .
 \tag{11}
$$
The rule is vacuous for a minimizer with no points at distance exactly $R$.

Indeed, a finite witness at this error minimizes (9) and has its sites in $S$. At a point with $D(x,S)=R$, suppose a unit direction $e$ has $e\cdot v\le0$ for all shortest displacements to the finite net. Moving from $x$ to $x+te$ for small $t>0$ increases every such squared distance to at least $R^2+t^2$. The other periodic copies stay farther than $R$ for sufficiently small $t$ by local finiteness. This contradicts coverage. Separation of a compact convex set from a point or a supporting line at the point now gives (11).

Conversely, at such an $x$ condition (11) gives finitely many $v_i\in\mathcal V_x$ and $c>0$ with $\max_i e\cdot v_i\ge c$ for every unit $e$, by compactness of the unit circle. Their sites cover a neighborhood of $x$ since
$$
 \min_i|te-v_i|^2\le R^2-2ct+t^2\qquad (0\le t\le 2c).
$$
At points closer than $R$ to $S$, one site already covers a neighborhood. Compactness of the torus gives a finite subcover by these neighborhoods and hence a finite net in $S$. This proves the equivalence. In particular, if $E(R')=E(R)<\infty$ for some $0<R'<R$, a minimizer for $R'$ works at $R$ with strictly smaller distances, so equality admits ambiguity.

The distinction is visible in a purely geometric example on the unit torus. The entire horizontal circle $S=\{(u,0)\}$ covers at radius $1/2$. Every point $(u,1/2)$ has only one nearest site on $S$, at $(u,0)$, with the two opposite vertical displacement vectors. Condition (11) fails, and any finite selection misses some of those points. This example illustrates the closed-ball issue alone. It leaves open whether every physical minimum in (9) admits a minimizer satisfying (11).

## 10. Scope of the executable check

The accompanying [check.py](check.py) exercises the Cayley update, terminal sign and tetrahedral integer on a small example with exact integer arithmetic. The spatial texture has a central south pole, an equatorial ring of eight points and a constant north pole elsewhere. On the ring the four axial directions alternate with the four directions $(\pm 3/5,\pm 4/5,0)$. Active steps have scalar input $sa=2$ and spin input $sv=2n$. Each gives the factors $-i$ and $(0,n)$, so after two steps the product is $I$ with $p=-1$, and after four it is $I$ with $p=1$. The computed windings are $0,1,-1,2$ for the idle path, two pulses, the reflected two-pulse path and four pulses. The script also checks the time error for controls switching between two Pauli matrices within each cell.

This small mesh is a test of the integer calculation. The conservative condition $\Xi<\sigma^2/4$ can demand much larger meshes for the universal estimates. For instance $w=2\pi,\lambda=2\pi^2,\sigma=1$ first satisfies it at $j=232$, already $N=53{,}824$ per spatial side. The script evaluates this bound and does not search the full real feasibility problem.

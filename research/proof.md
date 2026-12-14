# Quadratic momentum loss in noisy Floquet winding recovery

Research result for [PC-90037, statement #727](https://github.com/OpenRSI-Foundation/physics-commons/issues/727), 15 December 2026. This is a partial solution for the unrestricted two-band model. It gives a finite-sampling guarantee, explicit counterexamples with noncommuting Hamiltonians, and the sharp leading response to finite momentum resolution. Sections 8 and 9 extend that asymptotic result through both resource thresholds whenever the endpoint gap alone sets the dense-momentum noise threshold. The general finite-radius transition is still open in this note.

## 1. Results

On the flat torus of periods $2\pi$ let $h=H/\hbar$ be a bounded, jointly measurable, time-periodic two-by-two Hermitian generator with $\|h\|_{\rm op}\le\Omega$ and $\operatorname{Lip}_k(h)\le L$ almost everywhere in time. From $I$ it generates $i\dot U=hU$. Impose angular distance at least $\gamma\in(0,\pi]$ from $-1$ on every eigenvalue of $U(k,T)$. Write $K=i\log_{-1}(U(k,T))/T$. Use the winding of $V=Ue^{itK}$ with orientation $(k_1,k_2,t)$ and normalization $(24\pi^2)^{-1}\int\operatorname{tr}(V^{-1}dV)^3$, extended by homotopy to continuous maps.

A common record on a finite covering $\delta$-net and a schedule containing $0,T$ with maximum step $\Delta$ is equivalent to $\|U_1-U_2\|_{\rm op}\le 2\varepsilon$ at all observations. Necessity follows by the triangle inequality and sufficiency by taking arithmetic midpoints. Set

$$
 A=LT,\quad B=\Omega T,\quad D=\min(\Delta,T),\quad d=\Omega D,\quad
 a=A\delta,\quad S=\sin\gamma,\quad C=\cos\gamma .
$$

**Theorem 1 (finite sampling).** For every such net, schedule and pair of drives a common record forces equal windings if

$$
 d<\pi,\qquad a<\pi/2,\qquad
 \boxed{\varepsilon^2+\sin^2 a<\cos^2(d/2)}
 \tag{1}
$$

and in addition, when $0<\gamma<\pi/2$,

$$
 \boxed{ a<\pi S/2,\qquad \varepsilon<S\cos(a/S). }
 \tag{2}
$$

The two tests come from distinct obstructions. The first protects the time interpolation by the geometry of chords on the three-sphere. The second protects the endpoint by the intrinsic distance around the forbidden spectral cap. Neither test assumes the measured matrices to be unitary.

**Theorem 2 (noncommuting ambiguity).** Suppose $0<\gamma<\pi/2$, $B\ge\pi+\gamma$, $A>\gamma$. Let $N=\lceil T/\Delta\rceil$ and

$$
 F(x)=\frac{\arccos x}{\sqrt{1-x^2}},\qquad F(1)=1.
$$

Choose $0<f_0\le1/2$ and put

$$
 M=M(f_0),\qquad
 M(f)=S\sqrt{1+\left(F(C^2+S^2\cos f)^2-1\right)
               \frac{C^2\sin^2(f/2)}{1-S^2\sin^2(f/2)}},
 \qquad r_0=M f_0/A .
$$

The following finite conditions suffice for ambiguity at every $\varepsilon\ge S\cos f_0$, including equality.

$$
\begin{aligned}
 r_0&\le\delta,\\
 2M f_0+20\gamma S f_0+\gamma(\pi-f_0)&\le\pi A,\\
 \sin(\gamma(1-1/N))+\gamma f_0 &\le S\cos f_0.
\end{aligned}
\tag{3}
$$

The proof gives a particular net, a schedule and drives of windings $0$ and $1$. Their gap is exactly $\gamma$. Near the center of the hidden texture the Hamiltonian has a transverse component rotating in time.

**Corollary 3 (sharp quadratic and quartic terms).** Fix $0<\gamma<\pi/2$, $B\ge\pi+\gamma$, $A>\gamma$ and $d<\pi-2\gamma$. Let $E(\delta)$ be the infimum of $\varepsilon$ allowing ambiguity over all permitted pairs and finite samplings. For all sufficiently small positive $\delta$, let $f$ solve $a=f M(f)$ on the branch near zero. Then

$$
 S\cos(a/S)\le E(\delta)\le S\cos f,
 \qquad
 \boxed{ E(\delta)=S-\frac{(LT\delta)^2}{2S}
                  +\frac{(LT\delta)^4}{24S^3}+O(\delta^6). }
 \tag{4}
$$

Both $\Delta$ and the limiting noise are positive. There is no ordering assumption between $L$ and $\Omega$. To prove the corollary, (1) holds uniformly for $\varepsilon\le S$ and small $\delta$ by the strict timing hypothesis. The final two inequalities of (3) have strict slack at $f_0=0$ and $r_0=\delta$ by the choice of $f$. Since $F(1)=1$ and $F$ has a bounded derivative near one, the product inside the square root gives $M(f)=S(1+O(f^4))$. Consequently $f=a/S+O(a^5)$ and $S\cos f=S\cos(a/S)+O(a^6)$. This proves (4), without needing to assume that the infimum is attained. Section 8 extends the same conclusion to the remaining cases where the endpoint gap gives the strictly smallest noise threshold in the dense momentum limit.

For the proposer's static family the corresponding threshold is $S\cos(a/\gamma)$ near $a=0$. The ratio of the two quadratic losses is $\gamma^2/\sin^2\gamma>1$. The upper bound in (4) is strictly below that static threshold for every sufficiently small positive $\delta$.

## 2. Separating the scalar phase

Write $h=bI+v\cdot\sigma$, $\phi(t)=\int_0^t b(s)\,ds$ and $U=e^{-i\phi}g$. Identify $SU(2)$ with unit quaternions $g=x_0 I-i\,x\cdot\sigma$, a round $S^3$. Write $\rho$ for round distance. The norm of a Hermitian generator is $|b|+|v|$. Thus $(\phi,g)$ has speed at most $\Omega$ in the metric $|\Delta\phi|+\rho(g,g')$. Its spatial Lipschitz bound in this metric at time $t$ is $Lt$. Indeed, the interaction picture for $g(k')^{-1}g(k)$ gives a generator of norm $|v(k)-v(k')|$, while the scalar difference is bounded by the integral of $|b(k)-b(k')|$. This uses only absolute continuity and the stated almost-everywhere bounds.

The map $(\phi,g)\mapsto e^{-i\phi}g$ is unchanged by $(\phi,g)\mapsto(\phi+n\pi,(-1)^n g)$. Two lifts of the same matrix have distance at least $2\pi$ if distinct. The maximum absolute principal relative eigenangle of two unitaries is the minimum lifted distance over these shifts. To see this, lift the shortest principal exponential joining the matrices, whose length equals that angle. Conversely every joining path has length at least that angle by applying it to an eigenvector of the relative unitary and using the real unit sphere. The lifted metric uses precisely the same length, by the generator norm formula.

Put $\beta=2\arcsin\varepsilon$ under (1), so $\beta+d<\pi$. At a sampled momentum the relative lift at each sampled time lies within $\beta$ of exactly one of the centers $(n\pi,(-1)^n I)$. Its speed is at most $2\Omega$. Successive centers cannot differ because $2\beta+2d<2\pi$, and the first center is $(0,I)$. In particular
$$
 \rho(g_1(q,t_j),g_2(q,t_j))\le\beta .
 \tag{5}
$$
This avoids assuming that measured unitaries have a known determinant lift.

For each drive its endpoint lift lies in a ball of radius $\pi-\gamma$ about one center by the gap. These disjoint balls select one fixed integer per drive by continuity on the connected torus. The integers agree by (5) with the scalar distance included, since $\beta<2\gamma$ follows from (2) when $\gamma<\pi/2$ and from (1) otherwise. Write their common center as $(m\pi,p)$.

The winding is unchanged by continuously deforming lifted paths with fixed initial point and terminal values in the *open* ball of radius $\pi$ about $(m\pi,p)$. Principal periodization remains continuous throughout. In particular we may first deform both scalar functions linearly to $m\pi t/T$ while leaving $g$ fixed. The remaining endpoint constraint for a homotopy is just $g(T)\ne-p$.

## 3. Protecting all time strips

For $0\le s\le1$ let
$$
 X_j(k)=(1-s)g_1(k,t_j)+s g_2(k,t_j)
$$
in $\mathbb R^4$. At every measured momentum, (5) gives $|X_j(q)|\ge\cos(\beta/2)=\sqrt{1-\varepsilon^2}$. Choose any $k$ and a nearest sampled $q$. Each constituent unit vector at $q$ is within angle $a<\pi/2$ of its counterpart at $k$. For unit vectors $x,y$ this angle bound implies $|y-\cos(a)x|\le\sin a$. Convexity yields
$$
 |X_j(q)-\cos(a)X_j(k)|\le\sin a .
 \tag{6}
$$
By (1) the norm at $q$ exceeds $\sin a$, so $X_j(k)\ne0$. Let $u_j(k)=X_j(k)/|X_j(k)|$. The projection of $X_j(q)$ onto $u_j(k)$ is positive, since a nonpositive projection would violate (6). Its perpendicular component has norm at most $\sin a$. Thus
$$
 X_j(q)\cdot u_j(k)\ \ge\ \sqrt{1-\varepsilon^2-\sin^2 a}.
$$
If $u_j(k)$ and $u_{j+1}(k)$ were antipodal, projecting the difference of the two measured chords onto $u_j(k)$ would give
$$
 2\sqrt{1-\varepsilon^2-\sin^2 a}
 \le |X_j(q)-X_{j+1}(q)|\le2\sin(d/2),
$$
contradicting (1). The upper bound follows from the individual speed limits and convexity.

Consequently $u_j(k)$ varies continuously in $s,k$ and successive $u_j$ can be joined by unique short spherical arcs. At $s=0,1$ these piecewise geodesic interpolants are homotopic to the actual paths relative to their sampled values. On each interval the actual path and its interpolation avoid the antipode of their common left endpoint by $d<\pi$. Apply the spherical logarithm based there, interpolate linearly in the open radius-$\pi$ tangent ball and exponentiate. To complete the identification proof it remains to exclude $u_j(k)=-p$ at the final sample $t_j=T$.

## 4. The endpoint obstacle

The two final quaternions $g_1(k,T),g_2(k,T)$ belong to
$$
 E=\{x\in S^3:\rho(x,o)\ge\gamma\},\qquad o=-p.
$$
The normalized convex interpolation follows their short arc. For $\gamma\ge\pi/2$ both lie in the closed hemisphere centered at $p$ and this arc misses $o$. Take $0<\gamma<\pi/2$ for the rest of the proof and write $\rho_E$ for length distance in $E$.

**Lemma.** If the unique short arc from $x$ to $y$ in $E$'s ambient sphere goes through $o$, then $\rho_E(x,y)\ge\pi S$. If instead $\rho(x,y)\le 2\arcsin e$ with $e<S$, then
$$
 \rho_E(x,y)\le 2S\arcsin(e/S).
 \tag{7}
$$

For the first assertion suppose a curve of length less than $\pi S$ existed. Take a minimizing curve by compactness, parametrized by arclength. Any interior piece is geodesic. The minimizer must touch the boundary because otherwise it is the short great-circle arc of length less than $\pi$, which passes through $o$.

Every interior geodesic piece incident with the boundary at an interior time is tangent there. Here are details of the local argument. In smooth coordinates flattening the boundary, with metric Euclidean at the point of contact, the allowed region is a half-space. Points at parameter offsets $\pm h$ from contact are within Euclidean distance $h+O(h^2)$ of the origin, and their straight segment stays in the chart's half-space. Minimality requires their Euclidean separation to be at least $2h-O(h^2)$. After rescaling by $1/h$, all limiting displacement pairs are opposite unit vectors in that half-space. They must be tangent, proving the assertion for either adjacent geodesic.

If contact occurs at an interior time, every component of the interior part has at least one such contact endpoint. At arclength $s$ from a tangent contact its point $z(s)$ satisfies $\langle z(s),o\rangle=C\cos s$, so throughout the path
$\gamma\le r=\rho(z,o)\le\pi-\gamma$. If the only contacts are at the ends, the whole path is a short geodesic by continuity, already excluded. In polar coordinates $(r,n)$ about $o$, the metric is $dr^2+\sin^2r\,dn^2$. The endpoint directions on $S^2$ are opposite because their short arc visits $o$. Their connecting angular path has length at least $\pi$, contradicting total length less than $\pi S$.

For (7), the smaller cap $r<\gamma$ is geodesically convex. Replace the portion of the short arc in the cap, of length $b$, by the shorter boundary arc. Its length is $F_*(b)=2S\arcsin(\sin(b/2)/S)$ by comparing the common Euclidean chord. On $0\le b<2\gamma$, $F_*'(b)=\cos(b/2)/\sqrt{1-\sin^2(b/2)/S^2}\ge1$, so $F_*(b)-b$ is increasing. The resulting length is bounded by $F_*(2\arcsin e)$, including when there was no cap intersection.

If the final interpolation hits $o$ at $k$, the first part of the lemma applies there. Along a shortest momentum segment from $k$ to $q$ each endpoint map moves by length at most $a$ inside $E$. Combining (5) and (7) gives
$$
 \pi S\le \rho_E(g_1(k,T),g_2(k,T))
 \le 2a+2S\arcsin(\varepsilon/S),
$$
contradicting (2). The homotopy from Section 3 therefore preserves the open endpoint gap. This proves Theorem 1.

## 5. A rotating control near a momentum defect

We prove Theorem 2. Use dimensionless time $\tau=t/T$. For imaginary quaternion vectors use the norm and cross product of $\mathbb R^3$, with $z$ the north pole. Let $x_\theta$ be the equatorial unit vector of azimuth $\theta$. Use polar momentum coordinates $(r,\theta)$ in the disk of radius $\pi$ centered at the origin.

For the two signs $s=+1,-1$, choose
$$
 n_s=\sin f\,x_\theta+s\cos f\,z,\quad
 Q_s=C+S n_s,\qquad
 b_s=\log(\exp(-s\eta z)Q_s),
$$
where $0\le\eta\le\gamma$ and $0\le f\le\pi/2$. Only the range $f\le f_0$ uses $\eta\ne0$. All logarithms here are short spherical logarithms based at $1$. Set
$$
 U_s(\tau)=e^{-i\pi\tau} g_s(\tau),\qquad
 g_s(\tau)=\exp(s\tau\eta z)\exp(\tau b_s).
 \tag{8}
$$
This has terminal value $-Q_s$, with spectral margin $\gamma$. Its dimensionless generator is
$$
 Th_s=\pi I + w_s\cdot\sigma,\qquad
 w_s=s\eta z + \mathrm{Ad}_{\exp(s\tau\eta z)} b_s.
 \tag{9}
$$
Equations (8)–(9) first define an auxiliary control with a scalar phase. For the physical control, take $x$ to be the fixed unit vector on the first coordinate axis of spin space. Replace the scalar phase by a common spin rotation,
$$
 \widehat U_s(\tau)=\exp(\pi\tau x)g_s(\tau),\qquad
 T\widehat h_s=\big(\pi x+\mathrm{Ad}_{\exp(\pi\tau x)}w_s\big)\cdot\sigma .
 \tag{12}
$$
Use this generator on $0\le\tau<1$ and repeat periodically. Jumps at the period boundary are allowed. At $\eta=0$ we have $w_s=\gamma n_s$. At $f=0$ we have $w_s=s\gamma z$ for all $\eta$. The replacement is left multiplication by the same momentum-independent unitary loop for both signs. It preserves all errors, terminal matrices and spatial generator Lipschitz bounds.

Let $\mu$ and $v$ be the real and imaginary parts of $\exp(-s\eta z)Q_s$. In the rotating region,
$$
 \mu=C\cos\eta+S\cos f\,\sin\eta,\qquad b_s=F(\mu)v .
$$
For $f\le f_0$ we have $\mu\ge C$ by concavity in $\eta$ and $\cos f\ge1/2\ge C/(1+C)$ at the second endpoint. The differential norm of the logarithm at radius $R=\arccos\mu$ is $R/\sin R=F(\mu)$, by the spherical polar metric. Hence
$$
 |\partial_f w_s|\le S F(\mu)\le\gamma,\qquad
 |\partial_\theta w_s|=S\sin f\,F(\mu)\le\gamma f.
 \tag{10}
$$
At fixed $\eta$ these two derivatives are orthogonal. The horizontal component of $w_s$ is $S\sin f\,F(\mu)$ times the equatorial vector of azimuth $\theta+s(2\tau-1)\eta$. The vertical component is independent of $\theta$.

When $\eta=\gamma$, the bounds $\gamma$ and $\gamma f$ on the right of (10) can be replaced by $M$ and $M f$. To see this, the residual path $\exp(-s\gamma z) Q_s(f)$ has spherical speed $S$ and distance to identity
$$
 R=2\arcsin(S\sin(f/2)),\qquad
 (R')^2=\frac{S^2\cos^2(f/2)}{1-S^2\sin^2(f/2)}.
$$
The logarithm preserves the radial derivative and multiplies the orthogonal derivative by $R/\sin R$. Hence
$$
 |\partial_f w_s|^2=(R')^2+(S^2-(R')^2) F(\mu)^2=M(f)^2.
$$
Both nonnegative factors in the correction to $S^2$ increase with $f$, so $M(f)\le M(f_0)$. For the angular derivative use $R\le f$ and the monotonicity of $R/\sin R$, giving $S\sin f\,F(\mu)\le S f\le M f$. The values at $f=0$ follow by continuity.

We also need the bound
$$
 |\partial_\eta w_s|\le 10 S f .
 \tag{11}
$$
Indeed, for $0\le x\le1$,
$$
 F(x)=\int_0^\infty\frac{du}{\cosh u+x},\qquad
 |F|\le\pi/2,\quad |F'|\le1,\quad |F''|\le\pi/2 .
$$
The integral follows by the substitution $\tanh(u/2)$. The bounds follow by differentiation and evaluation at zero. The first $\eta$ derivatives of $(\mu,v)$ have norm at most one, and their $f$ and $\eta,f$ derivatives have norm at most $S$ by quaternion multiplication. The product rule for $F(\mu)v$ gives $|\partial_\eta\partial_f b_s|\le(\pi+3)S$. Differentiating the rotation in (9) contributes at most $2|\partial_f b_s|\le\pi S$. Since $\partial_\eta w_s=0$ at $f=0$, integration proves (11).

## 6. Spatial extension, winding and finite measurements

Choose the following radial profiles.

1. For $0\le r\le r_0$ set $f=Ar/M$ and $\eta=\gamma$.
2. Hold $f=f_0$ and $\eta=\gamma$ until $r=2r_0$.
3. Keep $f=f_0$ and lower $\eta$ linearly to zero over a radial length $20\gamma S f_0/A$.
4. Keep $\eta=0$ and increase $f$ linearly at slope $A/\gamma$ until $f=\pi/2$.
5. The two textures now agree on the equator. Use a common polar angle decreasing from $\pi/2$ at slope $-A/\gamma$ to zero, then keep the common north pole. Use $w_s=\gamma n_s$ throughout this last piece.

The total radius used is at most $\pi$ by (3), so this is a well-defined disk construction on the torus. All seams are continuous. In the first two pieces (10) with $M$ gives orthogonal radial and unit angular derivatives of norms at most $A$. In the third piece the radial derivative has norm at most $A/2$ by (11), and the unit angular derivative has norm at most $\gamma f_0/(2r_0)=\gamma A/(2M)\le\pi A/4$, since $M\ge S\ge 2\gamma/\pi$. The sum of their squared norms is less than $A^2$. In the fourth piece $f\le Ar/\gamma$ because $2r_0\ge\gamma f_0/A$. There and in the fifth piece the standard polar derivative bounds $\gamma|f'|$ and $\gamma|\sin f|/r$ give the same Lipschitz bound by orthogonality, using the common polar angle in piece five. Integrating on straight lines of the periodic lift, split at seams, proves the global bound, including the center by continuity.

For (12) the dimensionless speed is $|\pi x+w_s|$. When $\eta=0$ this is at most $\pi+\gamma$. In the rotating region $|w_s-s\gamma z|\le\gamma f_0$ by (10), so the speed is at most $\sqrt{\pi^2+\gamma^2}+\gamma/2\le\pi+\gamma$ for $\gamma<\pi/2$. This proves admissibility even at the speed threshold. The winding agrees with that in (8) because winding is additive under multiplication of closed maps, and a loop depending only on time has zero winding. Additivity follows by expanding the three-form, whose mixed terms are an exact differential, and uniform smooth approximation.

Deforming $\eta$ linearly to zero in (8) leaves the terminal quaternion fixed. The resulting drive is static with $Th_s=\pi I+\gamma n_s\cdot\sigma$. Its periodization is $V=e^{-2\pi i\tau P}$ with $P=(I+n_s\cdot\sigma)/2$. The scalar phase drops from the winding integrand by the trace of a commutator. For the remaining $\exp(\pi\tau n_s)$, quaternion multiplication gives
$$
 \operatorname{tr}\big(V^{-1}V_\tau [V^{-1}V_1,V^{-1}V_2]\big)
 =-4\pi\sin^2(\pi\tau)\, n_s\cdot(\partial_1 n_s\times\partial_2 n_s),
$$
where subscripts denote derivatives. Thus $W=-\deg n_s$. Smooth approximation preserves this identity. The polar degree is half the initial minus final cosine, hence zero for the positive sign and $-1$ for the negative sign. This gives windings $0,1$.

Use six equally spaced vertices at $r=r_0$ together with a square periodic grid of side count $\lceil 2\sqrt2\pi/\delta\rceil$, projecting every grid point interior to $r_0$ radially onto that circle, with an arbitrary direction at the origin. This finite set covers the inner disk to distance $r_0\le\delta$ by the six vertices. For a point outside the disk a nearest original grid point has distance at most $\delta/2$, and the projection displacement is at most that same distance by the reverse triangle inequality. Every measured radius is at least $r_0$.

Take the uniform schedule with $N$ steps. At $T$ the observed midpoint error is $S\cos f$ through the fourth piece and zero afterwards, so it is at most $S\cos f_0$, with equality on the six vertices. Where $\eta=0$, the error before $T$ is at most this endpoint value since $\gamma<\pi/2$. In the rotating pieces compare each control with the same formula at $f=0$, for which the midpoint error is $\sin(\gamma\tau)$. By (10) and the interaction picture each propagator changes by norm at most $\tau\gamma f_0$. Thus every earlier sample has midpoint error at most $\sin(\gamma(1-1/N))+\gamma f_0$. This proves Theorem 2 using (3).

**Uniform observation in the rotating region.** There is a strengthening for the small-radius limit at fixed $0<\gamma<\pi/2$. For the two controls in (8) the squared midpoint error is a smooth function $G(\tau,\eta,f,\theta)$ near $f=0$ by the quaternion representation, since the two scalar phases coincide. At $f=0$ it equals $\sin^2(\gamma\tau)$ independently of $\eta,\theta$. Its derivative at $\tau=1$ equals $\gamma\sin(2\gamma)>0$. Compactness of the angular and rotation parameters gives an entire terminal interval on which this derivative stays positive for all sufficiently small $f_0$ and $0\le f\le f_0$. On the rest of the period there is uniform strict slack below $S^2$ at $f=0$, so $G<S^2\cos^2 f_0$ there for all sufficiently small $f_0$. At measured sites in the rotating region $f=f_0$, giving the required terminal bound. Elsewhere the static-region bound holds at every time. Thus the asymptotic examples can fool even continuous-time observation on this finite net. Condition (3) remains a convenient explicit finite test.

## 7. Quantitative comparisons with accepted results

The new criteria can be used in union with the prior sufficient conditions. The following strict gains concern both earlier proofs.

* For $T=1$, $\Omega=4.5$, $L=2$, $\gamma=0.8$, $\Delta=1/4$, take $f_0=0.1$ and the exact $\delta=r_0$ of Theorem 2, approximately $0.0358678419156$. The discrete schedule uses four equal intervals. Conditions (3) hold with strict slack after the radius condition. Theorems 1 and 2 give a noise bracket $[0.7137722909,0.7137722985]$ with endpoints rounded outwards. At $\varepsilon=0.7137$, the new identification test applies. The test in [#924, claim 2](https://gist.github.com/21iridescent/53e33383f83fb1154bfc1b229f76660e/ad86939189c0ad80b506515a8ff180e336b9e457) already has $\beta+d>\pi/2$. In [#925, Theorem 2](https://github.com/21iridescent/pc-90037-floquet-winding/blob/cf989ba3c5f2a566ec3b83d4a8796774f874e8e1/proof.md) the required endpoint bound fails since $\min(\beta+2a,2(\pi-\gamma))>2\gamma$. At $\varepsilon=0.7138$ the new ambiguity construction works. The static threshold used by both earlier notes is $0.7144740225$ to ten decimal places. Family 2 in #925 would require $L(T-\gamma/\Omega)\ge\pi$, which fails, and its Family 3 requires $\gamma>\pi/2$.
* For $T=1$, $\Omega=L=7$, $\gamma=\pi$, $\Delta=1.5/7$, $\delta=0.3/7$, $\varepsilon=0.65$, the left side in (1) is below $0.510$ and the right side exceeds $0.535$. The condition in #924 fails already from $\beta+d>\pi/2$. In the full linear program of #925 take $t=1/2$, $u=v=\Delta/2$. The smallest of all six affine bounds equals $\beta+0.3+(7-0.3)\Delta>3.1508>\pi$. This excludes that certificate without depending on an approximate LP optimizer.

The [proposer's static proof](https://github.com/JHollenb/physics-commons-results/blob/034ad7f05e08ae1238e7477ee40d81170c9c3cb1/symbolic/floquet-flat-band/README.md) supplies the comparison threshold, the polar texture outside the new rotating region and the six-vertex covering construction. Sections 2–4 prove the two new lower bounds directly. Sections 5–6 give the new rotating control and its connection to the static region. The script [check.py](check.py) includes the complete first net, midpoint discrepancies, an independent numerical integration of (12), finite differences for the full spatial operator norm, and oriented spherical-triangle degrees. The analytic proofs apply between the samples.

## 8. Combination with the spatial cost of an interval

Here we use the sharp spatial triviality theorem in #924 together with the relative-path construction in the companion note [Two independent costs of hiding Floquet winding between snapshots](../stitch/theorem.md). This extends Corollary 3 beyond the regime of frequent temporal observations.

**Proposition 4.** For $0<\gamma<\pi/2$ retain (2). Write $\beta=2\arcsin\varepsilon$ and $e=\beta+2a$. In place of (1) it is sufficient to have $e<\pi$ and either
$$
 2A+e<\pi,\qquad\text{or}\qquad
 2\beta+4a+2A(1-\delta)_+D/T<\pi .
 \tag{13}
$$
In particular (4) remains true whenever $B\ge\pi+\gamma$, $A>\gamma$, and
$$
 2\gamma<\max\{\pi-\Omega D,\ \pi/2-LD,\ \pi-2LT\}.
 \tag{14}
$$

To prove this, let $X=U_2^\dagger U_1$. Its endpoint is at angular distance at most $e$ from $I$ at every momentum. Write $\operatorname{ind} X$ for the winding with the short return to identity appended at $T$. Appending the return agrees with principal periodization by homotopy of the two time parameters in the product. We first show
$$
 \operatorname{ind} X=W_1-W_2.
 \tag{15}
$$
This step matters because $e$ may be greater than $2\gamma$.

At the endpoint write the unique lifts in the ball of radius $\pi-\gamma$ about $(0,I)$ as $(\psi_j,z_j)$. In contrast to the full lifted paths of Section 2 these terminal lifts are individually centered at zero. A shifted lift of the second endpoint, by $(n\pi,(-1)^n I)$, must be within $e<\pi$ of the first lifted endpoint. The shift is unique and hence constant by connectedness. At every measured momentum the endpoint distance is at most $\beta<2\gamma$, ruling out any nonzero shift by the separation of the centers. Thus
$$
 |\psi_1-\psi_2|+\rho(z_1,z_2)\le e
$$
everywhere, with right side $\beta$ at measured momenta. The two centered quaternion maps have spatial Lipschitz bound $A$, since each differs from the original endpoint quaternion by a constant sign. By Section 4 with $o=-I$ their short arc avoids $-I$.

Multiply $U_j(k,t)$ by $e^{i s(t/T)\psi_j(k)}$, $0\le s\le1$. This deforms the terminal lifts to $(0,z_j)$ while keeping the individual endpoints cut-free and $X(T)$ within $e$ of identity. All three indices are unchanged. Now connect $z_1$ to $z_2$ by their cut-free short quaternion arc and use the same return from $z_2$ to identity for both paths. The original short returns are homotopic to these in the cut-free set by the principal logarithm. Multiplying the closed paths relatively cancels the common return and gives precisely $X$ with the short return up to homotopy. Additivity proves (15).

For completeness, the companion argument for vanishing of this index uses the following form of #924. A physical experiment of duration $H$ and spatial Hamiltonian Lipschitz bound $L$ ending with gap at least $G>0$ has zero index if $LH<G$. The relative path $U_2^\dagger U_1$ is homotopic with endpoints fixed to drive 1 followed by reversed, negated drive 2. First deform the diagonal in $U_2(t)^\dagger U_1(s)$ to the two edges. Next deform $U_2(t)^\dagger$ to $U_2(T-t)U_2(T)^\dagger$ using the interpolation of the parameter pairs $(0,t)$ and $(T-t,T)$ in $U_2(r)U_2(s)^\dagger$. The resulting experiment has duration $2T$ and gap at least $\pi-e$, proving the first case of (13).

Alternatively close each sample interval with short arcs to and from identity. Their windings sum to $\operatorname{ind}X$ since adjacent arcs retrace. For an interval $[t_j,t_{j+1}]$ let $A_i(t)=U_i(t)U_i(t_j)^\dagger$. Conjugate its relative segment by $U_2(t_j)$ to obtain $A_2^\dagger A_1 C_j$, $C_j=U_1(t_j)U_2(t_j)^\dagger$. Such conjugation preserves the index by homotopy from time zero. With $e_j=\beta+2L\delta t_j$ the angular distance of $C_j$ to identity is at most $e_j$. Shrink $C_j$ to identity along the short arc. During this deformation endpoint distances are at most $e_j$ and $e_{j+1}+e_j$. Apply the same reversed experiment to these increments. Its duration is $2(t_{j+1}-t_j)$ and its gap is at least $\pi-e_j-e_{j+1}$. In the second case of (13),
$$
 2L(t_{j+1}-t_j)+e_j+e_{j+1}
 \le 2\beta+4a+2A(1-\delta)_+D/T<\pi.
$$
This justifies both the deformation and the application of #924 on every interval. Equation (15) proves identification. For (14) the first alternative in the maximum is Corollary 3. Either remaining strict inequality gives uniform slack in (13) for all $\varepsilon\le S$ and sufficiently small $\delta$. The same rotating construction applies, so (4) follows.

## 9. Attaining the spatial threshold $LT=\gamma$

**Proposition 5.** Equation (4) also holds when $A=\gamma$, $B\ge\pi+\gamma$ and (14) is strict.

Only the upper bound needs proof. The radial construction in Section 6 can exceed the torus injectivity radius when $A=\gamma$. We give a texture on the full square torus with a small regular patch where the derivative norm is strictly below one.

In polar coordinates on $[-\pi,\pi]^2$ set
$$
 b(\theta)=\max(0,-\cos 4\theta)^2,\quad
 H(r)=\frac{(r-3)_+}{2(1+20(r-3)_+)},\qquad
 p(r,\theta)=\max(0,\pi-r+b(\theta)H(r)).
$$
Use $p$ as polar angle and $\theta$ as azimuth of a sphere map $n$. The support in the diagonal wedges $b>0$ lies within $r\le\pi+1/40<\pi/\cos(\pi/8)$, inside the square along those directions. On the other rays the support ends at $\pi$. The boundary is therefore mapped to the north pole. Homotoping $b$ to zero gives the usual degree $-1$ disk.

To check the Lipschitz bound in the modified region where $r>3$ and $p>0$, the required metric inequality is
$$
 p_r^2+\frac{p_\theta^2}{r^2-\sin^2p}\le1.
$$
This is equivalent to $dp^2+\sin^2p\,d\theta^2\le dr^2+r^2d\theta^2$ by the norm of the covector $dp$. Here $0<H'\le1/2$, $H^2/H'=(r-3)^2/2$, $|b'|^2\le64b$ and $r^2-\sin^2p\ge8$. Thus $p_r^2=(1-b H')^2\le1-bH'$, while the second term is at most $4(r-3)^2 bH'< bH'$ whenever $b>0$. Elsewhere use the original radial bound or constancy. This gives a global one-Lipschitz map by continuity and the differential bounds, also across the seams.

Take the momentum $k_*$ with $(r,\theta)=(3.01,\pi/4)$. Here $p>0$, $p_\theta=0$ and $0<|p_r|<1$. Both singular values of $Dn(k_*)$ lie strictly between zero and one. The image has exactly one preimage since azimuth is preserved and $p$ strictly decreases before reaching zero. Rotate the target rigidly to make this image the south pole. Use the resulting $n$ as the negative texture and its fold $(n_x,n_y,|n_z|)$ as the positive texture. The fold is nonexpanding and has degree zero.

In local coordinates $y=k-k_*$ on a sufficiently small fixed disk of radius $R$, put $u(y)=\log_{-z} n(k)$, using spherical normal coordinates. We take $R$ small enough that this disk maps into the open southern hemisphere. Write the polar decomposition $Du(0)=OP$ with $O$ orthogonal and $P$ positive definite. There are constants $0<c<\lambda<1$ such that
$$
 \|Du\|\le\lambda,\qquad
 (Oe)\cdot u(r e)\ge c r\quad(0<r\le R,\ |e|=1).
$$
Indeed, the differential at zero is invertible with norm less than one, and shrinking the disk controls its variation. Here and below $r$ in local formulas means $|y|$.

For $f_0=f$ of (4), insert pieces 1–3 of Section 6 in this patch with $A=\gamma$, using the azimuth of $Oe$ at $y=r e$ and $r_0=\delta$. Continue at $\eta=0$ and $f=f_0$ until $r_1=K f_0$ with $K$ fixed sufficiently large. Choose $K$ larger than $1/c$ and larger than $(2M+20\gamma S)/\gamma$ for all small $f_0$. This added constant-angle ring satisfies the angular derivative bound. Outside $r_1$ interpolate in the tangent plane,
$$
 v(y)=(1-\chi(r)) f_0 Oe+\chi(r)u(y),
 \qquad
 \chi(r)=\min(1,\alpha\log(r/r_1)).
$$
Choose $0<\alpha<(1-\lambda)/2$. For all sufficiently small $f_0$ this reaches the original map before $R$. On the transition annulus,
$$
 |v|\ge (Oe)\cdot v\ge f_0,\qquad
 \|Dv\|\le\max(1/K,\lambda)+\alpha(1/K+\lambda)<1.
$$
Exponentiate at the south pole to obtain the negative texture and take its fold for the positive one. The spherical exponential has differential norm at most one here and all vectors have norm less than $\pi/2$. This gives the required Lipschitz constant for the static controls in the patch. The rotating pieces and common rotation obey the same speed and spatial bounds as in Section 6. The modified negative texture is homotopic to the original within the southern hemisphere by tangent interpolation. Its fold still has degree zero.

Outside the fixed patch the original negative texture stays a positive angle from the south pole by uniqueness and compactness. Thus for small $f_0$ the two static controls at every radius beyond the inserted core either agree or have polar angles $f',\pi-f'$ with $f'\in[f_0,\pi/2]$. Translate the net of Section 6 to $k_*$. Its observed errors are bounded as before and the last condition of (3) holds for small $f_0$. This proves the claimed upper bound and completes the extension to $LT=\gamma$.

## 10. Refinement when the endpoint is close to identity

The protection of time interpolation can also use its actual position within the period. For $0\le\tau\le1$ let
$$
 \alpha(\tau)=\min\{a\tau,\ a(1-\tau)+2(\pi-\gamma)\},\qquad
 \Theta(x)=\arcsin\!\left(\frac{\sin x}{\sqrt{1-\varepsilon^2}}\right).
$$
A simpler improvement to Theorem 1 is to replace $a$ in (1) only by $\max_\tau\alpha(\tau)=\min(a,a/2+\pi-\gamma)$. In fact, a stronger finite test is available.

**Proposition 6.** Keep (2) when required, let $0\le\varepsilon<1$ and put $\beta=2\arcsin\varepsilon$. Suppose
$$
 \max\{d/2,\max_\tau\alpha(\tau)\}<(\pi-\beta)/2.
$$
Form the polygon $0\le u\le v\le1$, $v-u\le D/T$. Split along $u=\tau_*$ and $v=\tau_*$ if $\alpha$ has an interior corner at $\tau_*$. Identification holds if at every vertex of the resulting pieces
$$
 \Theta(\alpha(u))+\Theta(\alpha(v))
      +2\Theta\big(B(v-u)/2\big)<\pi.
 \tag{16}
$$

To prove this refinement, for the spatial estimate in (6) use both the forward interaction picture and the backward one based at $T$. The latter gives a distance bound $a(1-\tau)$ between backward propagators for the two momenta of a single drive. Their terminal quaternions are within $2(\pi-\gamma)$ of each other since both are in the same cap. This proves the bound $\alpha(\tau)$ and the simpler improvement. The argument for (5) still applies since $\beta+d<\pi$.

Now (6) bounds the angle between the normalized chords at $k$ and $q$ by $\Theta(\alpha(\tau))$. If the normalized chords are antipodal at $k$ at two successive times $uT,vT$, the angular separation at $q$ must be at least $\pi-\Theta(\alpha(u))-\Theta(\alpha(v))$. But before normalization both measured chords have norm at least $\sqrt{1-\varepsilon^2}$ and Euclidean separation at most $2\sin(B(v-u)/2)$. The cosine rule then bounds their angular separation by $2\Theta(B(v-u)/2)$. This contradicts (16). On the given domain $\Theta$ is increasing and convex, since its derivative is $\cos x/\sqrt{1-\varepsilon^2-\sin^2 x}$ and is nondecreasing. The left side of (16) is convex on each piece, so testing vertices suffices. Theorem 1's original inequality (1) implies (16), by taking the upper bounds $a,a,d/2$ in its three arguments.

For $\gamma=\pi$ the maximum spatial input is $a/2$. When $\varepsilon=0$, maximizing (16) reduces to $a+(B-a)_+D/T<\pi$. Indeed for fixed interval width $h=v-u$ the largest sum of the two triangular spatial bounds is $a(1-h)$. For positive noise the vertex test retains the spherical geometry.

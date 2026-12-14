# Two independent costs of hiding Floquet winding between snapshots

This is an analytical contribution to [PC-90037](https://github.com/OpenRSI-Foundation/physics-commons/issues/727). We keep its full class of measurable Hermitian two-band drives. An adversary can spend its rotation budget on a common optical phase and a momentum-dependent spin rotation in different proportions. The common phase carries no three-dimensional winding, yet it determines how rapidly an integer can disappear between two samples. The spatial budget separately limits the amount of texture that fits into that same time interval.

## Result

Measure time in periods and use the dimensionless parameters

$$
w=\Omega T,\quad l=LT,\quad d=\min(1,\Delta/T),\quad g=\gamma,\quad b=2\arcsin\min(1,\varepsilon).
$$

All angles are in radians. A record is compatible with two unitaries precisely when their angular distance, the largest absolute principal eigenangle of their relative unitary, is at most $b$. Indeed the norm distance is twice the sine of half this angle and the arithmetic midpoint is a valid shared record.

If $w<\pi+g$ or $l<g$, every drive has zero winding by the speed obstruction in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/727) and the spatial theorem of [#924](https://github.com/OpenRSI-Foundation/physics-commons/issues/924). Otherwise define

$$
B=\min\left(2g,\ \max\left(0,\ \pi-wd,\ \frac{\pi}{2}-ld,\ \pi-2l\right)\right).
$$

**Theorem.** If $b\ge B$, for **every** $\delta>0$ there is an admissible schedule and a pair of different windings with compatible measurements at **every momentum**. Equality is included. If $b<B$, there is a strictly positive radius such that **every** covering net with at most this radius and every allowed schedule identify the winding. In particular every $\delta>0$ satisfying $b+2l\delta<B$ works. No extra trace constraint, momentum-grid convention, pulse shape, time regularity or restriction on $l/w$ is imposed.

An improved test for **prescribed finite** $\delta$ is as follows. Put $e=b+2l\delta$. Identification holds whenever $e<\min(2g,\pi)$ and at least one of the following inequalities holds:

$$
 e+wd<\pi,\qquad 2l+e<\pi,\qquad
 2b+4l\delta+2l(1-\delta)_+d<\pi .
$$

Here $(x)_+=\max(x,0)$. These are sufficient tests for the finite-radius problem. Other finite-radius tests and examples can be combined by union. The exact statement concerns existence of a positive identifying radius at prescribed time step and noise, including the full $L<\Omega$ region left open by [#925, Theorem 4](https://github.com/OpenRSI-Foundation/physics-commons/issues/925).

For instance take $(w,l,g,d)=(14,1.4,1.2,0.25)$. Even though $wd=3.5>\pi$, the threshold is $B=\pi/2-0.35$. At $\delta=0.1$ the third test guarantees identification up to $b<\pi/2-0.595$. The two comparison tests of #924 and #925 miss even noiseless identification here. In #925 the point $t=1/2$, $u=v=d/2$ makes all six affine bounds at least $\pi$ for zero noise. The reported regimes can therefore differ qualitatively when the temporal Nyquist estimate fails.

## Why a hidden interval must contain enough spatial structure

Write $P_a(t)=U_a(k,t)$, suppressing the momentum. For two continuous paths $P_1,P_2$ from identity, the relative path $X(t)=P_2(t)^\dagger P_1(t)$ is based at identity. For a path ending away from the principal cut let its index denote the winding after the short return to identity. Concatenating this return and multiplying by a return run over the whole period give homotopic loops by reparameterizing the two factors. The index is consequently the winding in the problem.

We use two gluing facts.

1. If the endpoint distance is everywhere below $\min(2g,\pi)$, the short geodesic between the two endpoints misses the cut, since each of its points is at distance below $g$ from at least one endpoint. The observation follows by testing any prospective $-1$ eigenvector on the unit sphere. Take this short geodesic to carry $P_1(1)$ to $P_2(1)$, then use their common return. All paths in the cut-free set with fixed endpoints are homotopic there by the principal logarithm. On multiplying the first resulting loop on the left by the inverse of the second, the common return cancels and the intervening geodesic becomes the short return for $X(1)$. Thus the index of $X$ is $W_1-W_2$. Winding adds under multiplication of closed maps by the product identity for the three-form, whose mixed terms form an exact differential. Uniform unitary approximation extends this identity to continuous maps.
2. The relative path $X$ is homotopic with its boundary fixed to a physical experiment that runs drive 1 forward, followed by drive 2 in reverse order with generator negated. Use the square $(s,t)\mapsto P_2(t)^\dagger P_1(s)$ to deform the diagonal to the bottom and right edges, then deform the inverse path $P_2(t)^\dagger$ to $P_2(1-t)P_2(1)^\dagger$ with endpoints fixed. The latter deformation follows by interpolating between the curves $(r,s)=(0,t)$ and $(1-t,1)$ in the map $P_2(r)P_2(s)^\dagger$. All maps are continuous in momentum. This physical experiment has spatial budget $2l$ and cut margin at least $\pi-e$ whenever its endpoint distance to identity is bounded by $e<\pi$.

At sample time $t_j$ the angular error at arbitrary momentum is at most $e_j=b+2l\delta t_j$. This uses the interaction picture and the covering property. At intermediate times the bound becomes $e+wd$ by the nearest time sample. If that is below $\pi$, $X$ stays in the cut-free set and its index vanishes. The second test instead applies the zero-winding theorem of #924 to the whole glued experiment with margin $\pi-e$.

To prove the third test, close each individual interval $[t_j,t_{j+1}]$ of $X$ with the short incoming and outgoing paths from and to identity. The sum of these loop windings equals the total index by cancellation of retraced arcs. Let $A_a(t)=P_a(t)P_a(t_j)^\dagger$. Conjugate the segment by $P_2(t_j)$, so it reads $A_2(t)^\dagger A_1(t) C$ with $C=P_1(t_j)P_2(t_j)^\dagger$. The conjugation preserves the loop winding since the conjugating matrix depends continuously on momentum and is homotopic to identity using the path up to $t_j$. Replace $C$ by $\exp(s\log C)$, moving $s$ from 1 to 0 and adjusting the two short arcs continuously. The initial endpoint stays within $e_j$ and the final one within $e_j+e_{j+1}$ of identity. If

$$
 2l(t_{j+1}-t_j)+e_j+e_{j+1}<\pi ,
$$

both arcs exist throughout. Apply gluing fact 2 to the increments $A_a$, followed by #924 with duration $2(t_{j+1}-t_j)$ and margin at least $\pi-e_j-e_{j+1}$. This interval carries zero winding. The maximum left side is bounded by $2b+4l\delta+2l(1-\delta)_+d$ since $t_j+t_{j+1}\le2-(t_{j+1}-t_j)$. This proves all three finite-radius tests. If $b+2l\delta<B$, at least one test holds by using $e_j\le e$. They are uniform over all finite nets and schedules.

For clarity, the scalar phase is common to the two bands of one drive and can differ between drives. A particular sampling set for every counterexample here is the uniform $m\times m$ torus grid, $m=\lceil\sqrt{2}\pi/\delta\rceil$, of radius $\sqrt{2}\pi/m\le\delta$. Subdivide every positive exterior segment of normalized length $a$ into $\lceil a/d\rceil$ equal steps, leaving the hidden interval as a single step. For constant controls take $\lceil 1/d\rceil$ equal steps on the full period.

## A matching family of drives

Take a degree $-1$ unit vector texture $n$ on the flat torus with Lipschitz constant one. In polar coordinates in the disk of radius $\pi$, use polar angle $\pi-r$ on the sphere and azimuth equal to the polar coordinate angle. Outside the disk take the north pole. Its radial derivative has norm one and its angular derivative per unit distance is $\sin r/r\le1$. This texture is the nontrivial member of the [proposer's disk construction](https://github.com/JHollenb/physics-commons-results/tree/034ad7f05e08ae1238e7477ee40d81170c9c3cb1/symbolic/floquet-flat-band). All piecewise-constant drives below are repeated periodically. Control areas $(p,r)$ over a time $h$ generate $(pI+r\,n\cdot\sigma)/h$, at speed $(|p|+|r|)/h$ and spatial cost $|r|/h$.

If $B=2g$, then $g\le\pi/2$. Use constant controls $(\pi,g)$ on the texture and on a fixed north pole. Their snapshot norm separation divided by two never exceeds $\sin g$. Their windings are 1 and 0, as follows also from the eigenphase calculation below.

Otherwise construct at $b=B$, since each larger error permits the same record. Write
$$
 \lambda=\min(l,w),\quad s=\min(\lambda,\pi/2),\quad z=\pi-2s,\quad
 c=\max(s,g),\quad u=c-s,\quad v=g+z/2-u.
$$
We have $0\le z\le b<\pi$ and $0\le u\le g$. Choose one interval without interior samples, of length
$$
 h=\max\{(\pi-b)/w,\;(\pi/2-b)/\lambda\}\le d.
$$
The inequality holds also when $\lambda=w<l$ by the first term. Define
$$
 r=\max(\pi/2-b,ch),\qquad p=\pi-b-r,\qquad
 q=\max(0,g+b-w(1-h)).
$$
The two controls **inside** this interval have areas $(q+p,r)$ and $(q-p,-r)$. The total areas **outside** the interval are
$$
 (v-q+p_0,u+r_0),\quad(v-q-p_0,u-r_0),
 \qquad p_0=b-\pi/2+r,\quad r_0=s-r.
$$
Use constant exterior rates. Place a fraction $f=b/(2b-z)$ of the exterior time before the interval, and the rest after it. Use $f=1/2$ for $b=0$. Drop segments of zero duration. Subdivide the two exterior parts arbitrarily to respect the maximum step.

**Feasibility.** The following checks also cover equality at saturation. We have $0\le r\le\min(s,\lambda h,\pi-b)$. When $h=(\pi/2-b)/\lambda$ we have $r=\lambda h$ and $s\ge\pi/2-b$. When $h=(\pi-b)/w$ use $c\le\lambda$, and for $s=\pi/2$ use $2c\le w$. For $s<\pi/2$ we have $c=s$. Thus $r_0,p,p_0$ are nonnegative. The exterior directional cost $u+r_0=c-r$ is at most $\lambda(1-h)$. The exterior scalar and directional costs together are at most $v-q+p_0+u+r_0=g+b-q\le w(1-h)$. Indeed $q\le v$ since $g+b-v=u+b-z/2=u+r_0+p_0$ and either $q=0$ or $h=(\pi/2-b)/\lambda$, in which latter case $p_0=0$. The inner speed cost is at most $q+\pi-b\le wh$ by $w\ge\pi+g$. Hence the formulas give admissible controls even when a segment shrinks to zero.

**Shared record.** In the common texture eigenbasis the relative eigenphase differences immediately before the interval are $b$ and $2f(p_0-r_0)$, since $p_0+r_0=b-z/2$. The second has absolute value at most $b$. Immediately after the interval the differences are $2\pi-b$ and $z-2(1-f)(p_0-r_0)$. The latter differs from $z$ by at most $b-z$. At the final time they are $2\pi-z$ and $z$. The two exterior parts interpolate linearly within their respective intervals modulo $2\pi$, so the bound holds at every exterior time and momentum. Midpoints give the common matrices.

**Different windings.** Summing the areas gives $(\pi+g-c,c)$ and $(g-c,u-s)$. Their unwrapped eigenphases, in the convention $U=e^{-iA}$, are
$$
 (\pi+g,\ \pi+g-2c),\qquad (g-2s,\ g-2u).
$$
All except the very first lie in $[-\pi+g,\pi-g]$ since $s<\pi/2$ implies $g\le s$. The first wraps exactly once and has the required margin, including $g=\pi$. For a fixed texture the integrated phases can be continuously interpolated to constant rates at fixed endpoints. The first periodized path then becomes $\exp(-2\pi itP_+)$ with $P_+=(I+n\cdot\sigma)/2$, and the second is constant. The Pauli three-form integral gives $W_1=-\deg n=1$ and $W_2=0$. Smooth approximation preserves this computation for the Lipschitz texture.

The controls realize ambiguity at the limiting threshold simultaneously at every momentum. In the zero-noise limit this yields the extra requirement $LD\ge\pi/2$ for time aliasing at arbitrarily dense momentum coverage, where $D=\min(\Delta,T)$. A large local Rabi rate alone cannot compensate for too little momentum dependence in the unobserved part of the period.

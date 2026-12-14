# PC-90037 | What is lost between Floquet snapshots?

[Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90037) asks when two driven two-band systems consistent with the same noisy observations must have the same winding. We keep the full class of measurable drives, arbitrary finite covering sets, nonuniform time steps and complex records in [the statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/727).

## A closed boundary for the existence of a usable momentum resolution

Let $w=\Omega T$, $l=LT$, $d=\min(1,\Delta/T)$, $g=\gamma$ and $b=2\arcsin\min(1,\varepsilon)$. For $w<\pi+g$ or $l<g$ every winding vanishes. Otherwise put

$$
 B=\min(2g,\max(0,\pi-wd,\pi/2-ld,\pi-2l)).
$$

A positive identifying radius exists exactly for $b<B$. For $b\ge B$ an explicit pair of drives with windings 0 and 1 is indistinguishable at every momentum on a permitted schedule. For $b<B$ every radius satisfying $b+2l\delta<B$ works. Even a very fast drive can lack the spatial variation needed to hide a winding in one interval. A scalar phase and a momentum-dependent spin rotation have different costs. Their relative allocation attains the boundary.

[Proof and finite-radius tests](stitch/theorem.md) use the spatial obstruction of [#924](https://github.com/OpenRSI-Foundation/physics-commons/issues/924). The resulting boundary includes $L<\Omega$, extending the dense-momentum result of [#925](https://github.com/OpenRSI-Foundation/physics-commons/issues/925).

## The prescribed finite radius

1. [A quantitative local law](research/proof.md) gives rigorous lower and upper bounds. Whenever the endpoint term $2g$ is strictly active, the infimum noise permitting ambiguity satisfies, for $S=\sin g$ and $a=LT\delta$,
   $E(\delta)=S-a^2/(2S)+a^4/(24S^3)+O(a^6)$.
   A noncommuting construction beats the static obstruction and works even at the resource floors $LT=g$ and $\Omega T=\pi+g$. One finite example in §7 has bracket width less than $7.6\times10^{-9}$. The symbols $A,B,D,d$ in this note denote $l,w,Td,wd$ in the notation above.
2. [The general criterion](hierarchy/method.md) represents the full parameter set by a countable combination of finite real polynomial tests. Identification is equivalent to rejection at some sufficiently resolved level for each fixed site count. A fixed count across arbitrarily fine feasible levels gives a particular counterexample by a compact limiting selection. Below the threshold there is a single finite rejection certificate. Exactly at the threshold the directions of the nearest accessible momenta decide whether a minimizing experiment has a finite subcover. This distinction matters for closed balls.

The countable characterization leaves open an efficient or elementary boundary law at arbitrary positive radius. The limiting construction may require infinitely many steps. We submit the closed formula, the local law and the general criterion together for expert evaluation.

## Checks and sources

Run from the root of this repository, with Python 3.10+ and NumPy.

~~~sh
python3 -B stitch/check_threshold.py
python3 -B stitch/three_form.py
python3 -B research/check.py
python3 -B hierarchy/check.py
~~~

The checks exercise 157,200 interval constructions, direct matrix three-form integration, the noncommuting control and its covering net, and exact signed degree computation. The last executable checks the key ingredients on a small example. A full real quantifier elimination at the conservative universal mesh size would be expensive. See [the work record](log.md) for scope, related sources and [the recorded runs](trace/retest.jsonl).

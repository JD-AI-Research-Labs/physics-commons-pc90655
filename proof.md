# Two refinements of alternating-path localization

Use energy units $t=1$. On the square torus $\Lambda=(\mathbb Z/L\mathbb Z)^2$, take $L\ge4$ with complex hopping of modulus one on nearest neighbours and $t_{ji}=\bar t_{ij}$. Write
$$
 H=\tfrac U2\sum_i(n_i-1)^2-\sum_{i,j,\sigma} t_{ij}c_{i\sigma}^\dagger c_{j\sigma}
$$
where the hopping sum is ordered. Denote by $E(R)$ the half-filled energy on an induced subgraph $R$. Write $\delta_\pm$ for the lowest energies at $|\Lambda|\pm1$ particles minus $E(\Lambda)$. We obtain
$$
 \delta_\pm\ge 0.41+0.48(U-14.7),\qquad U\ge14.7 .
 \tag{1}
$$
In fact Section 3 proves a linear bound in every total charge sector. Particle-hole conjugation of both spins sends the hopping amplitudes to $-\bar t_{ij}$ and preserves the on-site term. Thus a proof for addition with arbitrary phases proves removal too.

We use the alternating-path method of [Bai, #5421, Sections 4–5](https://github.com/wwwbxy123/physics-commons-solutions/blob/f72d3ec20b1bf0b321b42b3743d83406d168f73a/pc-90655/PROOF.md). We include the reduction to specify which constants and spatial weights enter our comparison. The first improvement is a second spectral moment at a vacancy. The second is the treatment of the two ends of each singlet bond by [overlapping stars](certificate.md), retaining the common denominator for the pair-insertion cost.

## 1. Energy of removing sites

We claim that for $S\subseteq\Lambda$ and $e(S)$ internal bonds,
$$
 E(\Lambda\setminus S)-E(\Lambda)\ge c_v(U)(4|S|-e(S)),\qquad
 A=U/2+\sqrt{U^2/4+6},\qquad c_v(U)=\frac{2}{A+\sqrt{A^2+16}} .
 \tag{2}
$$

Insert one site $x$ into $R$ with $d$ neighbours already present. Write $b_\sigma=\sum_{j\in R}t_{xj}c_{j\sigma}$ and $V=\sum_\sigma(c_{x\sigma}^\dagger b_\sigma+b_\sigma^\dagger c_{x\sigma})$. Start with a half-filled ground vector $\phi$ on $R$ and one electron of spin $\sigma$ at $x$, obtaining $\phi_\sigma$. The trial vector is $\phi_\sigma+\alpha V\phi_\sigma$. Use a bar for the average over the two spins. The two components are orthogonal because $V$ changes occupancy at $x$. Its empty and doubled outputs consist of $b_\sigma^\dagger\phi$ and $b_{\bar\sigma}\phi$ up to the extra site and signs. Hence $\overline{\|V\phi_\sigma\|^2}=d$ by the canonical anticommutation relations.

For the energy contribution from $R$ use
$$
 \begin{aligned}
 \overline{\|(H_R-E(R))V\phi_\sigma\|^2}
 &=\tfrac12\sum_\sigma\big(\|[H_R,b_\sigma]\phi\|^2+
                 \|[H_R,b_\sigma^\dagger]\phi\|^2\big)\\
 &= (U/2)^2 d+\sum_{k\in R}\left|\sum_{j\in R}t_{xj}t_{jk}\right|^2
 \le (U^2/4+6)d .
 \end{aligned}
$$
Indeed $[H_R,b_\sigma]$ is a linear combination of $c_{j\sigma}$ with coefficients
$$
 (U/2)t_{xj}(1-2n_{j\bar\sigma})+\sum_{k\in R}t_{xk}t_{kj}.
$$
These coefficients commute with one another and with the spin-$\sigma$ operators. The two parts have disjoint support since the lattice is triangle-free. The two squared norms therefore sum to the scalar anticommutator of the commutator with its adjoint. For the last inequality each neighbour has at most three further neighbours, and two distinct neighbours of $x$ have at most one common neighbour besides $x$, including at $L=4$ (inspect perpendicular and opposite directions separately). This gives $3d+d(d-1)\le6d$.

Cauchy–Schwarz bounds the averaged first moment relative to $E(R)$ by $d\sqrt{U^2/4+6}$. The on-site cost at $x$ adds $dU/2$ in the quadratic term. Odd powers of $V$ have zero expectation. The quotient of the averaged energy difference and the averaged squared norm is at most $d(-2\alpha+A\alpha^2)/(1+d\alpha^2)$. With $\alpha=2/(A+\sqrt{A^2+4d})$ this equals $-d\alpha\le-dc_v(U)$. Adding sites sequentially counts each restored bond once and proves (2).

## 2. A sufficient lattice inequality

Let $U_0=14.7$, $c=0.064$ and $c_U=\min(c,c_v(U))$. Let $\mathcal E$ be the four unit directions, $K(u)=\mathbf1_{\mathcal E}(u)$ and $(K h)(u)=\sum_{v\in\mathcal E} h(u-v)$. On the torus suppose $h$ is symmetric under coordinate permutations and sign changes, zero at zero and positive elsewhere. Assume $h(a-v)\ge c h(a)$ for $a\notin\{0,v\}$, $v\in\mathcal E$. Put $h_1=h(1,0)$ and
$$
 s(a,v)=(1+K(a-v))\frac{h(a-v)}{h(a)}-c.
$$
Write $P_{ij}$ for the spin singlet projector on sites $i,j$, zero outside the two single occupancies. Use the costs
$$
 \begin{aligned}
 M(u)&=\left\|\sum_{\substack{v\in\mathcal E,\ a+b=u+v\\a,b\notin\{0,v\}}}
 \frac{h(a)h(b)\,2P_{b,b-v}}{1+h_1(s(a,v)+s(b,v))}\right\|,\\
 B&=\left\|\sum_{\substack{v\in\mathcal E\\a\notin\{0,v\}}}
 \frac{h(a)\,2P_{-a+v,-a}}{1+h_1(s(a,v)+1-c)}\right\|.
 \end{aligned}
 \tag{3}
$$
It suffices to show
$$
 2(Kh)(u)+K(u)+M(u)\le (U_0+8c)h(u)\quad(u\ne0),
 \qquad B\le U_0/2+4c-4-0.41.
 \tag{4}
$$
Indeed $c_v(U_0)\ge c$ and $|c_v'(U)|\le 1/U^2$, by $4c_v^2+A c_v=1$, $A\ge U$, $0<A'\le1$. Thus $U+8c_U$ is nondecreasing and $U/2+4c_U$ increases at rate at least $0.48$ above $U_0$.

### Decomposition into paths

Resolve a vector $\Psi$ in the addition sector into orthogonal components $\Psi_D$ indexed by configurations $D$ of doubles and holes, the remaining sites singly occupied. A matching injects all holes into doubles with weight the product of $h$ of their displacements. Let $Z(D)$ be the sum of weights. An addition configuration has one unmatched double, a neutral configuration none. Two ordered matchings of $D$ determine a path $\pi=(z_0,\ldots,z_{2k})$ starting from the first unmatched site, taking an inverse second edge followed by a first edge until the second unmatched site. Vertices are distinct by injectivity. Even vertices are doubles and odd ones holes. The remaining neutral configuration $C$ supports two independent matchings. Therefore
$$
 Z(D)^2=\sum_{\pi\subset D} w(\pi)Z(D\setminus\pi)^2,\qquad
 w(\pi)=\prod_{r=1}^{2k}h(z_r-z_{r-1}).
$$
Here a single vertex is allowed. Multiply component $D$ by $f_\pi(D)=\sqrt{w(\pi)}Z(D\setminus\pi)/Z(D)$, zero for incompatible paths. The sum of squares is one. In each localized vector the sites on the path have fixed charges and all incident hoppings have zero expectation. The rest is at half filling. Thus the sum of localized energies relative to $E(\Lambda)$ is bounded below by the sum of
$$
 \left[U(2k+1)/2+c_U(4(2k+1)-e(\pi))\right]
    Z(C)^2 w(\pi)\|\xi_\pi\|^2 ,
 \qquad \xi_\pi=\Psi_{C\cup\pi}/Z(C\cup\pi),
$$
over neutral backgrounds and disjoint paths. The notation $e(\pi)$ counts bonds internal to the path vertex set. The same sum without brackets is $\|\Psi\|^2$.

For a hopping matrix element between $D,D'$ the part omitted by localization carries factor $1-\sum_\pi f_\pi(D)f_\pi(D')$. After inserting $\Psi_D=Z(D)\xi_\pi$ the corresponding scalar coefficient is $Z(D)Z(D')$ minus the matching sums on paths common to both configurations. There are two possibilities.

* Moving one double or hole to a neighbouring single site relabels it in the second matching. Paths avoiding the moved vertex give exactly the common terms, since the relabelling there affects only the second background matching. For paths containing it the weight becomes $Z(C)^2w(\pi)$ times the ratio of the new and old lengths measured by $h$ of its incident second edge. The ratio is one for an unmatched vertex.
* Creating a double at $i$ and hole at $j$ extends the first matching on the smaller configuration by $j\mapsto i$. Divide by $h_1$ to remove the added weight. Paths avoiding this edge again give precisely the common terms. The remaining paths have $(z_{2s-1},z_{2s})=(j,i)$ for some $1\le s\le k$. The coefficient is $Z(C)^2 w(\pi)/h_1$, between $\xi_\pi$ and $\xi_{\pi\setminus s}$, where the second path omits this pair. The reverse process contributes the complex conjugate.

These are product identities for the two matching sums, so no sign assumption on the wavefunction is made.

### Hop and insertion costs

For a hop taking $z_m$ to $l$, let $\alpha_\pm(m,l)=h(l-z_{m\pm1})/h(z_m-z_{m\pm1})$, using one for an absent neighbour along the path. Such a hop between a charge and a single spin has operator norm one, because the single spin is simply transferred. Bound its matrix element by half the sum of the two squared norms. The coefficients are unchanged by reversing the new path and hopping back, which interchanges the first and second matching roles. This follows directly by writing the two incident factors as one old and one new $h$. Averaging also over reversal of the original path gives cost $(\alpha_-+\alpha_+)/2$ per available hop relative to $Z(C)^2w(\pi)\|\xi_\pi\|^2$. Including all neighbours and subtracting hops blocked by path vertices bounds the cost by
$$
 4+\sum_{r=1}^{2k}(Kh)(v_r)/h(v_r)-D(\pi),\qquad v_r=z_r-z_{r-1}.
$$
Here each internal bond contributes to $D$ half the sum of its four ratios (two at each end).

For a nearest-neighbour path step $v_r$ define
$$
 s_- = s(z_{r-2}-z_{r-1},v_r),\qquad
 s_+ = s(z_r-z_{r+1},v_r),
$$
using $1-c$ at a missing end. Then
$$
 D(\pi)-c_U e(\pi)\ge
 \tfrac12\sum_{r:K(v_r)=1}(s_-+s_+).
 \tag{5}
$$
For adjacent path indices two ratios vanish and the other two give the terms without the extra $K(a-v)$ in $s$, after subtracting $c$. For indices two apart which are neighbours in the lattice, at most one of the intervening steps is a unit step, by absence of triangles. If there is such a step, one of the four ratios equals $h_1/h(a)$ for the other displacement $a$, supplying precisely the extra term. The other three ratios are at least $c$, covering the subtraction. All remaining internal bonds with nonconsecutive indices have four ratios at least $c$.

For creation on the edge numbered $2s$ let $\kappa=1+h_1(s_-+s_+)$ there. The directed hopping $T_{ij}$ from two singles to double-hole has $T_{ij}^\dagger T_{ij}=2P_{ij}$ on that input block, since the triplet is killed and the normalized singlet maps to a double-hole with amplitude of modulus $\sqrt2$. Bound the two conjugate terms by
$$
 \frac{Z(C)^2w(\pi)}{h_1}
 \left(\kappa\|\xi_\pi\|^2+
       \frac{\langle\xi_{\pi\setminus s},2P_{ij}\xi_{\pi\setminus s}\rangle}{\kappa}\right).
$$
In the first cost reversal averages the even steps with the odd ones. Equation (5) covers the $s_-+s_+$ portion. The rest costs $\sum_r K(v_r)/(2h(v_r))$.

For the second cost enumerate insertions into a shorter path. On an odd step from $x$ to $y$ put $u=x-y$, $a=x-j$, $b=i-y$, $v=i-j$. The ratio of the new path weight to the old one is $h_1 h(a)h(b)/h(u)$, with $a+b=u+v$. Dropping exclusions other than the two old endpoints only adds positive operators. Translation by $-y$ thus gives $M(u)/h(u)$. Insertion after the last site $x$ has ratio $h_1 h(x-j)$ and gives $B$. Averaging over reversal of the shorter path bounds the total by $B+\sum_r M(v_r)/(2h(v_r))$ using inversion symmetry. The resulting lower bound per path is
$$
 U/2+4c_U-4-B+\sum_r
 \frac{(U+8c_U)h(v_r)-2(Kh)(v_r)-K(v_r)-M(v_r)}{2h(v_r)} .
$$
This proves sufficiency of (4). The [remaining argument](certificate.md) certifies these inequalities for every torus.

## 3. Several excess charges

Let $V=|\Lambda|$, $E_0(N)$ be the ground energy in the $N$-electron sector and $Q=\sum_i(n_i-1)$. For every integer $-V\le q\le V$ and $U\ge14.7$ we have
$$
 E_0(V+q)-E_0(V)\ge |q|\,[0.41+0.48(U-14.7)] .
 \tag{9}
$$
We prove this directly for $q>0$. No convexity assumption on $E_0(N)$ is needed. The case $q=0$ is an equality, and particle-hole conjugation handles negative $q$.

**Path families.** Each matching of a configuration $D$ leaves $q$ doubles unused. Two ordered matchings give an unordered family $\mathcal P$ of $q$ disjoint oriented paths. Start at every double unused by the first matching and follow the same rule as in Section 2. Injectivity prevents mergers and loops on these paths. If both matchings omit a double, its path has a single vertex. All remaining vertices carrying a double or hole form a neutral background $C$. Conversely the oriented paths fix the two matchings along them. An arbitrary ordered pair of background matchings completes the construction uniquely. In particular
$$
 Z(D)^2=\sum_{\mathcal P\subset D} W(\mathcal P) Z(C)^2,\qquad
 W(\mathcal P)=\prod_{\pi\in\mathcal P} w(\pi).
$$
Each family occurs once, with no permutation factor. Localize with $\sqrt{W(\mathcal P)}Z(C)/Z(D)$ and use $\Psi_D/Z(D)$ as before.

**Local costs.** In the localization error a hop to a single site relabels one vertex of the second matching. If that vertex belongs to the background, the term cancels as a common family. Otherwise exactly one path is touched. For pair creation, extending the first matching by the new edge puts that edge either in the background, which cancels, or on exactly one path. Removing its two vertices from the path leaves at least its initial double. In the inverse operation one chooses a path and an odd step or its terminal site. The initial doubles distinguish these choices even if several paths are singletons.

Thus every surviving term is indexed by a family with one distinguished path. Its coefficient from Section 2 is multiplied by the product of the other path weights. The move and reversal involutions operate on the distinguished path alone, preserving that product. For an insertion the other paths impose extra exclusions which can be discarded in the positive operator upper bounds $M,B$. Summing over the choice of distinguished path therefore gives the sum of the individual costs in Section 2.

**Bonds between paths.** Apply (2) to the union of the path vertex sets. Besides the individual vacancy estimates this incurs a loss $c_U$ per bond joining two different paths. Retain the blocked-hop subtraction on these bonds when estimating the hop sum. Each has four ratios, all at least $c$, since neither destination is a consecutive vertex of the moving path. The half-sum is at least $2c\ge c_U$. Thus these bonds cover their own loss while (5) still applies within each path. The lower bound is the sum of $q$ single-path bounds, proving (9).

Consequently every ground state of $H-\nu Q$ is at half filling throughout $|\nu|<0.41+0.48(U-14.7)$, with $\nu$ the chemical-potential shift from the convention of the problem.

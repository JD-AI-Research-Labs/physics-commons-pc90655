# A finite test for the pair-insertion costs

This file certifies (4) of [the proof](proof.md). The use of a periodic sum with a polynomial tail follows [Bai, Sections 6–7](https://github.com/wwwbxy123/physics-commons-solutions/blob/f72d3ec20b1bf0b321b42b3743d83406d168f73a/pc-90655/PROOF.md). We work directly with the common denominator and combine the two directed contributions to a bond before choosing how much to charge to each of its ends.

## 1. Splitting bonds between stars

For nonnegative weights $w_i$ on bonds with a common central site and distinct leaves, one has
$$
 \Big\|\sum_i 2w_i P_i\Big\|
 \le\lambda_{\max}\big(\operatorname{diag}(w)+\sqrt w\sqrt w^{\,T}\big)
 \le\sum_i w_i+\max_i w_i .
 \tag{6}
$$
Indeed stack the operators $\sqrt{2w_i}P_i$ as a column. The product with its adjoint in the other order has diagonal block norms at most $2w_i$ and off-diagonal norms at most $\sqrt{w_i w_j}$. On three singly occupied sites $P_i P_j P_i=P_i/4$ by contracting the two normalized singlets. Other local occupancies can only set the product to zero. Bounding the block quadratic form by the matrix on the vector of component norms proves (6).

To bound a sum of singlet terms on a graph, split each undirected weight $W_{ij}$ between its two ends. We use $D_i=\max_j W_{ij}$ and put $W_{ij}D_i/(D_i+D_j)$ at $i$ for every positive weight. Apply the first bound of (6) on each star and sum. This rule allows an edge with a smaller competing bond at one end to contribute mostly to the other star. The bound also holds when these integer-lattice stars are projected onto the torus. The four leaves of each individual star remain distinct for $L\ge4$. Different stars may overlap.

For clarity, the following calculations use the norm bound in (6) even when the displayed coefficients have been rounded **up**. Positive-semidefinite ordering permits that replacement. In particular we may choose the split using the rounded weights.

## 2. Passing from the torus to the plane

Set $R=72$, $R_0=180$, $\varepsilon=3\cdot 10^{-8}$ and take $H$ zero outside $|x|_\infty\le R$ and at zero. On the box, [weights.txt](weights.txt) specifies $10^{18}H(x)$ by rows $x=(i,j)$, $i=0,\ldots,R$, $j=0,\ldots,i$, with sign and permutation symmetry. Set
$$
 \widetilde\psi(x)=(1+|x|^2/R_0^2)^{-2},\qquad
 \psi(x)=\mathbf1_{x\ne0}\widetilde\psi(x),\qquad
 h_\infty=H+\varepsilon\psi,\qquad h_*=h_\infty(1,0),
$$
using Euclidean $|x|$. Define $h$ on the torus by summing $h_\infty$ over all lifts of each nonzero site, and setting $h(0)=0$.

Write $\ell=(R_0/(R_0-1))^2$, $p=1/\ell$ and $\Lambda(a)=\ell^{\lceil |a|\rceil}$. The gradient of $\log\widetilde\psi$ has norm at most $2/R_0$, so $\widetilde\psi(x-a)\le\Lambda(a)\widetilde\psi(x)$. The inequality $h_\infty(a-v)\ge c h_\infty(a)$ for $a\notin\{0,v\}$ is checked on the support box and follows outside from $p\ge c$. Summing gives the torus inequality. Two useful estimates are
$$
 \sum_{x\in\mathbb Z^2}\widetilde\psi(x)\le B_1=\tfrac{22}{7}R_0^2\ell,\qquad
 (\widetilde\psi*\widetilde\psi)(x)\le16 B_1\widetilde\psi(x).
$$
For the first, integrate over the unit squares using the shift bound and $\int_{\mathbb R^2}\widetilde\psi=\pi R_0^2$. For the second, writing $x=a+b$ gives $\widetilde\psi(x)^{-1}\le8(\widetilde\psi(a)^{-1}+\widetilde\psi(b)^{-1})$ by squaring $1+|x|^2/R_0^2\le2(1+|a|^2/R_0^2+1+|b|^2/R_0^2)$. Also
$$
 2 K\widetilde\psi\le(8+96\ell/R_0^2)\widetilde\psi
$$
for the plane adjacency sum. In fact each pure second derivative is at most $24\widetilde\psi/R_0^2$, so the centered second differences in the two coordinates have the same bound times $\ell$ by integrating over shifts of length at most one.

In (3) both $s$ terms are nonnegative on the torus, so replace $h_1$ in the denominator by $h_*\le h_1$. For any term write $m(a,v)=1+K(a-v)$, using the corresponding lattice. The denominator in the internal sum has the form
$$
 A+h_*(m(a,v)y/x+m(b,v)y'/x'),\qquad A=1-2c h_*>0,
$$
where $x=h(a), y=h(a-v), x'=h(b), y'=h(b-v)$. Its numerator is $xx'$. Split $x,y$ into contributions from each lift and from $H,\varepsilon\psi$ separately, and do the same for $x',y'$. Convexity of the reciprocal gives an **upper** bound by summing the same expression over all pairs of components. Indeed use independent probabilities $x_i/x,x'_j/x'$ in Jensen's inequality, discarding any $y_i$ with $x_i=0$ first, which decreases the denominator. One may decrease each torus $m$ to its value on the lift. The same argument applies to the endpoint with the second ratio replaced by one.

Each pair of lifts gives a displacement $u=a+b-v$ lifting the torus displacement. Enlarge the domain to all lattice terms with $a,b\notin\{0,v\}$, using positive operators on sites reduced modulo $L$. For the endpoint only $a$ occurs. The linear part $2Kh+K$ is likewise bounded by the sum of the lifted expressions, since the forced zero of $h$ can only decrease the adjacency sum. It remains to obtain a bound for each nonzero lifted $u$ separately. All series converge by positivity of $A$ and summability.

## 3. Separating the tails

For a fixed $k>0$ define
$$
 T_k(a,v)=\frac{H(a)}{A+h_*(k+m(a,v)H(a-v)/H(a))}
$$
when $H(a)>0$ and $a\ne v$, zero otherwise. For an array $d$ use
$$
 \mathcal S(d)=\sum_a\left(\sum_v d(a,v)+\max_v d(a,v)\right).
$$
The endpoint cost is bounded by
$$
 B\le\mathcal S(T_1)+\frac{5\varepsilon B_1}{1+h_*(1+p-2c)}
 \tag{7}
$$
by the second bound of (6), since tail ratios are at least $p$. For the internal sum, one compact and one tail factor give, for compact argument $a$, the bound $\varepsilon\widetilde\psi(u)\Lambda(a-v) T_p(a,v)$ using $b=u-a+v$. For fixed $a$, these bonds form a star at $u-a$. The reverse choice has the same bound with a star at the other end. For two tail factors we use $\chi=(1+2h_*(p-c))^{-1}$. A star centered at $b$ has each of its at most four weights bounded by $\varepsilon^2\chi\ell\widetilde\psi(b)\widetilde\psi(u-b)$. Thus the total including the linear tail costs at most $(C_1+\varepsilon C_2)\varepsilon\widetilde\psi(u)$, where
$$
 C_1=8+96\ell/R_0^2+2\mathcal S\big(\Lambda(a-v)T_p(a,v)\big),\qquad
 C_2=80 B_1\ell\chi.
$$
Write $\eta=U_0+8c-C_1-\varepsilon C_2$.

## 4. Integer verification of the compact part

For $a=u-b+v$ each directed weight of the compact part is
$$
 \frac{H(b)H(a)}{d(b,v)+d(a,v)},\qquad
 d(b,v)=\tfrac12-c h_*+ h_* m(b,v)H(b-v)/H(b).
$$
Use only positive numerators with $a,b\notin\{0,v\}$. Combine the weight for $(b,v)$ with the reverse one for $(b-v,-v)$ and apply Section 1. Denote the computed upper bound by $M_0(u)$. Every nonzero weight has $|u|_\infty\le2R+1$. The last condition is
$$
 2(KH)(u)+K(u)+M_0(u)\le
 (U_0+8c)H(u)+\eta\varepsilon\widetilde\psi(u)
 \tag{8}
$$
for $u\ne0$. Indeed this controls the compact terms and absorbs the tail estimate. Outside the box of radius $2R+1$ it follows from $\eta>0$. By symmetry one octant suffices.

[stars.cpp](stars.cpp) uses unsigned integers in units $10^{-18}$. For the negative part of $d$ it rounds $c(H(1,0)+\varepsilon)$ up. For the positive addition it uses $H(1,0)$ in place of $h_*$ and rounds down, capping the added term at one. Thus both denominators are bounded from below. Each bond and each allocated share is rounded up. For $u=(X,Y)$ both endpoints of any contributing bond lie in $[X-R-1,R+1]\times[Y-R-1,R+1]$. The code includes both boundary layers even when only one orientation is present.

For the first bound in (6) write $s=\sum w_i$, $m=\max w_i$. A zero or single-term star has cost $2s$. Otherwise the largest eigenvalue $\lambda>m$ solves $\sum_i w_i/(\lambda-w_i)=1$ by the rank-one formula. Hence
$$
 \lambda=s+\frac{\sum_i w_i q_i(\lambda)}{\sum_i q_i(\lambda)},\qquad q_i(t)=w_i/(t-w_i).
$$
The right side is nonincreasing for $t>m$, since increasing $t$ reduces the relative weights of larger $w_i$. Starting from $s+m$, four substitutions alternating lower and upper rounding give an upper bound. The code uses floor and floor plus one on the $q_i$ at scale $2^{34}$, in opposite directions in numerator and denominator. All operations are integer. Input weights are at most $0.1$, each $d$ lower bound exceeds $0.4$, and each undirected weight is below $0.026$. The per-star sums fit in 64 bits and products and accumulated star costs in 128 bits. The code also checks bounds on the scaled $q_i$, quotients and final sums.

[verify.py](verify.py) compiles and runs the integer calculation and checks the remaining inequalities with rational arithmetic, rounding the positive summands of $\mathcal S$ up after grouping by orbit. The [saved output](check_output.txt) gives $\eta\ge0.338923$ and a maximum of at most $0.270952$ for the excess in (8) divided by $\varepsilon\widetilde\psi(u)$ before the allowance. The bound in (7) is at most $3.193061$. This proves (4) and hence (1).

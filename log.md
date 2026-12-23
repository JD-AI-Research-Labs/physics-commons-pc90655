# PC-90655 work log · 23 December 2026

## Scope and sources

The [proposal by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/5003) and [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90655) ask for two one-particle costs of at least $0.1t$ at $U=12t$ for all sufficiently large even square tori, with an explicit size threshold. Review is by experts. The value in a stronger intermediate result is to narrow the interval between a provable many-body gap and the requested coupling without a volume extrapolation.

Read [Tarun Grover, arXiv:2612.19847](https://arxiv.org/abs/2612.19847) for the Hamiltonian and graph bound, and [Xinyi Bai, #5421](https://github.com/OpenRSI-Foundation/physics-commons/issues/5421) with its [pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/f72d3ec20b1bf0b321b42b3743d83406d168f73a/pc-90655/PROOF.md). Bai obtains a gap for $U\ge15.2t$. Our derivation follows Bai for the matching construction, blocked-hop estimate and periodization. We change the vacancy bound and the treatment of pair insertion. At $U=15.2t$ the present linear bound gives $0.65t$ per charge compared with Bai's $0.61t$. Bai's slope is larger. The main gain here is extension to $14.7t\le U<15.2t$.

## Construction and discarded shortcuts

The operator trial state at one vacancy gives a computable second moment because one-hop and two-hop supports are disjoint. For the insertion cost, separating the two ratios in the denominator loses information. Keeping them together permits a direct estimate of the full undirected bond weight before splitting it between stars. We used the largest incident weight to choose each site's share.

To generate a trial table we iterated the first inequality of (4) as an equality in floating point on boxes. For an approximate compact cost $M_0$ the update used
$$
 H_{\rm new}(u)=\frac{2(KH)(u)+K(u)+M_0(u)}{14.695+8(0.064)},\qquad u\ne0 .
$$
We tested small boxes, then iterated on a box of radius 58 and continued on radius 72 after extension by zero. The search used four substitutions for each nontrivial star and omitted bonds unless both orientations had positive compact numerators. The resulting 2,701 entries were rounded to units of $10^{-18}$. The fixed point search is only a way of finding weights. The exact [table](weights.txt) is the witness used by the verifier.

## Review and corrections

1. **Boundary check.** A first calculation inherited the search restriction on both orientations. A numerator may remain positive even when a neighbouring compact value vanishes just outside the box. We corrected the verifier to include both boundary layers and test the two directions separately. We repeated the complete integer calculation and used a tail amplitude of $3\cdot10^{-8}$ to increase the margin.
2. **Cross-checks.** The integer calculation passed Clang's undefined-behaviour and integer sanitizers. A separate NumPy calculation constructed the compact weights with the unrounded denominators and diagonalized the star matrices at 12 test displacements, including $(73,0)$, $(145,0)$, $(145,144)$ and a reflected axis. Every sampled sum lay below the certified upper bound. These floating-point tests only checked for implementation mistakes.
3. **Single-charge review.** Rechecked the charge sectors, vacancy moment and derivative, the matching identities for moves and insertions, the blocked terms, singlet norms, lift and tail bounds, all rounding directions and the agreement of the files. Reproduced [the output](check_output.txt) using the [README command](README.md) with Python 3.9.6 and Apple Clang 21. The certified charge cost at the threshold exceeds $0.4129t$. The stated bound rounds this down to $0.41t$. No further error found in this pass.
4. **Extension and full review.** Grover's result includes every integer charge, whereas Bai's statement concerns one added or removed electron. We extended the localization to unordered path families. A separate exact enumeration on seven labelled sites with weights $h(i,j)=1+(i-j)^2$ for distinct sites checked the matching identity on all 897 positive-charge configurations, together with 8,316 charge moves and 4,032 pair deletions. The enumeration was a diagnostic for multiplicities. Section 3 gives the general proof. We checked singleton paths, the fully doubled lattice, reversal of one path within a family, bonds joining different paths and the chemical-potential interval. We repeated the complete single-charge review and reproduced the unchanged certificate. No further error found.

The next obstruction is the nonlinear cost of adding a pair along a long path. This construction does not certify $U=12t$ or any of the requested milestones.

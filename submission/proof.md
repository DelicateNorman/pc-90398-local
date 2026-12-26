# Sharp local powers for two cubic strain scans

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90398 / 19 December 2026 / Equal solver contributions

## 1. Results

Use the fixed experiment of [PC-90398](https://github.com/OpenRSI-Foundation/physics-commons/issues/3438). Let $P,Q$ be real traceless symmetric three-by-three matrices in the closed Frobenius unit ball. The 24 proper signed permutations $G$ act by conjugation. Set
$$
\begin{aligned}
 L_a(P;z)&=\frac1{24}\sum_{g\in G}
   \frac1{1+(z-a^TgPg^Ta/(a^Ta))^2},\\
 E(P,Q)&=\max_{a=(1,1,1),(1,3,6)}\sup_{|z|\le2}|L_a(P;z)-L_a(Q;z)|,\\
 d(P,Q)&=\min_{g\in G}\|P-gQg^T\|_F,\qquad
 s=\max(\|P\|_F,\|Q\|_F).
\end{aligned}
$$
The exponent for two varying tensors near a reference can differ from the exponent for comparing with that reference alone. We determine both, and the exact dependence on the larger signal scale in a family of global bounds.

**Theorem 1.** For real $\alpha>0$, $\beta\in\mathbb R$, a constant independent of the two tensors gives
$$
 s^\beta d(P,Q)^\alpha\le C E(P,Q)\quad(s>0)
 \quad\Longleftrightarrow\quad
 \boxed{\alpha\ge4,\qquad\alpha+\beta\ge9}.
$$
In particular $s^5d^4\le CE$. On every region $s\ge\eta$ with $0<\eta<1$ the sharp uniform inverse Hölder exponent is $1/4$.

**Prior results and dependence.** Our [proposal note](https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/proof.md) gave $d^8\le C_\eta E$ away from zero and a ninth-order obstruction at zero. [Qian and Yu, #3528](https://github.com/OpenRSI-Foundation/physics-commons/issues/3528) proved the sharp global ninth power via $s^3d^6\le CE$. We use their invariant estimate, reviewed in [#3538](https://github.com/OpenRSI-Foundation/physics-commons/issues/3538), and replace the final lifting step. We make no claim to the first global ninth-power proof. The improvement is significant when $d/s$ is small.

\newpage

## 2. The local classification

Write $p_i=P_{ii}$, $q=(2P_{23},2P_{31},2P_{12})$. The action is a simultaneous permutation of $p,q$ and an arbitrary even sign change of $q$. Indeed the induced signs are products of two axis signs and exhaust the four even triples; negating the spatial matrix can always correct its determinant. The metric before orbit minimization uses squared norm
$$
                    \|p\|_2^2+\tfrac12\|q\|_2^2 .
$$

Fix a reference $P_0$. Define $r$ as the number of zeros among its three $q_i$ and $m$ as the largest multiplicity among its three signatures
$$
                         (p_i,q_i^2).
$$
Define the **pair power** to be the least $k>0$ for which $d(P,Q)^k\le C E(P,Q)$ for all pairs in some neighborhood of the reference, relative to the ball. The **fixed-reference power** instead imposes $Q=P_0$. Equivalently one can work in neighborhoods of the orbit, by invariance under separate group actions. The inverse exponents are reciprocals of these powers.

**Theorem 2.** The pair power at the origin is 9. At any nonzero reference it is given by this table. A dash denotes an impossible combination.

| Zeros $r$ | $m=1$ | $m=2$ | $m=3$ |
|:---|:---:|:---:|:---:|
| 0 | 1 | 2 | 3 |
| 1 | 1 | 2 | — |
| 2 | 2 | 3 | — |
| 3 | 3 | 4 | — |

The fixed-reference power is 1 in the two cells with pair power 1, and 2 everywhere else, **including the origin**.

The worst nonzero pair power occurs at a diagonal tensor with two equal diagonal entries. In contrast, three coincident signatures away from zero require nonzero off-diagonal components of equal magnitude and zero diagonal. There the pair power is 3. The proof uses no separation of measured spectral lines and does not assume that each line can be identified across the two scans.

\newpage

## 3. Matching the signatures

**Input from #3528.** Use the notation
$$
\begin{aligned}
 c&=\tfrac13\sum q_i^2,\quad z_i=q_i^2-c,\quad W=\prod q_i,\\
 A&=\tfrac16\sum p_i^2,\quad C=\tfrac16\sum z_i^2,\quad U=\prod p_i,\\
 V&=\tfrac13\sum p_i z_i,\qquad
 L=\tfrac13\sum p_i^2 z_i,\qquad D=\tfrac13\sum p_i z_i^2.
\end{aligned}
$$
By [Qian and Yu, §§1–2](https://github.com/QingyunQian/OpenProblemHunter/blob/a08a9a0a39f65cb2b406affed41487200d0dbec8/problems/PC-090398-strain-moments/proof.md), on $s=1$ the differences of these eight real numbers are bounded by a fixed multiple of the maximum discrepancy of the unnormalized center power sums of orders 2–4 for [111] and 2–9 for [136]. Each such discrepancy before normalization is $O(E)$ by their §1 or [our original note, §3](https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/proof.md). In particular this concerns center sums, not moments of the Lorentzian tails. We take the invariant estimate as an external lemma. A second check of the polynomial exclusions is in [our review #3538](https://github.com/OpenRSI-Foundation/physics-commons/issues/3538).

For $s\ge\eta>0$ all eight differences are thus $O_\eta(E)$: divide both tensors by $s$, bound the normalized center discrepancies by a constant times $s^{-9}E$, and undo the common scaling of the homogeneous invariants.


**One complex cubic.** Put $\xi_i=p_i+\mathrm i z_i$ and $K=\prod z_i=W^2-c^3+3c C$. The roots $\xi_i$ sum to zero and satisfy
$$
  \sum \xi_i^2=6(A-C)+6\mathrm i V,\qquad
  \prod\xi_i=U-3D+\mathrm i(3L-K).
$$
The second identity follows by taking one third of the sum of cubes. Thus the monic cubic with these roots has coefficients Lipschitz in the data on every $s\ge\eta$. This avoids choosing a real projection.

Near a nonzero reference take disjoint disks around its different roots, with radii small compared to their mutual separations. By continuity each disk retains its multiplicity even along the segment interpolating the two sets of coefficients, provided both tensors are close enough. In a disk of multiplicity $j$ every interpolated root is within $O(E^{1/j})$ of some initial root there: the initial polynomial has size $O(E)$ and every factor outside the cluster is bounded below. The union of the resulting $j$ small disks has components of diameter $O(E^{1/j})$ with constant total multiplicities by continuity. Match roots within each component. When $E=0$ use exact roots. Thus one common permutation matches $p_i$ and $q_i^2$ to $O(E^{1/j})$ within each reference cluster, and to $O(E)$ for every singleton.

\newpage

## 4. Lifting signs and collisions

We prove the upper bounds in Theorem 2. All estimates are local at a fixed nonzero reference, except the separate argument at zero. Write $\delta=E(P,Q)$ and suppose $\delta\le1$. Permutations below only interchange indices with the same reference signature after the cluster identification.

**At most one zero.** Fix signs of the nonzero reference components consistently. If none vanishes, the reference sign product stays constant, so after matching, signs can be aligned by an even sign change. Taking square roots on the nonzero components is Lipschitz. For one zero, choose the signs of the two large components first. The remaining signed coordinate is $W$ divided by their product, which stays bounded away from zero. Thus $d=O(\delta^{1/m})$ in both cases.

**Two zeros, distinct signatures.** The squared components are Lipschitz, so the two small magnitudes match to $O(\delta^{1/2})$. Fix the sign of the large coordinate. If the other signs cannot be matched, either a zero allows a free sign or the two product signs differ. In the latter case both products are $O(\delta)$. At least one small coordinate then has size $O(\delta^{1/2})$, and its match also has this size. Leave any mismatch there.

**Two zeros, repeated signature.** Take the small coordinates first, and give the third the same nonzero sign on both sides. Its signature is simple. Put
$$
          a=p_1-p_2,\qquad b=q_1+q_2,\qquad f=q_1-q_2 .
$$
The swap of 1 and 2 and the simultaneous sign change of $q_1,q_2$ act on $(a,b,f)$ by $(-,+,-)$ and $(+,-,-)$. They generate precisely the even sign changes. The remaining coordinates $p_3,q_3$ match to $O(\delta)$.

All three squares and the product $abf$ differ by $O(\delta)$:
$$
\begin{aligned}
 a^2&=12A-3p_3^2,\qquad b^2,f^2=3c-q_3^2\ \pm 2W/q_3,\\
 abf&=(p_1-p_2)(z_1-z_2)=6V-3p_3z_3 .
\end{aligned}
$$
The three magnitudes match to $O(\delta^{1/2})$. Opposite product signs force a component of size $O(\delta^{1/3})$ with a match of the same order; place the remaining sign mismatch there. A zero again gives a free choice. Inverting the linear change of coordinates proves $d=O(\delta^{1/3})$.

\newpage

**Three zeros.** The diagonal is nonzero. With three distinct diagonal entries the root bound gives $O(\delta)$ for each square. The same even-sign argument applied directly to $q$ gives $O(\delta^{1/3})$ for the distance. With two equal diagonal entries we get $O(\delta^{1/2})$ for squares in the double cluster, hence $O(\delta^{1/4})$ for the magnitudes. A parity discrepancy can still be placed on a pair with both magnitudes $O(\delta^{1/4})$: one side has a component of order at most $\delta^{1/3}$ and matching costs at most order $\delta^{1/4}$.

**Fixed reference.** Write now $\delta=E(P,P_0)$. The two power-one cells already give Lipschitz control. In all other nonzero cases the following gives $O(\delta^{1/2})$.

- If every signature is simple, all $p_i$ and $q_i^2$ match to $O(\delta)$.
- For a double signature the two $p_i$ and $q_i^2$ in it match to $O(\delta^{1/2})$. For a double cluster at zero off-diagonal entries one can do better for their squares: $q_1^2+q_2^2=3c-q_3^2$ is $O(\delta)$ because the third signature is simple and the sum vanishes at the reference.
- At a triple signature the reference has zero diagonal and equal nonzero magnitudes. Both $A$ and $C$ are $O(\delta)$, giving $O(\delta^{1/2})$ control of $p$ and $z$.

Take square roots on the nonzero components with a bounded Lipschitz constant. When a reference component is zero it absorbs a sign correction if needed. At the origin the two second moments suffice globally: the unnormalized sums divided by 24 are $3c$ and $2018A+369c$, and $\|P\|_F^2=6A+3c/2$. This gives $\|P\|_F^2\lesssim E(P,0)$.

**Sharpness with one argument fixed.** At a repeated signature one can permute equal signatures and restore the original signs by an even change. A diagonal perturbation antisymmetric on the swapped pair reverses under this symmetry. With at least two zero components one can instead flip those two and perturb one of them. At zero use the same sign flip. In each case a nonzero perturbation $hT$ has no first-order effect. Its distance to the reference orbit is of order $h$, since the orbit is finite. The perturbation is orthogonal to $P_0$ in the Frobenius product. On the unit boundary multiply the perturbed tensor by $1-O(h^2)$ to stay inside the ball, changing the profiles by only $O(h^2)$. Thus no power below two works in these cases. In a power-one cell a radial perturbation gives sharpness by smoothness.

\newpage

## 5. Sharpness with two varying arguments

The examples below take perturbations $P_0+hT_1$ and $P_0+hT_2$. Their distance is comparable to $h$ if the stabilizer of $P_0$ does not identify the two directions: the other group elements give a positive limiting distance. At the unit boundary multiply **both** tensors by $(1+Bh)^{-1}$ for any fixed $B$ larger than both direction norms. The same comparisons of Taylor coefficients apply at the common scaled reference, which has the same symmetries. Derivatives of either profile are uniformly bounded to every fixed order on the needed compact sets, including all $|z|\le2$. Hence agreement of the invariant Taylor polynomials through degree $j-1$ gives discrepancy $O(h^j)$.

For powers one and two the fixed-reference tests already suffice. We give the higher cases separately.

**Triple signature, no zeros.** Here $p=0$. Every permutation can be accompanied by signs restoring $q$. Vary only the diagonal along $(1,1,-2)$ and its negative. These directions are not permutations of one another. The linear symmetric polynomial vanishes and all quadratic terms agree under negation. This forces power at least three.

**Double signature, two zeros.** Use $(a,b,f)$ from §4 with third entries fixed. The full stabilizer on the perturbations is the even sign group described there: the third entry cannot move or change sign. Compare directions $(1,1,1)$ and $(1,1,-1)$. No even flip identifies them. Invariant terms of degree less than three are generated by constants and squares and thus agree.

**Distinct signatures, three zeros.** Vary only $q$ in the same two directions. Distinct diagonal entries prohibit every nonidentity permutation in the stabilizer, leaving exactly even sign changes. This again forces power at least three.


**Double signature, three zeros.** Take $p=(a_0,a_0,-2a_0)$ with $a_0\ne0$, and vary $q$ in the two directions
$$
                     (5,0,0),\qquad(3,4,0).
$$
These have equal squared length and are not related by signed permutations. On the plane $q_3=0$ the stabilizer acts by independent sign changes of $q_1,q_2$ and their swap. Thus the only invariant terms through degree three are a constant and a multiple of $q_1^2+q_2^2$. Both profiles agree to order three. This forces power at least four and proves sharpness even at a fixed nonzero diagonal scale. In particular this example is a pairwise obstruction, not a perturbation compared solely with the unperturbed diagonal.

\newpage

## 6. Uniform scaling and endpoint checks

The pair claim at zero follows from [#3528](https://github.com/OpenRSI-Foundation/physics-commons/issues/3528) for sufficiency and the ninth-order example in [the proposal note, §§10–12](https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/proof.md) for necessity. There are fixed inequivalent $A_0,B_0$ with $d(hA_0,hB_0)\asymp h$ and $E(hA_0,hB_0)\asymp h^9$ as $h\downarrow0$. This finishes Theorem 2.

To obtain the **weighted** bound we must scale the center data, not the nonlinear line profiles. Let $e$ be the maximum center power-sum discrepancy used in §3. First,
$$
                     d(P,Q)^4\lesssim e(P,Q)\qquad(s=1).
 \tag{7}
$$
Indeed the local upper estimates in §§3–4 use only $e$ and hold with $e$ in place of $E$. If (7) failed there would be pairs with $e\to0$ by boundedness of $d$. Take a convergent subsequence. At its limit the eight invariants agree by the normalized estimate, so the cubic gives a common permutation matching the diagonal entries and squared off-diagonal components exactly. The product $W$ resolves sign parity, with a free sign at a zero. The limits are therefore equivalent and nonzero. Align the limits by a single group action and apply the local estimates to the subsequence, a contradiction.

For arbitrary $s>0$ divide both tensors by $s$. Since the measured centers scale linearly, the normalized discrepancy is at most $s^{-9}e(P,Q)$. Therefore (7) gives
$$
             s^5d(P,Q)^4\lesssim e(P,Q)\lesssim E(P,Q) .
$$
For $\alpha\ge4$ use $d\le2s$. The remaining factor $s^{\alpha+\beta-9}$ is bounded by one if $\alpha+\beta\ge9$. Conversely the double-signature diagonal example forces $\alpha\ge4$ since there $s$ stays bounded away from zero. The ninth-order example forces $\alpha+\beta\ge9$. This proves Theorem 1.


**Scope and reproduction.** The group and line shapes are the model in #3438. For context see [Radkevich et al.](https://arxiv.org/pdf/2612.18905v2) on strain in nuclear clock materials and [Balan and Tsoukanis](https://arxiv.org/pdf/2308.11784v4) on orbit measurement before broadening. We do not identify microscopic sites. The [exact checks](https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/submission/witness.py) test orbit inequivalence, Taylor cancellations at repeated centers and the coordinate identities independently for representative cases. Theorem 1 is uniform. In Theorem 2 the powers are shared within each listed type, but the local constants and neighborhoods may depend on the reference tensor. See the [guide](https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/README.md) for the two external mathematical inputs and the [output](https://github.com/DelicateNorman/pc-90398-local/blob/8ded2e23eabeefb48565122b41b801cf137d1891/check_output.txt) for diagnostics.

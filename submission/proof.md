# A two-message protocol and a projective obstruction for maximally entangled ququart triples

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Physics Commons PC-90339, December 2026.

## 1. Results and message convention

Write the three inputs as $(I\otimes U_i)\Phi_4$, where $\Phi_4=\tfrac12\sum_{a=1}^4 |aa\rangle$ and the $U_i$ are unitary with $\operatorname{tr}(U_i^*U_j)=0$ for $i\ne j$. Common input and output unitaries and individual phases do not affect distinguishability. We can normalize $U_0=I$ by left multiplication. A message is a finite outcome sent to the other party. In a two-message protocol Alice sends, Bob replies and Alice reads out locally, or the parties reverse. No final broadcast is counted.

**Theorem 1.** If the normalized triple has a common invariant complex two-plane, two messages suffice. In fact the only case in this class that can require feedback is equivalent to Nathanson's two-block example [1]. It does require feedback for the nonreal relative phases specified in §2.

**Theorem 2.** There is a nonempty relatively open set of triples for which **no two-message protocol starting with a projective measurement** works, in either direction. This includes projective measurements of arbitrary ranks on the original four-dimensional space. On the normalized space of pairs $(U_1,U_2)\in U(4)^2$, even without this open-set restriction the subset admitting a rank-$(2,2)$ projective start has real dimension at most 25, compared to a 26-dimensional smooth patch of admissible pairs.

We also give an exact test for a rank-two first branch, and a geometric characterization for two complementary branches. This distinguishes the projective obstruction from a general impossibility theorem. A projective measurement here means that the **effects** on the original input space are orthogonal projections. General POVMs, including projective dilations using local ancillas, are allowed in [the problem][Q] and remain open. The second measurement is unrestricted even in our negative result.

**Branch convention.** For an initial effect $E^T$, we may assume the positive square root is applied and the sender keeps the whole local output: retaining any private environment only helps, and a single purified operation differs by a local isometry on the support. The three unnormalized coefficient matrices on this branch are $T_i=U_i\sqrt E$ up to a common factor. All nonzero initial effects occur for all inputs. Perfect discrimination requires orthogonal branch states, hence

$$
                    \operatorname{tr}(E U_i^*U_j)=0\quad(i\ne j). \tag{1}
$$

Indeed a measurement separating pure states with certainty makes them eigenvectors with different eigenvalues of a correct-label effect. Below we identify the sender's support with its conjugate as appropriate for these coefficient matrices; the receiver's supports are $\operatorname{ran} T_i$. Switching the initiator transposes the encodings.

\newpage

## 2. A common two-plane

Proof of Theorem 1. By unitarity the orthogonal complement is invariant too. After rephasing write

$$
 U_i=A_i\oplus z_i B_i,\quad A_i,B_i\in SU(2),\quad |z_i|=1.
$$

Group the $z_i$ modulo sign, absorbing signs into $B_i$. For each $i<j$ write

$$
 A_i^*A_j=a_{ij}I+i\,v_{ij}\cdot\sigma,\qquad
 B_i^*B_j=b_{ij}I+i\,w_{ij}\cdot\sigma
$$

with real coefficients, Pauli matrices $\sigma=(X,Y,Z)$ and $a_{ij}^2+|v_{ij}|^2=b_{ij}^2+|w_{ij}|^2=1$. Orthogonality says $a_{ij}+\bar z_i z_j b_{ij}=0$.

**One group.** Take all $z_i$ equal. The $3\times3$ matrices $V,W$ with rows $v_{ij},w_{ij}$ have equal Frobenius norm, since $a_{ij}=-b_{ij}$. There exist real unit vectors $x,y$ with $Vx+Wy=0$. If both matrices are singular, use kernels. Otherwise, say $W$ is invertible. The smallest and largest singular values of $W^{-1}V$ bracket 1: if all were strictly larger or all strictly smaller, the identity
$\|V\|_F^2=\operatorname{tr}(W(W^{-1}V)(W^{-1}V)^T W^T)$ would contradict equality of norms. Choose $x$ attaining norm one under this map, then $y=-W^{-1}Vx$.

**Two groups.** Index the common group by 0 and 1 with $z_0=z_1$. All cross-group scalar coefficients vanish since the phase ratio is nonreal. The two cross-group rows in the first block are perpendicular to $v_{01}$: $A_0^*A_2$ and $A_1^*A_2=(A_0^*A_1)^*(A_0^*A_2)$ both have zero scalar part, and the second vector part is a linear combination of the first and its cross product with $v_{01}$. The same applies in the second block. If $|v_{01}|=|w_{01}|>0$, take unit $x,y$ along $v_{01},-w_{01}$. If both vanish, choose each direction perpendicular to both of its cross-group rows.

In both cases choose qubit bases with Bloch vectors $\pm x$ and $\pm y$, say $e_\pm,f_\pm$. Measure the conjugates of the four orthonormal vectors $(e_s\oplus t f_s)/\sqrt2$ for $s,t=\pm1$. Each has zero expectation for every $U_i^*U_j$, $i\ne j$, by the preceding cancellations. The receiver can thus distinguish the three orthogonal vectors after one message.

**Three groups.** Each block separately consists of three trace-orthogonal unitaries. Normalize the first to identity. The other two are $i$ times perpendicular Pauli directions in each block; independent block conjugations rotate these ordered axes to $X,Z$. After rephasing, the triple is $I,\ \operatorname{diag}(1,\alpha)\otimes X,\ \operatorname{diag}(1,\beta)\otimes Z$ with $\alpha,\beta,\bar\alpha\beta$ all nonreal.

\newpage

## 3. Counting the feedback and testing a branch

Here is Nathanson's elimination [1, Appendix A] with explicit timing. Conjugation by a Pauli in the second block can flip either sign independently. Arrange $0\in\operatorname{conv}\{1,\alpha,\beta\}$ by choosing signs: a nontrivial real dependence of the three planar vectors has no zero coefficient, and signs make all coefficients positive. Write the resulting phases as $z_i$ and convex weights as $p_i$.

Alice measures the block bit in the $X$ basis and sends its sign $s$. For hypothesis $i$, Bob's block vector is $v_i=(1,s z_i)^T/\sqrt2$, independent of the remaining Bell factor. Bob uses effects $2p_i(I-v_i v_i^*)$, summing to identity by the convex relation. Outcome $i$ eliminates that label. Before replying he also measures his remaining qubit in a basis with zero diagonal for the relative Pauli of the other two labels (up to a phase). Combining the two Bob outcomes into one reply leaves Alice two orthogonal choices for final readout. Thus there are only **two** messages.

No rank-one effect satisfies (1): write its vector as $u\oplus v$. The three equations, after removal of common phases, set each of the $X,Z,Y$ expectations on $u$ plus a nonreal multiple of that on $v$ equal to zero. Thus each qubit has zero Bloch vector even before normalization, forcing both vectors to vanish. The transposed triple is the same. A one-way protocol would allow rank-one refinement of the sender's effects by measuring the retained space and appending the outcome, since with no reply the other party already distinguishes the labels. This proves Theorem 1. $\square$

**Lemma (rank-two branch).** Suppose $\operatorname{rank} E=2$ and (1) holds. One reply followed by local readout suffices on that branch if and only if there exist

$$
 B_i\ge0,\qquad \sum_i B_i=I,\qquad B_i S_i=0,\quad
 S_i=\operatorname{ran} T_i. \tag{2}
$$

Here $B_i S_i=0$ means annihilation of the entire plane. Thus a small positive-matrix feasibility test suffices.

**Proof.** Refine the replying party's effects into rank-one pieces. An output on Alice's side for a refined outcome is supported within that for its parent by positivity, so perfect discrimination is preserved. Up to complex conjugation the vectors are $T_i^*v$ for effect $vv^*$. At most two orthogonal nonzero vectors fit in the retained dimension. Group each effect by any eliminated hypothesis to obtain (2).

Conversely, for $\{i,j,h\}=\{0,1,2\}$ the matrix $B_i^{1/2}T_jT_h^*B_i^{1/2}$ has trace zero: in the sum over effects, the other two traces vanish by annihilation, and the total vanishes by (1). Any traceless complex matrix has an orthonormal basis with diagonal zero. Indeed in dimension two choose a Bloch axis perpendicular to the two traceless Hermitian parts. More generally the numerical range is convex: between two unit-vector expectations compress to their span, where the image of the Bloch sphere in the complex plane is a filled ellipse, possibly degenerate, because the linear part has a kernel. Thus the average diagonal value zero is attained, and induction on the orthogonal complement finishes. Use the hollow basis $v$ on the support of $B_i$, omitting zero effects. The effects $B_i^{1/2}vv^*B_i^{1/2}$ give the required refinement into outcomes leaving orthogonal vectors. $\square$

\newpage

## 4. Complementary branches force two qubit triples

For an initial split $P^T,(I-P)^T$ of ranks two and two put $S_i=U_i\operatorname{ran}P$. The other branch has planes $S_i^\perp$.

**Lemma.** If both triples admit (2), there is an orthogonal decomposition $\mathbb C^4=H\oplus K$ into two-planes such that

$$
 S_i=L_i\oplus M_i,\qquad L_i\subset H,\quad M_i\subset K
$$

with complex lines on both sides. In each summand the three line Bloch vectors have zero in their convex hull. Conversely these geometric conditions give both exclusion measurements. With (1) they exactly characterize a successful split.

**Intersecting planes.** Suppose a unit $x$ belongs to $S_0\cap S_1$. Then $B_2 x=x$ and $x\perp S_2$. Take a unit $y\in S_0^\perp\cap S_1^\perp$, possible by dimension. The other exclusion implies $y\in S_2$. Thus $\operatorname{span}(x,y)$ and its orthogonal complement work, including when two planes coincide.

**Pairwise transverse planes.** Choose an invertible matrix $F=[F_0\ F_1]$ so that the three frames $F_0,F_1,F_0+F_1$ span $S_0,S_1,S_2$. This is possible because projection of $S_2$ along either summand of $S_0\dotplus S_1$ onto the other is bijective. A common right change on the two frames gives $F_0^*F_0=I$. Pull (2) back by congruence with $F$. The terms for 0 and 1 have only one diagonal block each; the term for 2 annihilates $(v,v)$ for all $v$, so has blocks $C,-C,-C,C$ with $C$ Hermitian positive semidefinite. Hence

$$
 G=F^*F=\begin{pmatrix} I&-C\\-C&D\end{pmatrix}.
$$

Now use the dual frame $F^{-*}=[R_0\ R_1]$. The planes complementary to $S_1,S_0,S_2$ have frames $R_0,R_1,R_0-R_1$. The same calculation, with a minus sign on the second frame, forces the off-diagonal block of $G^{-1}$ to be Hermitian. By block inversion this block is $C(D-C^2)^{-1}$ with positive definite Schur complement. Thus $C,D$ commute, with no invertibility assumption on $C$. In a common eigenbasis $e,f$, the planes spanned by $F_0e,F_1e$ and by $F_0f,F_1f$ are orthogonal and have the asserted line intersections.

**Convex condition.** Compress each $B_i$ to either summand: the effects there are multiples of the respective orthogonal line projections. Summing to identity is equivalent to the weights summing to two and the weighted Bloch vectors summing to zero. Conversely use twice the convex weights times those projections, separately on the two summands, and take the direct sums. Reversing all Bloch vectors works for the complementary branch. $\square$

In particular each triple of directions lies on a great circle, also in the antipodal cases.

\newpage

## 5. Counting the possible projective starts

We bound the **real** dimension of the normalized pairs $(U_1,U_2)$ admitting the split. We count smooth local parameters; finite choices and countably many coordinate charts are harmless. More precisely the images have Hausdorff dimension at most the parameter count, by local Lipschitz continuity on compact subcharts. This method needs no independence assumption about polynomial equations.

Choose $P$ (8 real parameters for a complex two-plane in four dimensions). Given $S_0=\operatorname{ran}P$, choose $H$ by a line in $S_0$ and a line in $S_0^\perp$ (4 real parameters). Then $K=H^\perp$. In each summand the first Bloch direction is fixed. Choose a great circle through it and two angles on that circle, so both triples together cost at most 6. This gives **18** parameters so far.

For a pair $i,j$ write $\alpha,\beta$ for the magnitudes of the line overlaps in $H,K$. They are the same for the orthogonal lines. Call a pair blank if $\alpha=\beta=0$. If both magnitudes agree for every pair, the inner products of the Bloch vectors in the two triples agree, since the squared overlap is $(1+n\cdot n')/2$. Their angular parameters relative to the first direction agree up to signs, so the 6 above can be reduced to 4. If there are at least two blank pairs, every direction is fixed up to sign relative to the first, so the 6 can be replaced by zero.

**Remaining frame freedoms.** Fix unit line representatives separately on the two branches. On $\operatorname{ran}P$ a gate is specified by a two-by-two unitary $A_i$ from an input basis to its two output representatives. The complementary branch has its own two-by-two unitary. For label 0 both are fixed, so at most 16 real parameters remain in total before (1). On either branch the equation for an edge $ij$ is

$$
       \operatorname{tr}\big(\operatorname{diag}(c_1,c_2) A_j A_i^*\big)=0,
         \qquad |c_1|=\alpha,\quad |c_2|=\beta, \tag{3}
$$

where the $c$'s are the actual line overlaps on that branch. The complementary trace equation follows by subtraction from full trace orthogonality.

For any two edges forming a tree, the relative matrices along them are independent unitary coordinates, obtained by traversing the tree from label 0. A unitary has diagonal entries $e^{it}z,e^{it}\bar z$ after factoring out phase, with $|z|^2+|w|^2=1$ in the usual $SU(2)$ coordinates. If $\alpha\ne\beta$, (3) forces $z=0$, a cost of two real parameters. At a nonblank equal-magnitude edge it restricts $z$ to a real line through zero, costing one. These counts hold also as the overlaps vary: the real line has a smooth local choice of direction from the phase ratio. Both costs apply independently on both branches.

\newpage

## 6. The cases in the count

**Unequal overlap magnitudes somewhere.** Three directions on a great circle containing zero in their convex hull have minor pair angles summing to $2\pi$. Indeed no successive circular gap exceeds $\pi$, so the three gaps are the three minor angles, also for an antipodal pair or repetitions. Thus the two angle lists cannot differ on just one edge. Choose two unequal edges as the tree. Their relative matrices are anti-diagonal in the line frames. The product giving the third is diagonal, so the third edge cannot also have unequal magnitudes.

If this last edge is blank, each circle has a prescribed antipodal pair; this saves one angular parameter on each. The total is at most $18-2+16-8=24$. If it is nonblank, (3) on the last diagonal unitary fixes its ratio of diagonal phases. Each anti-diagonal edge had two free phases; their product's diagonal phase ratio varies freely with any one of the four. This saves another parameter on each branch, giving $18+16-8-2=24$.

**Equal magnitudes throughout.** Here we can eliminate redundant choices of the splitting summands. The two Bloch triples have the same Gram matrix and span at most two real dimensions. An isometry between their spans extends to an orientation-preserving rotation in three dimensions (choose the sign on a normal). A unitary between the qubit spaces realizes it, since $\exp(-it\,n\cdot\sigma/2)$ gives rotation by $t$ around $n$ by Pauli multiplication. In aligned qubit coordinates the two line triples therefore coincide. The great circle through the first line can be taken to consist of real lines in these coordinates. Concretely, diagonalize the first projection and adjust the phase of the second basis vector to put the circle in the real Bloch meridian.

Combining the two initial basis vectors in the summands, and likewise their perpendiculars, gives a single unitary $J:S_0\to S_0^\perp$ such that

$$
 S_i=\{\cos(t_i)v+\sin(t_i)Jv:v\in S_0\},\qquad t_0=0. \tag{4}
$$

Thus after $P$ we need only four parameters for $J$ and at most two angles. Use the frames (4) and their perpendiculars (shift all angles by $\pi/2$); overlap matrices on each branch are scalar, $\cos(t_i-t_j)I$.

With no blank edge the two variable unitaries per branch are trace-orthogonal to identity and each other. They cost five real parameters: two phases and two perpendicular unit Pauli axes (two parameters for the first axis and one for the second). The total is $8+4+2+10=24$. With one blank edge there is only one free angle in (4) and the two other edges cost at least one constraint each on each branch, giving $8+4+1+12=25$. With two blank edges $S_1,S_2$ are fixed by $P$, so $J$ is unnecessary; one nonblank edge remains and the total is $8+14=22$. Three blank edges are impossible. This proves the bound 25 in all cases.

\newpage

## 7. An open obstruction to all projective starts

Use the normalized example of §2 with $\alpha=i,\ \beta=(3+4i)/5$, a specialization of [1]. By §3 no unit vector gives all three expectations zero, for either initiator. This property persists in a neighborhood by compactness of the unit sphere.

The three complex trace conditions on $U,V$ (the two variable gates) have six independent real differentials here. To check, vary $U$ by $U\exp(itH)$, taking $H$ equal to $X$ in either of its two diagonal blocks and zero elsewhere. The changes of $\operatorname{tr}U$ are $2i,2i\alpha$ and those of $\operatorname{tr}(U^*V)$ vanish. Use $Z$ in the corresponding variations of $V$ to obtain $2i,2i\beta$ for its trace alone. Varying $U$ with $Y$ in one block gives for the last trace a nonzero real factor and that same factor times $\bar\alpha\beta$, leaving both individual traces unchanged. All three phase tests are nonreal. The implicit function theorem gives a real $32-6=26$ dimensional smooth patch.

Every projective start on this patch must be of ranks $(2,2)$ or the trivial one-outcome start, since rank one is impossible by (1). A trivial start reduces to one-way from the other party, already excluded. The split locus has dimension at most 25 by §§4–6; transposition gives the same bound for the opposite direction. Moreover each split locus is closed: the equations (1), (2) for the two branches, with the rank-two projector and both exclusion POVMs as variables, are closed conditions on compact sets. Projecting the solution set onto the unitaries preserves compactness. The union of the two closed loci cannot cover a smooth patch of dimension 26. Its complement there is relatively open and nonempty. This proves Theorem 2.

**A qualification about classical outcomes.** For a projective first measurement we allow arbitrary implementations of its effects. Private refinements are covered by keeping the whole purified output. If an orthogonal outcome is further communicated it counts as part of the first message, and our projective restriction is on the resulting effects. A private random choice among complete projective protocols cannot avoid the obstruction: perfect average success forces perfect success almost surely for all three labels simultaneously. The count does not apply to arbitrary nonorthogonal effects. In particular it does not exclude a first measurement consisting of three or more nonorthogonal rank-two effects, or higher-rank filters.

**Why the branch criterion matters.** The two-message restriction imposes exclusion in a rank-two branch. With an extra message the ququart measurement need not eliminate a label at all. Thus the obstruction is consistent with the three-message proposal of Abdul-Hadi [2] and does not rely on accepting or rejecting that proposal.

\newpage

## 8. A test on the proposed three-message construction

For three qubit-to-ququart isometries $T_i$ with orthogonal states, the rank-two branch lemma applies verbatim (take these $T_i$ directly). Suppose the three output planes are invariant under an antiunitary squaring to $-I$. In this case (2) is equivalent to

$$
                    I=\sum_i \lambda_i (I-T_iT_i^*),\qquad \lambda_i\ge0. \tag{5}
$$

Indeed average each effect with its antiunitary transform. A Hermitian operator on an invariant complex two-plane fixed by this transform is scalar there: an eigenvector and its antiunitary image are orthogonal eigenvectors with the same eigenvalue. Sufficiency is immediate.

For the explicit branch example in [2, §5], write $c=3/5,s=4/5$, and denote $iZ,iY,iX$ by $\mathbf i,\mathbf j,\mathbf k$, respectively. The isometries in two block rows are

$$
 (I,0)^T,\qquad (c\mathbf i,sI)^T,\qquad
 (c\mathbf j,s(c\mathbf i+s\mathbf k))^T
$$

where the notation means vertical stacking without transposing individual blocks. They intertwine $\mathbf j$ followed by conjugation on the input with its direct sum on the output. Their three projectors have top-right blocks $0,cs\mathbf i,cs(c\mathbf k-s\mathbf i)$, so in (5) the last two coefficients would be zero and the first projection alone cannot span the identity. One reply from ququart to qubit followed by qubit readout is impossible here. This is a statement about that continuation, not about all starts for a particular triple of four-by-four gates. The additional exchange of [2] is not contradicted.

**Checks.** Companion script exact.py uses rational complex arithmetic. It verifies the six-direction determinant $-768/25$ in the order $U_X,V_Z,U_Y$ (two blocks each, paired real and imaginary rows). It also checks the full derivative, the two no-rank-one tests and an elimination POVM, and compares the inverse cross block with commutation on 75 transverse block examples. For the above three projectors the linear system expressing identity as a sum of three arbitrary Hermitian effects supported on the complements has coefficient rank 12 and augmented rank 13, independently confirming impossibility. Script protocol.py checks three groups of 100 examples, including by constructing a hollow basis via a real nullspace instead of the singular-value argument. No numerical optimization or assumption of generic success enters the proofs.

**Prior work.** Nathanson's example and its elimination are inputs to Theorem 1, not new claims. Lim's large-dimension result [3] and our related bound for $d\ge140$ [4] do not yield this four-dimensional protocol or the obstruction. Our use of the worked example of [2] does not certify that paper's full result.

1. M. Nathanson, [Three maximally entangled states can require two-way local operations and classical communications for local discrimination](https://arxiv.org/abs/1310.4220v3), §III B and Appendix A.
2. N. Abdul-Hadi, [Three classical messages suffice to distinguish three orthogonal maximally entangled ququart states](https://github.com/nazeeh111/open-mathematics/blob/a74b35411980e7a84a0ff5a30eed9ea5ec312ae7/problems/12-locc-triples/paper/main.pdf), especially §§2.4, 5.
3. Y. Lim, [Polynomial separation between one-way and two-way LOCC in discrimination of maximally entangled states](https://arxiv.org/abs/2610.04288), Theorem 1.
4. X. Zhang and Z. Cui, [PC-90312, #3127](https://github.com/OpenRSI-Foundation/physics-commons/issues/3127).

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, checks and writing. Shared supervision and computing resources.

[Q]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3088

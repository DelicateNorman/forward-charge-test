# A charge test for forward lepton scattering

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Research note for review, 18 December 2026.

## 1. What would detect a failure of coherence?

In QED consider a lepton scattered through a small angle while a photon drawn from its beam initiates a hard collision. If long-distance interactions see only the neutral photon, changing the charge sign of the beam lepton cannot change the leading contribution in this channel. The question is whether this prediction survives a veto resolving the beam radiation.

Hager and Schwienbacher [1, Fig. 4 and pp. 4–5] give a specific reason for concern: a light-by-light subgraph could transfer momentum between three charged eikonals and a measured lepton through an off-shell Glauber photon. Their observation identifies a region, not a gauge-invariant remainder in the exclusive rate. The later two-loop analysis [2] distinguishes genuine Glauber terms from limits of collinear Wilson lines. Earlier results [3–6] also distinguish amplitude effects, real soft currents and cross-section contributions.

We propose a particular **full-rate** test motivated by [1]. We specify a charge polynomial, three hard jets, a tagged forward lepton, and a path of small nonzero masses. There is no separation of graphs into Glauber and non-Glauber sets in the definition. The calculation at stake is a coefficient of order $\alpha^8$ in the rate. Relative to the $\gamma B$ hard three-particle tree rate of order $\alpha^3$, this is five extra powers. It is four orders beyond the first $AB$ rate in these bins. It is not a five-loop amplitude with all particles held fixed.

**Results below.** We reduce the charge projection to one- versus two-insertion matrix elements, give an exact finite interpolation, and derive a null prediction for a specified class of factorized descriptions. We bound the forward tree interference, including hard pair production, and the angular size of a restricted class of soft interferences. A separate exact spin calculation checks how a nonzero tree charge asymmetry can still be power suppressed. None of these calculations decides the full order-eight coefficient.

The observable, charge test and simultaneous limit are new choices. Our question is narrower than whether *any* exclusive observable violates factorization in massless QED. A negative result for this test would not exclude that broader possibility.

\newpage

## 2. Precise family of rates

Use pure vector QED with stable Dirac fields $A,B,C_1,\ldots,C_N$. The $C_i$ have separate conserved flavors and identical couplings. In units of $e>0$ the particle charges are $a,b,c$ for $A,B,C_i$ respectively. Both incident particles are particles, not antiparticles. At fixed center-of-mass energy $Q$, scatter an unpolarized $A$ along $+\hat z$ on an unpolarized $B$ along $-\hat z$. Set all pole masses to $m=Q\lambda^6$, $0<\lambda\ll1$. Use on-shell QED with $\alpha=e^2/(4\pi)$ defined in the Thomson limit. Units have $\hbar=c_{\rm light}=1$. Take the regulator for soft divergences away after real and virtual terms are combined at fixed $\lambda$. The path in masses is part of the problem.

For all outgoing particles, including every photon, let $E_i$ be energy and $\mathbf v_i=\mathbf p_i/E_i$. Use the dimensionful event shape
$$
  \mathcal T_3=\min_{\hat n_1,\hat n_2,\hat n_3\in S^2}
       \sum_i E_i \min_{\hat n\in\{\hat z,-\hat z,\hat n_1,\hat n_2,\hat n_3\}}
                      (1-\hat n\cdot\mathbf v_i).
$$
It uses geometric three-jettiness with two beam axes [4,7]. We minimize over final axes and keep the massive energies. The minimum exists; no choice between tied minimizing axes enters the test.

Choose three closed angular caps on $S^2$, with positive pairwise gaps and positive distance from both beams. Use fixed smooth functions $0\le g_j\le1$ of velocity supported in $|\mathbf v|>9/10$ and directions in the respective caps. Additional fixed bounded smooth velocity functions $g_j$ are allowed, finitely many in all. Put
$$
                        Y_j=Q^{-1}\sum_i E_i g_j(\mathbf v_i).
$$
The functions, caps and all weights below are independent of $\lambda$, the charges and $N$. No measurement distinguishes the $C$ copies or the charges of untagged particles.

\newpage

## 3. Tag, limit and a nonempty bin

For every final $A$ particle with positive longitudinal momentum, set
$$
          z=2E_A'/Q,\qquad \mathbf r=\mathbf v'_{A,\perp}/\lambda,
          \qquad t=\mathcal T_3/(Q\lambda^2) .
$$
An event is weighted by the sum of $W(z,\mathbf r,t,Y_1,\ldots,Y_s)$ over these tags. Use fixed nonnegative $C^\infty$ functions compactly supported in
$$
 \frac13<z<\frac23,\quad 1<|\mathbf r|<\frac32,\quad
           \frac1{20}<t<\frac35,\qquad Y_1,Y_2,Y_3>\frac1{10}.
$$
The sum is understood as zero for no eligible tag. Massive charges avoid massless identified-particle singularities at fixed $\lambda$. Adding a photon of energy $E$ at fixed remaining momenta changes $\mathcal T_3$ by at most $2E$ even at an axis tie and changes each $Y_j$ by $O(E/Q)$. The tag sign cut is separated from zero longitudinal momentum on the support at small $\lambda$. The measurement has the necessary soft continuity; the test does not assume the massless bare-lepton rate is collinear safe.

Let $\Sigma$ be $Q^2$ times the weighted cross section, including every final state and all counterterms. Define
$$
     C[W,g](\lambda)=[\alpha^8\,a^3 b^9 c^4 N]\,\Sigma .
$$
**Open question:** is there one fixed allowed choice such that $\limsup_{\lambda\downarrow0}|C[W,g](\lambda)|>0$? The limsup can be infinite. No positive result is inferred from the presence of a given region in one integral. A negative answer means $o(1)$ for every allowed test.

To check support, take $z=1/2$, $|\mathbf r|=6/5$. At $\lambda=0$ the remaining three energies can each be $Q/4$, with polar cosine $-1/3$ and azimuths $120^\circ$ apart. These momenta supply total spatial momentum $-Q\hat z/4$. For small $\lambda>0$ the recoil is timelike. In its rest frame take an equilateral triangle of equal spatial magnitudes with energies summing to the recoil mass, then boost back, continuously from the limiting configuration. This works for any assignment of masses zero or $m$ to the three particles. With narrow caps and unit plateaus, all three $Y_j$ exceed the cut. The tag uses the beam axis; each hard particle can have its own axis. Hence $t\to z|\mathbf r|^2/4=9/50$. These strict inequalities give a patch of positive phase volume.

\newpage

## 4. The charge polynomial and the first selection rule

Work at fixed $\lambda$ with the infrared regulator in place, expand the renormalized rate at fixed pole masses and then remove the regulator in the summed coefficients. Every order $\alpha^j$ has homogeneous charge degree $2j$. To see this, label every QED interaction by $e$ times its flavor charge. For counterterms use the perturbative expansion of the renormalization conditions: recursive subtractions carry the charges of the subgraphs they replace. A charge counterterm at a vertex includes the original coupling, and wave-function factors are expanded, not kept as ratios. This is ordinary charge bookkeeping as in [8], here with replica flavors and tagged radiation.

Every nonzero amplitude uses at least one vertex on each incoming flavor line. Without it an incoming particle would be a disconnected spectator with unchanged momentum. A single on-shell particle of mass $m$ cannot make the three hard caps by decay. Disconnected forward terms are also excluded. Thus the rate has at least two powers of each of $a,b$. Closed $A$ loops cannot supply a single power, and external leg corrections on $A$ start with two additional $A$ vertices. These statements also hold for counterterms after the same bookkeeping.

It follows that in the $a^3$ coefficient:

1. There is exactly one open $A$ line on each side of the cut and no additional $A$ pair. A pair would require at least two open lines on **each** side and at least four couplings in total. A free spectator cannot evade this count.
2. The line from the $A$ beam to the tag has one vertex on one side and two on the other. No closed $A$ loop enters. The coefficient is the real interference of these two sets of amplitudes, including the reversed ordering of the sides. This is true to every order in the bath couplings.
3. On the one-vertex side the transfer $q=P-P'$ is a single virtual photon momentum from the tagged beam. It cannot be a free final photon: $q^2=2m^2-2P\cdot P'<0$ for different future timelike momenta of equal mass. For $P$ the incoming $A$ momentum and $P'$ its tag,
$$
                   q^2=-Q^2 z|\mathbf r|^2\lambda^2/4
                                      +O(Q^2\lambda^4).
$$
The coefficient is bounded away from zero on the support. On the two-vertex side one photon can instead go directly into the final state. Dropping those real terms changes the test.

\newpage

## 5. Exact bath reduction

The $a^3$ projection can be made **before** expanding in the couplings of the remaining species. Here is an operator prescription including the single real-photon alternative. Use $\mathcal B_\mu$ for the photon field in the bath containing $B,C_1,\ldots,C_N$ and no dynamical $A$ loops. Use free external $A$ spinors and write $J_A^\mu=:\bar A\gamma^\mu A:$. In a regulated Dyson expansion about this bath, with the interaction $-e a J_A\cdot\mathcal B$, the two amplitude coefficients for bath final state $X$ are

$$
 \begin{aligned}
 M_1(X)&=(-ie)\int d^4x\,\langle P'|J_A^\mu(x)|P\rangle
                \langle X|\mathcal B_\mu(x)|B_{\rm in}\rangle,\\
 M_2(X)&=\frac{(-ie)^2}{2}\int d^4x\,d^4y\,
      \langle P'|T J_A^\mu(x) J_A^\nu(y)|P\rangle
      \langle X|T\mathcal B_\mu(x)\mathcal B_\nu(y)|B_{\rm in}\rangle .
 \end{aligned}
$$
Strip the same overall momentum delta and amplitude convention in both lines. Products of matrix elements denote ordinary in-out time-ordered insertions with the indicated bath interactions included, vacuum normalized. Equivalently use bare fields and coupling first, then renormalize. In the renormalized convention the Ward identity cancels the photon-field and charge factors in $e_0\mathcal B_0$ (with the dimensional scale factor understood); the $A$ field and vertex renormalizations relative to tree start at $a^2$. Terms not on the open $A$ line multiply $\delta(P'-P)$ or vanish by charge conjugation. The two orderings along the external line are both included. No extra symmetry factor is to be inserted after the displayed integrals.

The desired rate before the remaining projections uses $2\operatorname{Re}(M_1^*M_2)$ for each $X$ with the usual phase space, flux, spin sum/average, statistics factors and weight. This follows by collecting $a,a^2$ in the interaction expansion since the disconnected constant term has no support here. In $M_2$, retain contributions in which one field creates an external photon and the other interacts. The term with **both** free has no support by §4. Bath interactions, including radiation on the one-insertion side interfering with direct emission on the other, need no additional prescription.

This is an exact reduction in tagged-beam interactions, not a reduction in the total perturbative order. All the difficult charge correlations can still occur in the two bath field correlators.

\newpage

## 6. Ward check and flavor multiplicity

With metric $(+---)$ write the photon momenta leaving the tag line as $k,l$, $k+l=P-P'$. Up to common factors the two-insertion tensor on this line is
$$
 T^{\mu\nu}=\bar u(P')\left[
       \gamma^\nu S(P-k)\gamma^\mu+\gamma^\mu S(P-l)\gamma^\nu
                  \right]u(P),\qquad S(p)=(\not p-m)^{-1}.
$$
Both contractions vanish. For $k_\mu$, use $\not k=S^{-1}(P)-S^{-1}(P-k)$ in the first term, and $\not k=S^{-1}(P-l)-S^{-1}(P')$ in the second. The surviving terms are opposite one-current matrix elements. Interchange the two labels for $l_\nu$. The one-current identity uses $\not q=\not P-\not P'$. The identities hold before taking the small-angle limit, for unequal virtualities too. They are identities of Feynman boundary values, not rules for dropping pole terms in individual orderings.


In the cut rate each $C$ flavor index runs around a closed chain, sewing external lines by the final-state sum. Indeed, use an ordered sum over momenta and flavor labels with the factorials for the total numbers of $C$ particles and antiparticles. This gives exactly the usual factorials at each fixed flavor occupation. Every vertex preserves that index and the measurement and propagators are independent of it. A closed chain contributes $N$ including when Pauli exchange changes the sewing. An uncut one-vertex loop vanishes. Any chain crossing the cut needs vertices on both sides. Thus degree $2k$ in $c$ gives a polynomial in $N$ of degree at most $k$, with no constant for $k>0$. Odd degrees vanish by changing all the $C$ fields to their charge conjugates, since no incoming $C$ is present and the measurement is blind to the distinction.

In particular $[Nc^4]$ retains one chain with four couplings in the expanded bookkeeping. It drops the product of two independent flavor sums. It need not drop a photon contracted within the chain, nor select only virtual states: connected corrections to the two-point function, counterterms and cut pairs remain possible. The sign-odd projection concerns a measurable coefficient, not a purported separate value of Fig. 4.

For a hard three-jet rate beginning with $\gamma B\to B B\bar B$, the two hard trees carry $b^6$, and collinear emission from the $A$ line on both sides gives $a^2$. A loop of the $C$ species with four attachments, one to $A$ and three to hard $B$ legs, then supplies $Nc^4 a b^3$. This places the candidate mechanism at precisely the selected degree. Other allowed channels, including $B\gamma\gamma$ and $BC\bar C$, are not subtracted.

\newpage

## 7. A finite charge filter

Write $P(a,b,c,N)=[\alpha^8]\Sigma$. The target can be obtained without symbolic charge labels. Set $b=1$ and for positive $s$ and nonnegative $t$ use
$$
       D_N(s,t)=\frac{P(\sqrt s,1,\sqrt t,N)-P(-\sqrt s,1,\sqrt t,N)}
                                  {2s^{3/2}} .
$$
By §4 and §6 every odd term has at least $a^3 b^3$, since the remaining $c$ power is even and the total is 16. Thus $D_N$ is a polynomial of **total** degree at most five. We need $d_N=[s^0 t^2]D_N$, which has the form $N d+N^2 d'$ by §6. The answer is $d=2d_1-d_2/2$.

For a concrete rational prescription use the 21 triangular nodes
$$
        s_i=(i+1)^2,\qquad t_j=j^2,\qquad i,j\ge0,\quad i+j\le5 .
$$
They are unisolvent by the triangular Newton basis
$$
       \prod_{\ell<i}(s-s_\ell)\prod_{\ell<j}(t-t_\ell).
$$
At every earlier node in total-degree order, or different node at the same degree, at least one factor vanishes. The diagonal factors are all nonzero. One can therefore take the coefficient by solving the transpose moment system once. The 6 nodes with $t_j=0$ need only one multiplicity since the neutral copies decouple. This gives at most $2(6+2\cdot15)=72$ evaluations of order-eight rates with integer charges, including signs.

All cancellations are at fixed $\lambda$ and fixed kinematics, before any asymptotic extrapolation. Each evaluation denotes a perturbative coefficient, not the full measured rate at a finite coupling. Equivalently one can check gauge independence coefficient by coefficient: a gauge-parameter change leaving all integer-charge rates invariant also leaves the projection invariant. This argument does not assign gauge independence to a single method-of-regions integral.

The accompanying rational filter checks every allowed monomial, even ones not necessarily realized by QED graphs. A separate bivariate Newton calculation and the replica polynomial check its output. Of the 72 evaluations only 64 have nonzero weight. The interpolation uses no assumption of factorization.

\newpage

## 8. A precise null prediction

Here is the restricted coherence hypothesis tested by §3. At any fixed perturbative order discard powers that are $o(1)$ on the specified path. Suppose the leading description factors through one active parton per beam, with collinear factors confined to their own beam, and with the soft and hard functions seeing each beam only through its active particle. In particular assume:

- in the $A$ direction the incoming charge and the charge of co-moving final particles are combined by ordinary crossing and charge conservation;
- all spectator dependence on that beam is in an autonomous spin density for the splitting, with no Wilson line from any other direction;
- the remaining factors are ordinary QED matrix elements with no additional external $A$ lines in the channel with no other $A$ particle. Vacuum loops are allowed. The rate may include helicity interference, azimuths, recoil and convolutions with a common charge-independent measurement.

Then the selected coefficient is $o(1)$. Indeed §4 leaves no further $A$ charge in the rest of the event, and the tagged particle is collinear, carrying away all the incident $A$ flavor. The active particle must be a photon: independently conserved fermion numbers exclude a charged species, and there is no other neutral elementary active particle. Here the hypothesis includes the usual leading-power assignment of the energetic forward tag to the beam sector, rather than a separate hard final direction. A hard scattering accompanied by a collinear hard leg in the beam direction must first be reduced as such under the stated strict hypothesis.

The autonomous beam density for a photon active on both sides is even in $a$. For instance conjugate the non-$A$ fermions in that isolated factor, leave the $A$ spinor alone, and send the photon field to its negative. This maps $a$ to $-a$ with other couplings unchanged; charge-blind sums over other species are unchanged and the single-photon signs on the two sides cancel. Unobserved collinear photon signs cancel as well. Equivalently each amplitude with the same external photon count has the same $a$ parity when other species have only closed loops, and pair channels are mapped by conjugation. The rest can depend on virtual $A$ loops only through even powers. Multiplication and the kinematic convolutions preserve evenness. The signed filter annihilates this result.

This implication is one-way. A nonzero signal rules out that strict description for this family; it need not violate a more general description with correlated beam operators. A null signal would not prove general factorization. In particular the Wilson-line distinction of [1, (8)] is not assumed to commute away; it is precisely one of the ingredients excluded in the null model.

\newpage

## 9. A lower-order theorem: tree rates cannot give this signal

For the entire order-$\alpha^4$ rate in the same bins, the part cubic in $a$ is $O(\lambda)$, for fixed charges of the other species. This is an absolute bound after integration. The order-eight subtractions and the high-energy behavior of virtual functions play no role in this statement.

For a connected amplitude with $n$ elementary final particles and $\ell$ loops there are $n+2\ell$ cubic vertices. This follows from the valence sum and Euler relation, or by adding one power per extra external leg and two per loop. Count counterterms by their underlying order. An order-$j$ rate thus has $n+\ell_L+\ell_R=j$. The hard caps and tag require $n\ge4$, so at $j=4$ only four-particle tree squares occur. At $j=8$ one must allow $4\le n\le8$; using only four-particle states is not an order-eight computation.

With $n=4$ each cap contains one particle with energy at least $Q/10$. All three hard momenta are uniformly separated from both beams and one another. In the limiting kinematics take all momenta massless and look at the squared momentum through any internal tree edge. Each side of that edge has at least two external particles. If a side has no incoming particle, its invariant mass is bounded away from zero since any two outgoing particles have angular separation and energy bounds. Otherwise partition the final state into sets $J,J^c$ on the $A,B$ sides. Use $p^\pm=p^0\pm p^z$ and $P_J=\sum_{i\in J}p_i$. Then
$$
       (P-P_J)^2=-P_{J^c}^+P_J^- - |\mathbf P_{J,\perp}|^2 .
$$
Here both sets are nonempty. No outgoing particle is along the negative beam, so $P_{J^c}^+$ stays positive. The only possible small invariant is $J$ consisting solely of the tag. By compactness the same uniform lower bounds in hard units hold for the other propagator denominators at small $\lambda$, including the subtraction of $m^2$ for fermions.


The exceptional partition has the two external $A$ legs at a single vertex, with the exchanged photon on the internal edge. Thus it occurs only on the one-insertion side. In particular every two-insertion tree here has only hard denominators. The same statements hold termwise for different assignments in identical-particle amplitudes.

\newpage

## 10. Ward improvement and phase volume

In the tree with one insertion, write the amplitude as $J^\mu H_\mu/q^2$ up to the coupling and a common phase. The hard tree with an external photon current is bounded by §9 and obeys $q\cdot H=0$ after summing attachments at fixed charges. This is the tree Ward identity, also obtained by telescoping the differences of inverse fermion propagators along each line. Physical photon polarizations can be chosen bounded in a finite covering of the allowed angular patch. The hard current is bounded in ordinary components at fixed $Q$.

With spin average on the incident $A$, the spin trace is
$$
       L^{\mu\nu}=2(P^\mu P'^\nu+P^\nu P'^\mu
                       -(P\cdot P'-m^2)g^{\mu\nu}).
$$
Since $q=(1-z)P+O(\lambda Q)$ and $1-z$ is bounded below, $P\cdot H=P'\cdot H=O(\lambda)$ in fixed units. Also $P\cdot P'-m^2=-q^2/2=O(\lambda^2)$. Thus $L^{\mu\nu}H_\mu H_\nu^*=O(\lambda^2)$ rather than $O(1)$. It follows that the one-insertion amplitude has spin norm $O(1/\lambda)$ and its interference with the bounded two-insertion tree has size at most $O(1/\lambda)$ by Cauchy–Schwarz.

For the tag the invariant measure $d^3P'/(2E')$ in the allowed energy range and angular annulus costs $O(\lambda^2)$ in fixed units. The other three particles have bounded integrated phase space, uniformly in small masses, since the recoil invariant tends to $(1-z)Q^2$, bounded away from zero. One may for example decompose into two successive two-body phase spaces and integrate a bounded intermediate invariant interval. Flux and weights are bounded. This proves the $O(\lambda)$ result, including arbitrary fixed angular dependence in the scaled tag.

The proof does not assume that the tree interference itself vanishes. The annular spin norm of the one-insertion square can be of order one after integration. The distinction is tested by the examples below. At higher orders a second attachment can involve an integration over soft and nearly transverse momenta; the hard-denominator argument for the tree does not address that case.

\newpage

## 11. A real-soft control uniform in angle

Take a set of other hard charged directions uniformly separated from the $A$ beam, with bounded charges, and signed sum of charges zero, incoming with the opposite sign to outgoing. In the ordinary leading real-soft eikonal current remove the photon energy and sum over physical polarizations. For a photon in direction $\omega$ write
$$
 d_\omega(v)=\frac{v-(v\cdot\omega)\omega}{1-v\cdot\omega},\quad
 J_A=d_\omega(\mathbf v'_A)-d_\omega(\mathbf v_A),\quad
 J_H=\sum_j Q_j d_\omega(\mathbf v_j).
$$
We stripped the $A$ charge. For any bounded angular multiplier $F$,
$$
     \int_{S^2}|F(\omega) J_A\cdot J_H|\,d\omega
                \le C\|F\|_\infty\,\lambda(1+|\log\lambda|).
$$
This includes massless velocities by a limit, with the isolated singular directions omitted. In fact $|d_\omega(v)|\le C/\theta$ at angular separation $\theta$ from $v$, uniformly for $|v|\le1$, by $1-|v|\cos\theta\ge c\theta^2$ and the transverse numerator. Its sphere integral is therefore bounded.

In an $O(\lambda)$ cone containing both tag-line directions, $J_H$ is bounded and the two absolute angular integrals for $J_A$ cost $O(\lambda)$. In the remaining part of a fixed small beam cone, let $\theta$ be distance from the incident direction. Take the inner cone sufficiently large in units of $\lambda$. Direction changes give $O(\lambda/\theta^2)$ by differentiation, using that the derivative of the denominator in a unit angular direction is $O(\theta)$. Speed changes give $O(\lambda^{12}/\theta^3)$ since both speeds are $1-O(\lambda^{12})$. Integrating against $\sin\theta\,d\theta$ gives the asserted bound. Outside the fixed cone $J_A=O(\lambda)$ and the uniform integral bound for $J_H$ applies.

This is a bound on an eikonal **angular kernel**, so it persists against bounded weights and fixed powers of logarithms after an energy integration over a polynomially separated finite range with measure $dE/E$. It is not a uniform soft expansion of the full rate near a collinear pole. In particular it does not control space-like photons with transverse momentum of order $Q\lambda$ or other charged directions that also approach the beam.

\newpage

## 12. The first asymmetry is odd in the scaled tag angle

We sharpen §9 in two ways:

- If $W(z,-\mathbf r,t,Y)=W(z,\mathbf r,t,Y)$, the cubic-$a$ tree term is $O(\lambda^2)$.
- For a nonsymmetric allowed test, the **full** coefficient $[\alpha^4 a^3 b^3 c^2 N]\Sigma$ can equal $C_1\lambda+O(\lambda^2)$ with $C_1>0$. The charge and perturbative order here are lower than in §3.

For the first claim keep the three hard momenta in smooth coordinates on their recoil phase space. For example choose directions of the first and second and energy of the first; solve for energy of the second by imposing the on-shell condition of the third. At zero mass the derivative of the mass-shell equation is minus twice the dot product of the last momentum with the second unit null direction. It stays away from zero by hard separation. The remaining recoil and the measure are smooth there. Local charts and a partition of unity supported away from other singularities suffice. At zero tag angle the limiting charts are independent of $\mathbf r$; only the first-order transverse recoil is odd in $\mathbf r$.

After multiplication by $q^2$ the spin-summed tree interference is smooth in the tag transverse velocity, the masses and the hard coordinates. One may use spin traces and polarization sums, since each full charge coefficient respects the external photon Ward identities. By §10 this smooth numerator vanishes at zero transverse velocity and zero masses for every limiting hard point. Its first nonzero possible term is linear in $\lambda\mathbf r$. More explicitly the first derivative along the recoil family is linear in $\mathbf r$: tag energy is fixed, velocities have an odd first variation, and variations from the masses are $O(\lambda^6)$ or smaller.

For these configurations the three minimizing axes separate to the hard directions. Indeed aligning them there costs $O(Q\lambda^2)$; omitting a hard direction by a fixed angle costs a fixed fraction of $Q$. Thus each hard particle uses its own axis and the tag uses the positive beam. Consequently
$$
             t=z|\mathbf r|^2/4+O(\lambda^2).
$$
The leading tag phase element divided by $\lambda^2$ is independent of the transverse azimuth (use $d^2\mathbf v_\perp$ on the positive hemisphere). Together with §4, the order-$\lambda$ term in the rate is therefore odd in $\mathbf r$ except for the test. This proves the first claim by symmetric integration. The bounds are uniform on compact supports. Soft and collinear edges of the hard phase space have been removed by the three cap conditions at this order.

\newpage

## 13. An exact example after summing labels

At order four the monomial $a^3 b^3 c^2 N$ selects just $A B\to A B C_i\bar C_i$. In fact two powers of $c$ at tree level require a pair and exactly one pair vertex on each side. Thus each amplitude has a time-like photon producing the pair. There is one photon exchanged between the other two open lines. The pair photon comes from $B$ on one side and $A$ on the other. All orderings on the line carrying both photons must be included. This is unlike §3, where additional cut structures occur.

For a local coefficient calculation use massless kinematics, valid for the first transverse derivative by §12. Along the mass path the on-shell momenta in these charts change by $O(\lambda^{12})$ relative to the massless construction, and any explicit spin-trace mass correction starts no earlier than $O(\lambda^6)$. Set $Q=2$,
$$
 \begin{aligned}
 P&=(1,0,0,1),\qquad L=(1,0,0,-1),\qquad s=3\lambda/5,\\
 P'&=\tfrac12(1,\,2s/(1+s^2),\,0,\,(1-s^2)/(1+s^2)),\\
 G&=(5,4,0,-3)/10,\qquad n=(3,-2,2,-1),\qquad D=P+L-P'-G,\\
 H&=\frac{D^2 n}{2D\cdot n},\qquad F=D-H .
 \end{aligned}
$$
The limiting hard slots $(F,G,H)$ are
$$
    (2,0,-2,0)/5,\quad (5,4,0,-3)/10,\quad (3,-2,2,-1)/5.
$$
Their energy fractions are $1/5,1/4,3/10$ and their directions are distinct and away from both beams. At the limit $z=1/2$, $\mathbf r=(6/5,0)$, $t=9/50$. The path just fixes these limiting variables; $\mathbf r$ at nonzero $\lambda$ differs by $O(\lambda^2)$, irrelevant for this coefficient.

Let $I$ denote the spin-averaged interference (including the factor two), stripped of $e^8$ and the specified charges, before flux and phase space. For one ordering of the pair, the values of $\lim\lambda I$ from the three assignments of the outgoing $B$ to $F,G,H$ are respectively
$$
                    -100/3,\qquad 135/2,\qquad 65/6 .
$$
The next section gives the trace prescription. Exchanging $C_i$ and $\bar C_i$ leaves each answer unchanged. The sum over all six assignments is **90**. The signs matter: at $\lambda=1/10$, the exact finite-angle scaled sum is instead negative.

\newpage

## 14. Reproduction of the rational numbers

Use one assignment $(L',C,D')$ of the slots to $B,C_i,\bar C_i$. Put $q=P-P'$, $r=L-L'$, $k=C+D'=q+r$. For a line with incoming $p$ emitting momenta $u,v$ and ending at $p-u-v$ define
$$
 T^{ij}(p;u,v)=
     \gamma^j\frac{\not p-\not u}{(p-u)^2}\gamma^i+
     \gamma^i\frac{\not p-\not v}{(p-v)^2}\gamma^j .
$$
Write $T_A^{mn}=T^{mn}(P;-r,k)$, $T_B^{ij}=T^{ij}(L;-q,k)$ and use a bar for Dirac conjugation, reversing the order of the gamma string. With $s_i=g_{ii}$ for the diagonal metric and **explicit** index sums, the smooth numerator is
$$
 \begin{aligned}
 q^2 I={1\over 2 r^2 (k^2)^2}\!\sum_{i,j,m,n=0}^3
       &s_i s_j s_m s_n
        \operatorname{tr}(\not P'\gamma^i\not P\,\bar T_A^{mn})\\
       {}\times&\operatorname{tr}(\not L\gamma^m\not L' T_B^{ij})
        \operatorname{tr}(\not C\gamma^j\not D'\gamma^n).
 \end{aligned}
$$
The prefactor $1/2$ is $2/4$ from the interference and initial spin average. The last trace is symmetric under $C\leftrightarrow D'$. Both diagrams have the same fermion pairing and common overall phase; no identical-particle factor divides this final state.


For a short finite check set $\lambda^3=0$ in polynomial arithmetic, with inversion only of series having nonzero constant term. Divide out the photon denominator **after** evaluating the traces. In the order of slots in §13, the constants of $q^2I$ are zero and its linear coefficients are $24,-243/5,-39/5$. These divided by $[\lambda^2]q^2=-18/25$ give the numbers in §13. The files tree.py and pairs.py implement the formula with rational matrices; pairspin.py and spin.py evaluate each assignment using explicit complex spinors, without doing a symbolic spin trace.

**Passage to a rate.** Near the chosen configuration one hard momentum lies in each of three disjoint caps. Parametrize by the momenta in the caps, not by their flavor labels. The six assignments have the same positive phase measure because the three masses are equal. The spin-summed scaled interference extends continuously to the zero-angle scaled variables by §12. By strict positivity of its sum, take the caps and the $z,\mathbf r$ supports sufficiently small. To localize energies one can use functions equal to one on smaller caps and a second set of smooth functions equal to one on the supports of the first, with the second energy moments localized about the displayed fractions. At this order no other particle can enter.

\newpage

## 15. Sharpness and an independent photon control

Choose $W$ positive on a smaller neighborhood of the limiting point, with a plateau in $t$ about $9/50$. The hard recoil phase space has a smooth positive density in the coordinates of §12. Thus the integrated coefficient divided by $\lambda$ has a strictly positive limit. This proves the second claim in §12. No flavor assignment is chosen by the measurement. Charge signs and the factor $(4\pi)^4$ from $e^8$ do not insert a minus sign in the extracted coefficient. This is a sharp example for the tree bound, **not** a leading-power example at order eight.

As a control take the same kinematics in the different tree channel $AB\to AB\gamma\gamma$, with $F$ assigned to the outgoing $B$ and $G,H$ the photons. Strip $e^4$ from the amplitude and write its $ab^3$ and $a^2 b^2$ coefficients as $M_1,M_2$. Here these symbols designate tree coefficients only. Spin average and sum physical polarizations without a phase-space symmetry divisor. Then
$$
  \lim_{\lambda\to0}\lambda^2\overline{|M_1|^2}=\frac{20500}{9},
  \qquad
  \lim_{\lambda\to0}\lambda\ \overline{2\Re(M_1^*M_2)}
                                      =-\frac{3250}{3}.
$$
To reproduce, for $M_1$ sum the six orderings on $B$ of photons $-q,G,H$. For $M_2$, assign one real photon to each line in both ways, summing both orderings on each line. If $G$ is assigned to $A$ the exchange leaving $A$ is $q-G$; if $H$, use $q-H$. The fermion numerator after each emission is the slash of the remaining momentum. These prescriptions give the $6$ and $8$ terms respectively before Lorentz-index contractions. The coefficients at orders zero, one and two of $(q^2)^2\overline{|M_1|^2}$ are $0,0,5904/5$, and the linear coefficient of $q^2\overline{2\Re(M_1^*M_2)}$ is $780$ with constant zero. Use the same $-18/25$ as in §14.

The rational implementation uses the covariant sum $-g_{\mu\nu}$ separately for both real photons. Each of the stated sets obeys both Ward identities because all insertion positions are summed on each line. Checking the longitudinal substitutions with one ordering removed distinguishes an actual cancellation from a zero kinematic tensor. The second calculation uses two spatial transverse polarizations per photon and a basis of two external spinors per fermion.

\newpage

## 16. What remains after these tests

An example of the ambiguity of a topology-only claim is a virtual exchange receiving a two-loop $C$ vacuum-polarization correction. Four $C$ vertices can lie on one loop, two of them joined to each other by a photon, while the remaining couplings are outside that subgraph. For instance attach a two-loop polarization and one extra $B$ virtual-photon correction (two $B$ vertices) and another $B$ virtual-photon correction to the tree $a^3 b^5$ interference in §15. The additional degrees are $Nc^4 b^4$, giving the selected polynomial. This is a **charge count only**. It asserts no nonzero leading contribution from this example. It shows why charge selection cannot replace the sum over cuts.

One direct route to a positive answer would be to find a test in §3 giving
$$
    C[W,g](\lambda)=P(\log\lambda)+o(1)
$$
for a nonzero polynomial $P$. Even its leading nonzero coefficient suffices if the remainder is controlled at the corresponding scale. A different nondecaying asymptotic would work too. A negative answer needs an estimate after the full projection for every allowed fixed test. In a method-of-regions analysis one must match the same on-shell scheme, account for real, virtual and mixed terms, specify overlap subtractions and remove any auxiliary rapidity regulator. An individual integral, a Wilson-line phase or a single branch of the interference cannot decide the rate.

The examples of [3] concern cancellations for a lower-order single unresolved emission. The real soft current in [5,6] has different external kinematics from the space-like photon in [1]. The extra scales and the distinction between the soft-collinear Glauber momentum and the momentum of an on-shell photon are essential. In particular a photon with light-cone components and transverse size of orders $Q(\lambda^2,\lambda,\lambda)$ has space-like virtuality of order $Q^2\lambda^2$; the on-shell relation would instead require $k^+k^-=|\mathbf k_\perp|^2$. The bound in §11 does not cover this scaling.

We do not claim to know the sign or even nonvanishing of an order-eight coefficient. The purpose of the test is to make it possible to state a result without assigning a physical cross section to a particular region or assuming a universal factorization formula as the definition of the quantity being tested.

\newpage

## Sources and scope

1. P. Hager and D. Schwienbacher, [Concerning Factorization at Lepton Colliders](https://arxiv.org/pdf/2611.26026v1), 19 November 2026, Fig. 4, (8) and pp. 4–5. The authors identify a candidate region and explicitly leave the complete sum outstanding.

2. T. Becher, P. Hager, M. Neubert and D. Schwienbacher, [Two-loop space-like splitting amplitudes from SCET](https://arxiv.org/pdf/2612.00345v1), 30 November 2026, §§1–3 and conclusions. This work also cites [1].

3. F. Buccioni, H. Fang and K. Yan, [Two-Loop Spacelike Splitting Amplitudes in Full-Color QCD](https://arxiv.org/pdf/2603.27123v2), revised 1 December 2026, (20)–(22) and the discussion of cancellations in squared amplitudes.

4. T. Becher, P. Hager, M. Neubert and D. Schwienbacher, [Factorization Beyond Coherence](https://arxiv.org/pdf/2603.12383v1), (1)–(4) and Fig. 1. Hadron-collider setting.

5. L. J. Dixon, E. Herrmann, K. Yan and H. X. Zhu, [Soft gluon emission at two loops in full color](https://arxiv.org/pdf/1912.09370v2), Fig. 3(c) and p. 33.

6. Y. Ma, G. Sterman and A. Venkata, [Soft photon theorem in QCD with massless quarks](https://arxiv.org/pdf/2311.06912v1), (8) and discussion of the massless QED case.

7. I. W. Stewart, F. J. Tackmann and W. J. Waalewijn, [N-Jettiness: An Inclusive Event Shape to Veto Jets](https://arxiv.org/pdf/1004.2489v2), (1)–(3).

8. A. Broggio et al., [Muon-electron scattering at NNLO](https://arxiv.org/pdf/2212.06481v1), separation by powers of the two lepton charges, especially pp. 5–6 and the discussion of charge reversal.

The broad pure QED conjecture and light-by-light mechanism belong to [1]. Our projected fixed-mass-path question in §§2–3, its reductions, controls and exact numerical examples are offered for review. In particular no independent extraction of the contribution of that region from a single integral is claimed.

**Contribution and tools.** The two proposers contributed equally to supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivations, verification and writing. The accompanying repository provides executable charge and tree checks; these do not compute the order-eight rate.

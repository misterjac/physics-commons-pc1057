# A signed idle-splitting test with a length-uniform calibration

## Device and observable

Consider an open spinless Kitaev chain of length n ≥ 2 with matched hopping and pairing on each link, a fixed aligned superconducting phase, and real onsite energies μᵢ. In a Majorana convention its Hamiltonian is (i/2) aᵀ M b, where M has diagonal μᵢ, superdiagonal hᵢ = 2|tᵢ| > 0 and zero entries elsewhere. A transposed convention gives the same answer. The odd-minus-even ground energy is ε = sign(det M) σ_min(M), with ε = 0 at a zero singular value. Indeed orthogonal reduction gives one positive excitation energy per singular value, and flipping the lowest mode changes parity. The orientation of the two orthogonal frames fixes ground parity by sign(det M), calibrated to the even vacuum when all μᵢ are positive and the links zero. Singular-value degeneracy does not change this energy difference.

Let P = ∏ᵢ|μᵢ| / ∏ⱼhⱼ and let r = maxⱼ max(|μⱼ|, |μⱼ₊₁|)/hⱼ < 1. Then at every length

**(1−r²)P ≤ |ε| ≤ P.**

The magnitude estimate follows from Juhász’s published gap bounds. Identify his site fields with |μᵢ| and his couplings with hᵢ in the singular-value convention. For nonzero fields put Aᵢⱼ=(∏ₖ₌ᵢ^{j−1}hₖ)/∏ₖ₌ᵢʲ|μₖ| for i≤j. His Eq. (15) gives τ₁=Σᵢ≤ⱼ Aᵢⱼ² and τₙ=Σᵢ Aᵢₙ² (n is the last site). Eqs. (18) and (23) bound the gap below by 1/√τ₁ and above by 1/√τₙ. Since A₁ₙ=1/P and Aᵢⱼ/A₁ₙ≤r^(i−1+n−j), we have τₙ≥P⁻² and τ₁≤P⁻²(1−r²)⁻² by the two geometric sums. Substitution gives both sides of the displayed estimate. The zero-field case follows by continuity. [Juhász, Eqs. (15), (18), (23)](https://arxiv.org/pdf/2206.11575)

A direct inverse-norm derivation gives the same estimate. For nonzero onsite energies, the inverse is upper triangular with entries (−1)ʲ⁻ⁱ ∏ₖ₌ᵢ^{j−1}hₖ / ∏ₖ₌ᵢʲμₖ for i ≤ j. Its top right corner has magnitude 1/P. Relative to that corner its (i,j) entry drops by the prefix factors |μₖ|/hₖ (k < i) and the suffix factors |μₖ₊₁|/hₖ (k ≥ j), at most r^(i−1+n−j). Squaring and summing bounds P² times the squared Frobenius norm by the product of two infinite geometric sums, (1−r²)⁻². The operator norm lies between the corner and the Frobenius norm. Invert this bound. A zero onsite energy gives zero exactly by the determinant. Independent diagonal row and column signs realize any chosen diagonal-sign flips while preserving the upper-diagonal links: the nonzero pattern has no cycle. Singular values are unchanged. Thus ε is exactly odd in each detuning holding the others fixed.

Bordin et al. give the leading signed product for arbitrary length and unequal links in their preprint Supplement §I.1, Eq. (10). The published supplement gives the general expression in section A, Eq. (1), and the three-site case in Eq. (10). Farajollahpour and Qaiumzadeh give the explicit upper bound by truncation depth in Eq. (33), whose full-depth specialization is P. The estimate above controls the use of these expressions at finite detuning in the proposed protocol. [Bordin et al., preprint Supplement §I.1, Eq. (10)](https://arxiv.org/pdf/2402.19382) · [Farajollahpour and Qaiumzadeh, Eq. (33)](https://arxiv.org/pdf/2611.16832) Mismatched pairing, relative phase dynamics, interactions and further-neighbor hopping change M. The bound is for the specified charge-noise channel. [Bordin et al., Eqs. 3–4 and phase dynamics](https://pmc.ncbi.nlm.nih.gov/articles/PMC12181078/)

## A four-setting check for a two-chain qubit

**Use the two inner sites.** Number the dots from left to right, with a junction between L,nL and R,1. Multiply only μL,nL by u and only μR,1 by v, independently taking u,v=±1. Keep all other detunings, link amplitudes and phases fixed. Start with calibrated nonzero detunings. In total parity q=+1 (even) or −1 (odd), write g_q=ħΩ_q for the gap of the lowest doublet and C_q=Σ uv g_q(u,v)²/4, summed over all four settings. In the ideal two-state model with fixed longitudinal offset δ and constant transverse gap J,

    g_q² = |J|² + (δ + u εL + q v εR)²,     C_q = 2 q εL εR.

This scalar identity alone cannot justify a choice of gates at finite coupling. Zatelli et al. show the outer-detuning product entering the transverse terms of the two minimal chains. Miles et al. give a parity-dependent difference of near and remote overlaps for both dot-mediated and direct tunnelling. In particular a transverse term can pass a parity sign test. We retain both overlaps. The calculation below uses the real direct hopping geometry with aligned chains. It does not model an additional dynamical central dot. [Zatelli et al., Eqs. (14)–(16)](https://arxiv.org/pdf/2607.09511#page=30) · [Miles et al., Eqs. (8)–(9)](https://arxiv.org/pdf/2610.17198v1#page=3)

### Microscopic Hamiltonian and a fixed-parity bound

Put the two upper-bidiagonal matrices above on the diagonal of M. Add real entries M[L,nL; R,1]=M[R,1; L,nL]=τ. For a=c+c†, b=−i(c−c†) the added V is τ(c†_L c_R + c†_R c_L) at the junction, with operator norm t=|τ|. There is no additional bias term in this microscopic model. All energies below include the coupling during the hold interval.

Use oriented singular frames in each isolated chain with the sign on the lowest mode and positive bulk energies. Let A_L,B_L be the real amplitudes of the low a,b Majoranas on the last left site, and A_R,B_R those on the first right site. Put X=A_L B_R, Y=A_R B_L. Compressing to the two lowest parity states of each isolated chain keeps just these low components of the endpoint operators. A single high Majorana takes its chain out of this space.

To undo the inner sign settings, reflect row nL of the left matrix by u and column 1 of the right matrix by v. These touch no internal link. The combined orthogonal change of Majoranas relabels total parity as q′=q uv, since the parity operator is the oriented product of all Majoranas. The projected coupling entries are now τ uv X and τY. A real two-mode Majorana matrix K in sector q′ has squared gap tr(K Kᵀ)+2q′ det K by the singular-value rule below. Thus the compressed squared gap is exactly

    (u εL + q v εR)² + τ² (X − qY)².

The transverse square is setting independent, even when the remote amplitude Y is nonzero. Its sign convention follows from the specified M and parity orientation. In contrast, reversing a non-inner site j<nL amounts to reflecting columns 1…j and rows 1…j−1 on the left. On the right at j>1 reflect rows j…nR and columns j+1…nR. This leaves both junction entries unchanged while still relabeling parity. The transverse square becomes τ²(X−q uv Y)² and contributes −2qτ²XY to C_q. Taking the two parities with opposite signs would retain that bias.

Here is an absolute bound for the full single-sector experiment with inner reversals. Let β be the smallest of the isolated bulk singular values (exclude one lowest mode per chain), and G=β−|εL|−|εR|. Require G>2t. In each sector, the two selected unperturbed states lie at least G below the other states, since any excluded state contains a bulk excitation. Let P project onto that pair, Q=1−P, and A=P H P on its range. Each of the two lowest eigenvalues of H lies between the corresponding eigenvalue of A minus d and that eigenvalue of A, where

    d = t²/(G−2t).

Indeed interlacing gives the upper bounds. At any energy z up to the upper eigenvalue of A, Q H Q−z is at least G−2t on Q. The Schur complement subtracts a positive matrix bounded by d I from A−z. Inertia, or counting eigenvalues below z and taking limits, gives the two lower bounds. Both shifts are downward, hence the gap changes by at most d. The compressed gap is at most B=√((|εL|+|εR|)²+4t²) since the off-diagonal matrix element is at most t. Averaging gives

    |C_q − 2q εL εR| ≤ d(2B+d).

If this budget exceeds the signal, a single sector gives no useful relative guarantee. Reduce t or use the following two-sector measurement.

### Exact two-sector diagnostic and a relative error bound

Let s₁≤s₂≤… be all the singular values of the coupled M for a setting, and R the product of the isolated bulk singular values divided by ∏_{j≥3}sⱼ. Define α=τ²/(μL,nL μR,1) using the unreversed inner values. Then

    g_q² = s₁²+s₂² + 2 q det(M)/∏_{j≥3}sⱼ.

Indeed the ground parity is sign(det M). In that sector the lowest excitation flips modes 1 and 2, whereas the other sector has gap s₂−s₁. Zero singular values follow by continuity. Only the identity permutation and the junction swap contribute to det M. For inner reversals the signed quotient in the formula is εL εR (uv−α)R. Only uv affects the singular spectrum by the row and column reflections, so write R₊ and R₋ for the two values. Measuring both parities with the same four settings yields

    C = (C₊−C₋)/2 = 2 εL εR [(1−α)R₊ + (1+α)R₋]/2.

For two non-inner reversals the quotient is εL εR uv(1−α)R with R independent of the settings. In that case C_q=2q εL εR (1−α)R exactly. The spurious term can erase the signal or reverse its sign even when both isolated splittings are nonzero.

For a length-independent estimate in terms of measured gaps set L=β−t, γ=β−max(|εL|,|εR|)−2t and κ=2t²/(Lγ). Under the gap condition above,

    |log R| ≤ κ,     |C/(2 εL εR) − 1| ≤ max(1,|α|) (exp(κ)−1).

To see this, vary the junction coefficient z from zero to τ and use the real symmetric dilation with off-diagonal blocks M(z), M(z)ᵀ. Its derivative W has operator norm one and squared Frobenius norm four. The positive bulk eigenvalue cluster I lies above or at L and is separated from all lower eigenvalues by at least γ by the eigenvalue perturbation bound. For F(z)=Σ_{i∈I} log λᵢ(z), in an instantaneous orthonormal eigenbasis,

    F″ = −Σ_{i,j∈I} |Wᵢⱼ|²/(λᵢ λⱼ)
         + 2 Σ_{i∈I,j∉I} |Wᵢⱼ|²/[λᵢ(λᵢ−λⱼ)].

For simple eigenvalues, differentiating the eigenvector equation gives λᵢ′=Wᵢᵢ and λᵢ″=2Σ_{j≠i}|Wᵢⱼ|²/(λᵢ−λⱼ). Pair the within-cluster terms to get the displayed expression. It extends through degeneracies by continuity of the separated cluster trace (integrate log(w) times the resolvent trace on a contour enclosing only I in the positive half-plane). Both sums together in absolute value are bounded by 4/(Lγ), counting each cross pair twice. Flipping every right-chain Majorana sends z to −z without changing the singular values. Hence F′(0)=0, and integrating twice bounds |F(0)−F(τ)|=|log R|. The sum of the absolute weights in the inner formula is max(1,|α|), giving the claim. Small inner detunings can make this bound weak.

### Implementation and failure control

For h=1, μL=(0.22,0.04), μR=(0.04,0.22) and τ=0.04, the isolated target 2 εL εR is 0.0001475151241. The non-inner protocol returns zero since α=1. The inner paired contrast is 0.0001475046435 with a relative error bound of 0.003478. At τ=0.06 the non-inner contrast has the opposite sign. [Independent many-body calculation](coupled.py) · [Outputs and additional settings](coupled_output.txt)

Calibrate the gate-to-energy matrix and sweep each inner reversal through its center. Randomize all four settings, fit each angular frequency separately, and identify the same isolated doublet via spectroscopy and leakage checks. A diagonal co-sweep cannot measure the contrast. Match calibrations in the two parity sectors and vary the residual barrier. If each measured gap has absolute error at most e and observed magnitude at most M₀, add e(2M₀+e) to either absolute contrast budget. Report unresolved products if the resulting interval includes zero. A product does not identify the two factors separately. At negligible tunnelling a longitudinal phase reference and Ramsey preparation are essential. Uncalibrated cross-talk, interactions, phase drift and additional link paths can invalidate the microscopic bound. Natural noise realizations generally do not reverse on command.

## A contrast time for independent imposed idle noise

For a separate length experiment take uniform links h (energy), independent onsite offsets with 0 < |μ|/h ≤ r < 1 almost surely, identical magnitude law across sites and devices, and quasi-static offsets during each shot. Let L=−log(|μ|/h) have finite mean m and finite strictly positive variance s². For each chain

    Sₙ = −log(|ε|/h) = Σᵢ Lᵢ + Dₙ,     0 ≤ Dₙ ≤ −log(1−r²).

Use a longitudinal idle Hamiltonian, compensated constant phase slope, calibrated pulses, initially fixed total parity and independent chains. Acquire both Ramsey quadratures and normalize the in-phase readout to unity at zero delay. Randomize a nonnegative delay t independently of the noise as |N(0,T²)|. The in-phase contrast is then

    Gₙ(T) = E cos(t ΔE / ħ) = E exp[−(T ΔE/ħ)²/2].

This monotone statistic can also be estimated by weighting a measured delay series. It is an operational dephasing time indexed by a contrast threshold; it need not coincide with a fitted exponential envelope. For one chain set ΔE=ε. For the qubit set ΔE=εL±εR. At Tₙ=(ħ/h) exp(nm+s√n z), the central limit theorem yields

    one chain: Gₙ(Tₙ) → 1−Φ(z);
    two independent chains: Gₙ(Tₙ) → (1−Φ(z))².

Indeed each normalized Sₙ converges to a standard normal. With independent chains the joint convergence is to two independent normals. Outside a strip of normalized width η around equality, the smaller of the two splittings has at most exp(−s√n η) of the larger magnitude, uniformly for either sign of ΔE. Thus −log(|ΔE|/h) differs from min(SL,SR) by o(1) there. The strip probability tends to zero as η decreases to zero. Away from the z threshold the Gaussian kernel converges to the corresponding indicator. Bounding the probabilities of strips at z and then shrinking them proves the limits, also for discrete site laws. This proof includes opposite-sign cancellations.

Miles et al. obtain the squared Gaussian CDF for the decoupled two-chain Ramsey envelope (Appendix E, Eq. (E12)), the square-root correction in its log crossing time (§VII, Eq. (58) and Eq. (E15)), and distinguish typical from RMS splitting statistics (§V). At the 1/e threshold their Gaussian quantile Φ⁻¹(exp(−1/2)) has the opposite sign to Φ⁻¹(1−exp(−1/2)) used with our survival convention. The experiment proposed here uses a half-normal distribution of delays. The bounded-error argument above covers independent bounded onsite magnitudes with finite positive log variance, including discrete distributions and cancellations. The short-chain numerical targets below concern this particular measurement protocol. [Miles et al., §§V, VII and Appendix E](https://arxiv.org/pdf/2610.17198v1)

For a fixed 0<p<1 the first T with Gₙ(T)≤p therefore satisfies

    log(h Tₚ,ₙ/ħ) = nm + s√n Φ⁻¹(1−√p) + o(√n)

for the two-chain qubit. Bracket z between the limiting quantile ±η and use monotonicity. For all sufficiently long chains the bracket exists, including for discrete site laws. For μ uniform on [−rh,rh], m=1−log r and s=1. The single-chain RMS splitting instead lies between (1−r²)h(r/√3)ⁿ and h(r/√3)ⁿ by squaring the product bound and using independence. The time inferred from reciprocal RMS and the contrast time differ in their exponential rates by a factor e/√3 per site. This is a prediction about controlled charge dithers. A conventional free-evolution T₂*, readout loss or parasitic noise can give a different rate.

Two counterexamples delimit the test. Identical noise in identical left and right chains cancels exactly in the difference channel. If all sites on one chain share the same uniform detuning, then Sₙ/n converges to the random variable −log(|μ|/h); at T=(ħ/h) exp(nx) its one-chain contrast tends to min(1,exp(−x)/r). An exponential scale inferred at one visibility can now depend on the chosen visibility at leading order. Measure the actual covariance matrix of the imposed gates and repeat with common-mode dithers as a control.

## A prospective matched comparison

1. Use the same readout chain, analysis pulses, low-temperature initialization and energy calibration at n=2 and n=3, and extend to further lengths before fitting a length exponent. Verify the low-mode model, energy gap, pairing balance and relative superconducting phases separately. Measure parity lifetime and the residual transverse coupling at each length.
2. Run the four inner-site settings in each parity sector at several amplitudes. Measure the isolated gaps and residual tunnelling, check G>2t, and propagate calibration errors into the reported bounds. Vary the barrier and include an outer-site scan as a failure control. Parity reversal alone cannot certify the product.
3. At the decoupled point measure Ramsey quadratures for both natural and externally imposed, independent bounded dot detunings. Draw new gate values per shot and hold them fixed for the delay. Repeat with the imposed noise off and with a deliberately correlated pattern, measuring parity and conditional leakage. Record both raw and survival-conditioned signals, their denominators and calibrated visibility: postselection can itself favor quiet runs. With a finite delay window either reproduce its kernel in the prediction or report the half-normal omitted tail, bounded by erfc(t_max/(√2T)) for the unnormalized average of bounded readouts.
4. Compare equal contrast thresholds across lengths with uncertainty by acquisition block and across devices. Report lower or upper limits when the crossing is outside the measured window. Measured energy resolution, poisoning survival, drift, model mismatch and readout sensitivity can all set an apparent floor. The model identifies the length law only in the regime where the charge-induced effect is resolvable. Multiple lengths, devices and noise settings are needed for an experimental conclusion.

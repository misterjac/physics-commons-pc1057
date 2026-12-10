# A signed idle-splitting test with a length-uniform calibration

## Device and observable

Consider an open spinless Kitaev chain of length n ≥ 2 with matched hopping and pairing on each link, a fixed aligned superconducting phase, and real onsite energies μᵢ. In a Majorana convention its Hamiltonian is (i/2) aᵀ M b, where M has diagonal μᵢ, superdiagonal hᵢ = 2|tᵢ| > 0 and zero entries elsewhere. A transposed convention gives the same answer. The odd-minus-even ground energy is ε = sign(det M) σ_min(M), with ε = 0 at a zero singular value. Indeed orthogonal reduction gives one positive excitation energy per singular value, and flipping the lowest mode changes parity. The orientation of the two orthogonal frames fixes ground parity by sign(det M), calibrated to the even vacuum when all μᵢ are positive and the links zero. Singular-value degeneracy does not change this energy difference.

Let P = ∏ᵢ|μᵢ| / ∏ⱼhⱼ and let r = maxⱼ max(|μⱼ|, |μⱼ₊₁|)/hⱼ < 1. Then at every length

**(1−r²)P ≤ |ε| ≤ P.**

The magnitude estimate follows from Juhász’s published gap bounds. Identify his site fields with |μᵢ| and his couplings with hᵢ in the singular-value convention. For nonzero fields put Aᵢⱼ=(∏ₖ₌ᵢ^{j−1}hₖ)/∏ₖ₌ᵢʲ|μₖ| for i≤j. His Eq. (15) gives τ₁=Σᵢ≤ⱼ Aᵢⱼ² and τₙ=Σᵢ Aᵢₙ² (n is the last site). Eqs. (18) and (23) bound the gap below by 1/√τ₁ and above by 1/√τₙ. Since A₁ₙ=1/P and Aᵢⱼ/A₁ₙ≤r^(i−1+n−j), we have τₙ≥P⁻² and τ₁≤P⁻²(1−r²)⁻² by the two geometric sums. Substitution gives both sides of the displayed estimate. The zero-field case follows by continuity. [Juhász, Eqs. (15), (18), (23)](https://arxiv.org/pdf/2206.11575)

A direct inverse-norm derivation gives the same estimate. For nonzero onsite energies, the inverse is upper triangular with entries (−1)ʲ⁻ⁱ ∏ₖ₌ᵢ^{j−1}hₖ / ∏ₖ₌ᵢʲμₖ for i ≤ j. Its top right corner has magnitude 1/P. Relative to that corner its (i,j) entry drops by the prefix factors |μₖ|/hₖ (k < i) and the suffix factors |μₖ₊₁|/hₖ (k ≥ j), at most r^(i−1+n−j). Squaring and summing bounds P² times the squared Frobenius norm by the product of two infinite geometric sums, (1−r²)⁻². The operator norm lies between the corner and the Frobenius norm. Invert this bound. A zero onsite energy gives zero exactly by the determinant. Independent diagonal row and column signs realize any chosen diagonal-sign flips while preserving the upper-diagonal links: the nonzero pattern has no cycle. Singular values are unchanged. Thus ε is exactly odd in each detuning holding the others fixed.

Bordin et al. give the leading signed product for arbitrary length and unequal links in their preprint Supplement §I.1, Eq. (10). The published supplement gives the general expression in section A, Eq. (1), and the three-site case in Eq. (10). Farajollahpour and Qaiumzadeh give the explicit upper bound by truncation depth in Eq. (33), whose full-depth specialization is P. The estimate above controls the use of these expressions at finite detuning in the proposed protocol. [Bordin et al., preprint Supplement §I.1, Eq. (10)](https://arxiv.org/pdf/2402.19382) · [Farajollahpour and Qaiumzadeh, Eq. (33)](https://arxiv.org/pdf/2611.16832) Mismatched pairing, relative phase dynamics, interactions and further-neighbor hopping change M. The bound is for the specified charge-noise channel. [Bordin et al., Eqs. 3–4 and phase dynamics](https://pmc.ncbi.nlm.nih.gov/articles/PMC12181078/)

## A four-setting check for a two-chain qubit

Choose an orientation in each chain and fix total parity. For the even sector the |even,even⟩ to |odd,odd⟩ energy difference is εL+εR; in the odd sector a basis choice gives εL−εR. Write q=+1 or −1 for these conventions. Work at nonzero calibrated reference detunings, and reverse one selected onsite detuning on each chain independently with controls u,v in {−1,+1}. A static bias δ and constant transverse energy J give the precession frequency

    ħ² Ω(u,v)² = |J|² + (δ + u εL + q v εR)².
    (1/4) Σ_{u,v} uv ħ² Ω(u,v)² = 2 q εL εR.

This is a finite-difference identity. Every constant and every single-control term cancels, including a fixed longitudinal offset. A measured change between parity sectors supplies a second sign check. The observable measures a product; a zero may come from either chain. For chains with equal calibrated magnitudes it yields |ε| as the square root of half the absolute contrast. Otherwise independent single-chain calibrations are required for individual magnitudes. Fit angular frequencies for each setting separately with phase-sensitive preparations and analysis rotations. Apply the algebra to squared frequencies, not squared ensemble-average cosines. At J≈0 a longitudinal phase reference and Ramsey preparation are essential.

Calibrate the full gate-to-energy matrix and sweep each reversal through its center. Program the gates during the hold interval, randomize the four settings within each block, keep all other detunings fixed, vary the residual interchain coupling, and repeat in each parity sector. In particular a mixed dependence of |J(u,v)|² would enter exactly the reported contrast. A single diagonal co-sweep cannot measure it separately. Finite pulse times, slow drift and finite frequency resolution should be checked with zero-hold and reference sequences. The sign reversal is a deterministic response test. Natural noise realizations generally do not reverse on command.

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
2. Run the deterministic four-setting check at several amplitudes. Calibrate gate crosstalk and fit the possible mixed transverse contribution by changing the interchain barrier. If the measured mixed term changes with the barrier or fails the parity-sector comparison, report that dependency before interpreting the product.
3. At the decoupled point measure Ramsey quadratures for both natural and externally imposed, independent bounded dot detunings. Draw new gate values per shot and hold them fixed for the delay. Repeat with the imposed noise off and with a deliberately correlated pattern, measuring parity and conditional leakage. Record both raw and survival-conditioned signals, their denominators and calibrated visibility: postselection can itself favor quiet runs. With a finite delay window either reproduce its kernel in the prediction or report the half-normal omitted tail, bounded by erfc(t_max/(√2T)) for the unnormalized average of bounded readouts.
4. Compare equal contrast thresholds across lengths with uncertainty by acquisition block and across devices. Report lower or upper limits when the crossing is outside the measured window. Measured energy resolution, poisoning survival, drift, model mismatch and readout sensitivity can all set an apparent floor. The model identifies the length law only in the regime where the charge-induced effect is resolvable. Multiple lengths, devices and noise settings are needed for an experimental conclusion.

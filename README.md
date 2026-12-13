# An idle-noise length test for paired quantum-dot Kitaev chains

**Partial result for PC-1057.** At aligned pairing sweet spots, the product of the onsite detunings predicts the signed parity splitting of a chain with a relative error bound independent of length. The two inner detunings define a four-setting test with explicit finite-tunnelling errors for real direct hopping. We also give a quantitative target for a randomized Ramsey experiment with independent imposed gate fluctuations. The open experimental milestone requires measuring idle qubits built with longer chains. The work here supplies the test and checks two published experimental baselines. [Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1057) · [Derivation and experimental protocol](proof.md) · [Scope and audit](audit.md)

The leading signed product is due to Bordin et al. The magnitude estimate specializes Juhász’s bounds, and the explicit upper bound also appears in Farajollahpour and Qaiumzadeh. Miles et al. derived the two-chain Gaussian-CDF square, the square-root correction in log time, and the distinction between typical and RMS splittings. Our contribution is the signed inner-site test with microscopic error bounds, the half-normal delay measurement with its bounded onsite-law proof covering discrete distributions, and calibrated short-chain targets. [Bordin et al., preprint Supplement §I.1, Eq. (10)](https://arxiv.org/pdf/2402.19382) · [Juhász, Eqs. (15), (18), (23)](https://arxiv.org/pdf/2206.11575) · [Farajollahpour and Qaiumzadeh, Eq. (33)](https://arxiv.org/pdf/2611.16832) · [Miles et al., §§V, VII and Appendix E](https://arxiv.org/pdf/2610.17198v1)

## Which gates to reverse

Independently reverse the onsite detunings of the last left and first right dots, the two ends adjoining the tunnel junction. In the direct-hopping model the [single-sector error bound](proof.md#microscopic-hamiltonian-and-a-fixed-parity-bound) controls virtual transitions out of the selected states. A [two-sector contrast](proof.md#exact-two-sector-diagnostic-and-a-relative-error-bound) gives a relative bound independent of length at fixed gap and detunings. The outer gates can give a false zero even if a parity sign check passes. The calculation retains the remote term identified by [Zatelli et al., Eqs. 15–16](https://arxiv.org/pdf/2607.09511#page=30) and [Miles et al., Eqs. 8–9](https://arxiv.org/pdf/2610.17198v1#page=3). [Microscopic tests](coupled.py) · [Results](coupled_output.txt) · [Reproduction log](trace/revision-2.json)

## Finite-length targets

Here h is the common Majorana link energy, ħ the reduced Planck constant, and each onsite noise is uniform on [−rh,rh]. Each entry is hT/ħ at one-half visibility for two independently fluctuating chains with zero transverse coupling. We averaged four scrambled Sobol integrations of the exact singular values with 32,768 points each, including both relative signs. The spread between scrambles is recorded with the results. It measures numerical repeatability only. [Numerical output](independent_output.txt)

| Dither amplitude r | Two sites per chain | Three sites | Four sites |
|---|---:|---:|---:|
| 0.25 | 62.78 | 533.75 | 4817.74 |
| 0.50 | 16.90 | 72.27 | 325.16 |

## What the public measurements establish

* **Coupled two-site qubit.** An equal-weight fit of the two initial-state contrasts in the archived 121-point coupled trace gives 106.92 MHz and an envelope of 26.16 ns. Conditional leakage averaged across time is 4.27% and 3.38% for the two initial states. These numbers characterize a finite-coupling pulse. The four paired gate scans checked each contain only 41 of the 1,681 possible gate pairs. Their measured coordinates lie on one line per scan, leaving the independent sign settings needed for the proposed contrast to be acquired. [Zatelli et al., article](https://doi.org/10.1038/s41586-026-11309-6) · [Archived figure data and notebook](https://doi.org/10.5281/zenodo.24090394)
* **Single-chain spectroscopy.** We reproduced the nominal 1 mV sections of Bordin et al., Fig. 4, directly from runs 243, 244 and 219. The two-site spectrum has peaks at −16.5 and +21.0 µV. The three-site chain with two dots detuned has a near-zero peak at +2.0 µV. Detuning all three produces inner peaks at −3.0 and +7.5 µV. This reproduces the published difference in response to gate detuning. The observable is differential conductance versus lead bias. The authors also estimate qubit coherence from their model; no two-chain idle coherence time is extracted here. [Bordin et al., Fig. 4 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12181078/) · [Raw spectra and original notebook](https://doi.org/10.5281/zenodo.13891286)

## Reproduction

Use Python 3.12 with NumPy, SciPy and h5py. Download the named ZIP files from the two data records above; keep them compressed. The spectroscopy script reads only three named HDF5 members and checks their uncompressed SHA-256 digests. The figure-data ZIP is checked against its archive MD5. All results are deterministic given the recorded inputs and scientific-library versions.

```sh
python3 -I -B verify.py
python3 -B coupled.py
python3 -B independent.py
python3 -B archive.py datasets_figures.zip Kitaev3.zip
```

[Exact checks](verify.py) · [Exact output](check_output.txt) · [Independent diagonalization and integration](independent.py) · [Archive analysis](archive.py) · [Measured results](archive_output.txt) · [Work log](log.md) · [Tool trace](trace/tools.json)

Jacob Damböck directed the project. OpenAI Codex (GPT-6) selected this specific question, derived the bounds, implemented the tests, analysed the archives and wrote the submission. Experimental credit belongs to the authors of the two data records.

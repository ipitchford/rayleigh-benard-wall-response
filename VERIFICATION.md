# Verification record

This file lists every check behind the claims in `manuscript.pdf`, what it establishes, its result and what it does not cover. All checks were run on 12 December 2026 on one core of an Apple M2 desktop computer with Python 3.13, NumPy 2.3.5, SymPy 1.14.0 and mpmath 1.3.0, on one thread. Theorem numbers refer to the PDF.

## Proofs

Every proof in the manuscript was read line by line by an AI reviewer and audited adversarially by a second AI model, one prompt per headline claim, each prompt giving the definitions and the full proof and asking only for errors and gaps. Neither is peer review. The audit had two rounds: six prompts on the original draft and two on the proofs that were new or rewritten in revision (Section 5). The objections and what was done about each are in `REVIEW.md`. No objection to the mathematics of any theorem remains open.

## Computations

| Script | What it establishes | Result |
|---|---|---|
| `check_profile.py` | The profile of Theorem 6: (1−∂²)²(r sinh r) = 0, so D is supported in [1, 2]; B(0), B′(0), B″(0) = 0, 0, 2; the identity ∫₀^∞ r e^{−r} D(r) dr = 2 used in Corollary 7(b), symbolically and by quadrature; the layer energy c_BD = ∫BD | All pass; c_BD = 384.37308…, sup\|D\| = 12391.04… |
| `check_flux.py` | Independently of the proof: the clamped Green function (jump conditions, traces, symmetry); the layer responses λ^{−2}B(λz)cos(λx) in the slab and the half-space; the normalised flux ⟨θSθ⟩_h(δ)/(α²δ²) of the extremal fields for J = 1,…,7 by Green-function quadrature; the probe term; the quantity of Corollary 7(b) | Flux 0.413, 0.638, 0.827, 0.985, 1.126, 1.252, 1.369, increasing and above √(J/6) − 1; slab and half-space values agree; the Proposition 3.2 quantity equals −2α²⟨g tanh g⟩_h to quadrature accuracy |
| `check_far_field.py` | The two elementary inequalities and the Gram eigenvalue bound in the proof of Lemma 8; the optimal constant of Lemma 8, sampled over 10^{−3} ≤ kℓ ≤ 10^3 and 10^{−6} ≤ z/ℓ ≤ 1/2 by an exact 2×2 Rayleigh quotient (120-digit arithmetic) | All pass; Gram bound 0.0645; optimal constant about 1.11 |
| `check_kernel.py` | A sampled time-domain check of Lemma 2: numerical Laplace inversion (Talbot contour) of the rescaled band kernel for a ∈ {0.5, 1, 2}, H ∈ {4, 16}, five (z, y) pairs, vertical and horizontal forces; total variation in time compared with min(z², 1)e^{−\|z−y\|/2} | 60 samples; largest ratio 0.42; tail checks pass. A sample, not a proof |
| `check_exponents.py` | Exponent bookkeeping in exact symbolic arithmetic: the three cases of Theorem 1, the choices in Corollary 4, the cutoff R^{3/10}, threshold R^{2/5} and free-fall form of Theorem 10, and the defect sizes of Theorem 11 | All pass |
| `supplied_check.py` | The checks supplied with the original submission (moment matrix entries, profile identities, exponents) | Pass; output identical to the supplied record |

Measured times: 18 s, 19 s (peak about 1 GB), 3 s, 18 min, under 1 s and 3 s.

## Replay of the supplied files

The supplied digest list was checked (13 of 13 files match). The supplied check script was rerun in a clean environment and reproduced its recorded output exactly (4.5 s). The supplied manuscript was rebuilt from source (15 pages). The revised manuscript is a rewrite, and its claims were checked as described above rather than by comparison with the supplied draft.

## Replay of the recorded outputs

After the outputs in `evidence/` were recorded, `sh run_all.sh --kernel` was run once with the final scripts (Python 3.13.5, the package versions in `code/requirements.txt`, one thread). It wrote fresh outputs to `code/replay-output/` and compared them with the record using `cmp`. All five default outputs were byte-identical to their recorded copies, and the fresh kernel output was byte-identical to lines 1–62 of `evidence/check_kernel.out`. Lines 63–80 of that file are resource-usage figures from the system `time` command under which the record was made; the script does not print them. The run took 1,110 s: about 44 s for the five default checks and 1,066 s for the kernel check. Byte identity was checked only on this computer and with these versions.

## Sources

- The published statements discussed in Section 5.2 were read in the published open-access versions: Seis, Comm. Math. Phys. 407 (2026) 125, Section 2.2 and Theorems 1–4; Chanillo and Malchiodi, Invent. Math. 240 (2025) 633–660, Theorem 1.2, Corollary 1.3, equations (5), (8)–(10), (33), (34), Lemma 3.1, Propositions 3.2 and 3.3, and the proof of Theorem 1.2.
- Choffrut, Nobili and Otto, Theorem 1, and its discussion of Wang's result were read in arXiv:1412.4812v1. Kumar's Section 6.2 was read in arXiv:2205.03367v1, and the steady-roll results of Wen, Goluskin and Doering in arXiv:2008.08752v2.
- Liu's report on Proposition 2.3 of Chanillo and Malchiodi was read on 12 December 2026 (version 1, independent review listed as pending). It is cited for the lacunary idea only; no argument in the paper depends on it.
- The DOIs of all journal references were checked against Crossref.
- The works citing Choffrut–Nobili–Otto, Chanillo–Malchiodi and Seis listed by Semantic Scholar on 12 December 2026 (32, 6 and 2 records) were screened by title. None states an improvement of the finite-Prandtl bound of Theorem 1 or a counterexample to the estimates discussed in Section 5.2.

## What was not checked

- No part of the work is formalised in a proof assistant.
- No independent human has read the proofs.
- Lemma 2 is proved analytically; the kernel computation samples it at 60 points and does not cover all parameters.
- Proposition 2.3 of Chanillo and Malchiodi, which Liu's report addresses, was not examined.
- Whether a long-time averaged flux bound holds for genuine infinite-Prandtl evolutions is open and was not tested numerically.
- No direct numerical simulation of the Boussinesq equations was run.

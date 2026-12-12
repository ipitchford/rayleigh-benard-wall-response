# Record of AI-assisted checking

This file records how the manuscript was checked. All of the checking was AI-assisted. **It is not peer review.** No human referee has assessed the paper. The file lists the objections that were raised and what was done about each. Theorem numbers refer to the revised PDF; the original draft numbered the results differently (its Theorems 4, 5, 6, Corollary 3, Lemma 7 and Proposition 8 are now Theorems 6, 10, 11, Corollary 4, Lemma 12 and Proposition 14).

## What was done

1. **Attempts to break the claims at source.** The published statements of Seis (Comm. Math. Phys., 2026) and of Chanillo and Malchiodi (Invent. Math., 2025) were read in their published versions, including the hypotheses, the meaning of the averages, the range of heights and the units. The comparison with Choffrut, Nobili and Otto was checked against their Theorem 1. The supplied check script was rerun and matched its record.
2. **Independent code.** Scripts written separately from the supplied ones recompute the extremal fields of Theorem 6 by Green-function quadrature, verify the exact identity used in Corollary 7(b), sample the band kernel of Lemma 2 in the time domain, evaluate the constant of Lemma 8, and redo the exponent bookkeeping.
3. **Structured multi-role review** of the original draft. Five roles were covered: editor, methodology (rigour and reproducibility), domain specialist (rigorous bounds in convection), a cross-disciplinary perspective (turbulence physics and numerical evidence) and a devil's advocate. No step of any proof was found to be false and no critical issue was raised. The main objections concerned positioning, scope and readability.
4. **Independent proof audits by a second AI model**, one prompt per headline claim, each giving the definitions and full proofs and asking only for counterexamples and gaps. Round 1 covered the six results of the original draft. Round 2 covered the proofs that were new or rewritten in revision: Theorem 6, Corollary 7 and the discussion of the published estimates, Lemma 8 and Proposition 9.
5. **Prior-art and source checks.** DOIs were checked against Crossref, and works citing the three most relevant papers were screened.

## Objections and dispositions

### Correctness and scope

| Objection | Disposition |
|---|---|
| The bound "N ≤ C R^{2/5}" in the transfer theorem and the necessary-inertia corollary fail as literally stated for small R (the conduction state has N = 1 as R → 0). | Both now assume R ≥ 1, as Theorem 1 does. With that hypothesis the audit found the arguments correct. |
| The admissible range of δ, K and Kδ, and the dependence of constants, should accompany the master inequality (15). | Stated beside (15). |
| The scope paragraph after the sharp-loss theorem did not say which published statements fail, whether the failure occurs for genuine solutions, or what follows for the published proofs. | Section 5.2 now quotes the statements, and Corollary 7 shows that Propositions 3.2 and 3.3 of Chanillo–Malchiodi fail at the initial time of smooth solutions. Table 3 gives the status of each statement. The text says that the proof steps using these estimates do not go through as written, and that the final Nusselt bounds are neither proved nor refuted. |
| The probe estimate needs a dyadic decomposition rather than a single band. | Written out with Young's inequality on each dyadic band (equation (18)). |
| The signed layer average needs one more line, and the absolute-value convention should be stated. | The lower bound on [δ/2, δ] with the factor 7/24 is written out; the theorem states the signed and both absolute versions. |
| The construction assumed horizontal period 2π. | Any period: frequencies β·5^{j−1} with β = 2πn₀/L > 4, and a half-period shift gives mean zero. |
| Chanillo–Malchiodi's equation (9) has the opposite sign to the physical equation (5). | Noted; it does not affect any absolute value. |
| Is the √log loss new, given that logarithmic losses in static estimates were known? | The text credits the known losses (Constantin–Doering 1999, Doering–Otto–Reznikoff, Otto–Seis) and says that what is new is the exact rate for the flux with explicit extremal fields. |
| Liu's unrefereed report describes a lacunary counterexample to a related estimate. | Cited for the idea only, with its status. The proofs do not depend on it, and Proposition 2.3 of Chanillo–Malchiodi is not examined. |
| Is the energy-transfer criterion a genuine reduction? | No, and the text says so: the sandwich c₀N³ ≤ Π⁺(R^{3/10}) ≤ CRN shows it is a restatement of the energy budget at one scale. The threshold 2/5 has no physical meaning, and the necessary interval is empty for flows with N ≈ R^{0.3}. |
| The frequency-gap fields satisfy the momentum tests trivially (no modes there), and the normalised defect is small only because the negative norm is weak. | Said in the abstract and the theorem. The defect is compared with the viscous and buoyancy forces (R^{7/8}/P against R^{3/4}). Remark 13 shows that the same fields at Pr = ∞ have even smaller normalised defect while exact solutions there obey Nu ≲ Ra^{1/3} log^{1/3} Ra, and that they cannot satisfy Stokes momentum exactly. |
| The compact support of the termination flux uses both the zero mean and the end collars; the calibration uses R/k⁴ → σ^{−4}. | Both stated. |
| Kumar's branching flows already give Nu ~ Ra^{1/2} under the heat equation and kinetic balance. | Credited (Section 6.2 of the arXiv version); the new points are listed. |
| The interior-profile proposition: weak-solution details, transient dependencies and the free-fall corollary were compressed; the comparison with the oscillating profiles was unsupported. | The endpoint estimate and its dependencies are written out, the free-fall corollary states its hypotheses, and the test norms that grow for the profiles of Theorem 11 are named. |

### Positioning and presentation

| Objection | Disposition |
|---|---|
| An outside reader had no history, no figure and no map of the results. | New introduction (the physical problem, the two predictions, what is proved, what is added, how to read), a claims table, a notation table, a dependency paragraph, a figure of exponents across Prandtl-number regimes, a figure of the extremal fields, a limits section and a plain-English summary. |
| Comparison with Choffrut–Nobili–Otto, and the infinite-Prandtl case, were imprecise. | The improvement is stated exactly (log^{1/3} to log^{1/6}; the logarithm removed from the second term; the crossover moves), and the text says the first term is weaker than the known infinite-Prandtl bounds. |
| Missing context and references. | Added: Malkus, Howard, Kraichnan, Doering–Constantin 1996, Constantin–Doering 1999, Doering–Otto–Reznikoff, Otto–Seis, Nobili–Otto, Wang, Whitehead–Doering, a 2026 stress-free preprint, Tobasco–Doering, Wen–Goluskin–Doering, Ahlers–Grossmann–Lohse, Green et al., and a related Evidence Press release. |
| "Spectral gap" suggested an operator gap. | Renamed "frequency gap". |
| The abstract did not say plainly that the exponent 1/2 is not improved. | It now does. |

### Extension added in revision

Lemma 8 and Proposition 9 are new. They show that the averaged heat balance, together with the infinite-Prandtl Stokes law, gives a bounded flux for temperature families whose deep layers are separated in height and in horizontal frequency, and that the extremal fields of Theorem 6 cannot belong to such a family with their deep layers active. Round 2 of the audit covered them; the outcome is recorded below.

## Round 2 of the audit

Round 2 found no fatal error. It confirmed Theorem 6 (including the general period, the probe estimate and the signed layer average), Corollary 7 (a)–(d) including the exact factor in (b), the accuracy of the quoted published statements, Lemma 8 with an absolute constant, and the estimates of Proposition 9. Its objections and the changes made:

| Objection | Disposition |
|---|---|
| Table 3 grouped Seis's Theorems 1–3 together, but the free-slip-dominated branches of Theorems 1–2 follow from Theorem 4, which does not use the estimate. | The table now separates the branches that pass through (19) from those that follow from Theorem 4. |
| Seis's actual vertical velocity satisfies Navier-slip conditions; only the auxiliary velocity w₀ is clamped. The rescaled units apply to Seis's Section 2. | Both stated. |
| The half-space version of the probe bound needed its low frequencies justified. | The half-space band estimate holds for every k > 0 by dilation invariance, and the dyadic sum runs over all scales. |
| The consistency with Lemma 3.1 of Chanillo–Malchiodi should state its coefficient one half. | Stated, with the values of the principal integral and of the response at height one. |
| "It remains open" claimed more about the literature than was checked. | Replaced by "the present argument does not decide whether …", with the intended bound stated. |
| (Serious) The averaged balance needs the mean profile to be absolutely continuous; a sawtooth mean profile otherwise gives arbitrarily large J. | The hypothesis is now stated, and the sawtooth example is noted. |
| (Serious) The closing claim that the extremal snapshots "cannot be part of" a balanced family overstated what was proved: a snapshot can occur with small probability. | Replaced by the quantitative statement proved: a deep layer of the snapshot can be present with probability at most C ℓᵢ^{−2}. |
| The small-amplitude example of a member of the class needs a fixed smooth profile, and the amplitude threshold depends on it. | Stated. |
| Positivity of J was used without being stated. | The identity HJ = 1 + (averaged energy) ≥ 1 is now the first step of the proof. |
| "Layered at each time" holds for the frozen snapshots, not for the solutions started from them. | Reworded. |

After these changes no objection to the mathematics remains open. The changes add a hypothesis, two short justifications and corrected wording; no estimate changed, so no third round was run.

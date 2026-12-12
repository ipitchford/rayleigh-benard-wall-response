# Replay receipt (release 0.1.0-candidate)

The approved package was zipped, extracted into a fresh directory and replayed there once, from
2026-12-12T02:54:14Z to 2026-12-12T02:54:56Z, with one thread for numerical libraries
(`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` set to 1 by the runner) on an Apple-silicon
computer running macOS. `shasum -a 256 -c SHA256SUMS` passed before the run, and no package file changed during it apart from the
new folder `code/replay-output/`.

| Step | Command | Interpreter | Result | Wall time |
|---|---|---|---|---|
| Default checks | from `code/`: `env PYTHON=<interpreter> sh run_all.sh` | CPython 3.13.5, numpy 2.3.5, mpmath 1.3.0, sympy 1.14.0; optimisation off; `PYTHONOPTIMIZE` unset | exit 0; each of `check_profile`, `check_flux`, `check_far_field`, `check_exponents` and `supplied_check` printed its final PASS line and was byte-identical to its copy in `evidence/`; the runner ended "ALL OUTPUTS IDENTICAL TO THE RECORD" | 42 s, peak about 0.96 GB |

The kernel check (`sh run_all.sh --kernel`, about 18 minutes) was not rerun at release. It was run with the final scripts before
the package was frozen, and its output matched lines 1-62 of `evidence/check_kernel.out` (VERIFICATION.md, "Replay of the
recorded outputs").

Negative controls, each on a separate extraction of the same package:

- With one recorded digit changed in `evidence/check_profile.out` (sup|D| 12391.0426018 became 12391.0426019), `run_all.sh`
  stopped at the first check with "DIFFERS from evidence/check_profile.out" (exit 1).
- With the cutoff exponent of Theorem 10 changed from 3/10 to 1/3 in `code/check_exponents.py`, the script failed with an
  `AssertionError` (exit 1).

Every script checks its statements with `assert`. Run them without `-O` and with `PYTHONOPTIMIZE` unset, as above; the CI
workflow checks both before running them.

After the replay only the version and DOI on the title page of the paper (author line), the rebuilt PDF (`latexmk -norc -pdf
-no-shell-escape -halt-on-error manuscript.tex`, pdfTeX from TeX Live 2026, 29 pages; its text differs from the approved PDF only
by that version and DOI text), the DOI paragraph in README.md, AI_INDEX.md, SHA256SUMS and these release records changed. No
script or recorded output changed. Timing lines are never compared.

GitHub CI (Linux, CPython 3.13.5 and the pinned packages) runs on every push: the digests, the interpreter and assertion mode,
the five default checks, and a comparison of their outputs with `evidence/` as described in ENVIRONMENT.txt.

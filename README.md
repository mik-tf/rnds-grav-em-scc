# Coupled gravito-electromagnetic quasinormal modes and linearized strong cosmic censorship on Reissner-Nordström-de Sitter black holes

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-26. (DOI: [10.5281/zenodo.25643737](https://doi.org/10.5281/zenodo.25643737))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25643737.svg)](https://doi.org/10.5281/zenodo.25643737)

A computer-assisted and analytic proof establishing results on both sides of the Christodoulou threshold `beta = 1/2` for coupled gravito-electromagnetic perturbations of Reissner-Nordström-de Sitter black holes on explicit open parameter boxes in `(Q/M, Lambda M^2)`.

## Main results

- **Mode-free strip (Theorem 1.1):** On an explicit open near-extremal parameter box `A` around `(Q/M, Lambda M^2) = (1.0411, 0.1797)`, no coupled gravito-electromagnetic quasinormal mode of either parity, for any angular index `l >= 2`, lies in `Im(omega) >= -(3/5) kappa_-`.
- **Certified slow modes and Cauchy-horizon transfer (Theorem 1.2):** On open parameter boxes `B` and `C` around `(Q/M, Lambda M^2) = (0.8459, 0.01193)`, there exists an `l = 2` purely damped mode with `0.0751 < beta < 0.0795` (for `q_1` on box `B`) and `0.0770 < beta < 0.0772` (for `q_2` on box `C`), and nonzero Cauchy-horizon transfer coefficient `|W_CH| >= 12.20`.
- **Darboux transformation (Theorem 2.2):** An explicit Darboux transformation constructed directly from the potentials proves axial/polar isospectrality and preservation of Cauchy-horizon transfer for general `Q != 0` and `Lambda > 0`.
- **Cauchy-horizon corollaries (Corollaries 1.3 and 1.4):** Every smooth solution of the master equations with finitely many angular modes `l >= 2` on box `A` lies in `H^{11/10}_loc` up to the Cauchy horizon, whereas on boxes `B` and `C` smooth data outside a meagre, Haar null set fail to lie in `H^1_loc` there.

## Contents

- `rnds-grav-em-scc.pdf` and `paper.md`: the research manuscript.
- `intro/`: a plain-language companion introduction (`intro.md`, `rnds-grav-em-scc-intro.pdf`) and figure.
- `figures/`: the manuscript figures and `figures/make_figures.py`.
- `code/`: deterministic zero-libm IEEE-754 binary64 outward-rounded C99 interval certifiers (`cert_gravem_strip.c`, `cert_gravem_mode.c`), replay scripts (`replay_strip.sh`, `replay_mode.sh`, `verify_c99_guard.sh`), opcode audit (`audit_opcodes.sh`), exact SymPy Darboux proof (`darboux_proof.py`), 60-digit Krawczyk parameter certification (`params.py`, `rectangles.json`), 30-digit `mpmath` cross-checks (`check_strip_mpmath.py`, `check_mpmath.py`), outward decimal audit (`audit_bounds.py`), paired sabotage harness (`sabotage.py`), boundary scan (`boundary_scan.py`), expected logs (`code/expected/`), and `code/SHA256SUMS`.
- `results/`: archived outputs of the residual-risk audits (`outward_audit.txt`, `sabotage_controls.txt`, `boundary_scan.txt`, `residual_risk_audit_2026-12-25.txt`).
- `PROVENANCE.md`: timeline and authorship record.

## Verification

In `code/`, on x86-64 Linux with `gcc`, `objdump`, and Python 3 (`sympy`, `mpmath`, `numpy`, `scipy`; `matplotlib` for figures):

```bash
sha256sum -c SHA256SUMS
bash replay_strip.sh O2 2
bash replay_mode.sh O2 2
bash audit_opcodes.sh
python3 darboux_proof.py
python3 params.py
python3 audit_bounds.py
python3 sabotage.py /absolute/path/of/a/work/folder 2
```

Each replay takes about one minute with two threads; at `O0` the strip takes about five minutes, and logs at `O0` and `O2` are byte-identical.

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).

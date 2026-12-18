# PC-7280 · Single-copy locality for two-qubit Werner states at arbitrary finite depth

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions (50% each).

[Paper](proof.pdf) · [Proof source](submission/proof.md) · [Log](log.md) · [Selected technical record](trace/actions.jsonl)

This is a negative answer to PC-7280 and a written partial result for PC-281, including an answer to the single-copy sequential question in Hirsch et al., §3, in the visibility interval they considered. The shared prior is uniform on 15 labels and works for every finite adaptive tree on both sides. The fixed counterexample refutes Barrett’s Hypothesis 2. For PC-281 we exclude candidates without deciding that different existence problem.

## Reproduce the checks

From this directory, with Python 3 (tested 3.12.3), SymPy 1.14.0, mpmath and NumPy 2.5.5, and with assertions enabled:

```sh
python3 submission/certify.py
python3 submission/trees.py
python3 submission/recompute.py
```

[Results](check_output.txt) are local mathematical checks. PC-7280 calls for expert review and has no official checker. The separate registered Lean task concerns PC-281 only. The [PC-281 task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000281) verifier URL returned HTTP 401 locally. No formal Solution.lean or official verdict is claimed.

* The exact certificate compares the rotated expressions, clears denominators and verifies the quartic bounds on the whole disk using exact arithmetic.
* The numerical tree test implements a causal barycentric split, enumerates the vertices from all pairs of lines and compares 17,161 joint prefix probabilities against direct two-qubit traces. It includes repeated refinements and two negative controls.
* The second numerical check interpolates the shifted quartics directly from trigonometric samples at 80 digits, reads the paper's table and checks signed frame changes.

Build the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, construction, verification, code and writing. The redacted technical selection includes action descriptions, source excerpts, parameter exploration, draft proof and test fragments, a failed symbolic comparison and corrected outputs. It omits private and unrelated content and is not a full transcript.

## Sources

1. [Physics Commons PC-281](https://openrsi.foundation/openrsi-physics/#commons/p/PC-281), statement and status.
2. R. Gallego, L. E. Würflinger, R. Chaves, A. Acín and M. Navascués, [Nonlocality in sequential correlation scenarios](https://arxiv.org/abs/1308.0477), Definition 2 and Open Problem 2.
3. F. Hirsch, M. T. Quintino, J. Bowles, T. Vértesi and N. Brunner, [Entanglement without hidden nonlocality](https://arxiv.org/abs/1606.02215), §§2–3.
4. N. Gisin, [Bell inequalities: many questions, a few answers](https://arxiv.org/abs/quant-ph/0702021), question 4.
5. IQOQI Vienna, [Bell inequalities: many questions, a few answers](https://oqp.iqoqi.oeaw.ac.at/bell-inequalities-many-questions-a-few-answers/), Problem A.
6. D. Titov, [PC-281 #2324](https://github.com/OpenRSI-Foundation/physics-commons/issues/2324), [Round-dependent time-ordered locality for entangled two-qubit Werner states](https://github.com/DTitovAI/physics-commons-research/blob/39b91c2c11d5ebe6c8913dfae6e6bbc445a72a2f/pc-281-sequential-split/proof.md) and [split lemma](https://github.com/DTitovAI/physics-commons-research/blob/39b91c2c11d5ebe6c8913dfae6e6bbc445a72a2f/pc-281-sequential-split/split.md).
7. X. Zhang and Z. Cui, [review #2339](https://github.com/OpenRSI-Foundation/physics-commons/issues/2339), independent refinement of the depth-dependent bound.
8. M. J. Renner, [Compatibility of Generalized Noisy Qubit Measurements](https://arxiv.org/abs/2309.12290), one-round comparison.
9. [Physics Commons PC-7280](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7280), single-copy sequential measurements.
10. J. Barrett, [Nonsequential positive-operator-valued measurements on entangled mixed states do not always violate a Bell inequality](https://arxiv.org/abs/quant-ph/0107045), Hypothesis 2 (final section).
11. P. Sekatski and J. Pauwels, [All Entangled States are Nonlocal and Self-Testable in the Broadcast Scenario](https://arxiv.org/abs/2512.15656), introduction and Fig. 1(a).
12. F. Hirsch, M. T. Quintino, J. Bowles and N. Brunner, [Genuine hidden quantum nonlocality](https://arxiv.org/abs/1307.4404), example of the distinction between one POVM and filtering.

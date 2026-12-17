# Sharp time–frequency area of a real even Wilson window

**Proposed full answer for independent review** to [Physics Commons proposal #2133](https://github.com/OpenRSI-Foundation/physics-commons/issues/2133). In the precise Schwartz class in that question we obtain attainment, uniqueness up to sign, Fourier symmetry, an exact spectral dual and an algorithm for arbitrarily accurate certified evaluation. The interval below has width $5\cdot10^{-20}$:
$$
 1.02037267018399506699 < J_* < 1.02037267018399506704.
$$

Read the [proof PDF](proof.pdf) or [the theorem with linked sections](sharp.md). The original question is motivated by [Pearson et al.](https://arxiv.org/pdf/2609.05601v1), with earlier orthogonal pulse results including [Kurt, Chapter 4](https://doi.org/10.20381/ruor-19749). For the correspondence, benchmarks and reported-value discrepancy see the [earlier supplement](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/5e8d1dae90b995ee3831de51b9ffb780181dfd40/kurt). The old [fixed interval](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/69ebd4dd758c175cccdfca1662ab0e73c9f5b938/wilson) alone did not give the sharp characterization or an optimizer.

The essential new step is an estimate on the normal multiplier of the actual constrained minimizer. The balanced spectral gap then persists; an explicit four-mode response excludes loss of optimality to an arbitrarily small change of scale. Only after that argument do the balanced energy certificates bound the product on the entire admissible class to arbitrary accuracy.

### Reproduction

There is no platform checker here. Run in this folder using Python 3.12.3 and python-flint 0.9.0 with assertions enabled.

```
python3 -B constants.py
python3 -B direct.py
python3 -B certify.py candidate.json 18 1536
python3 -B bargmann.py
python3 -B controls.py
```

* [constants.py](constants.py) checks all finite inputs to the existence, multiplier and scale arguments using the 384-bit engine [verify.py](verify.py) and [witness.json](witness.json), both identical to the linked earlier version. [direct.py](direct.py) checks them independently at 768 bits. The second program multiplies the tangent margins by a positive factor before reporting them.
* [certify.py](certify.py) evaluates one pair of trials in the [precision algorithm](precision.md) using direct Gaussian integration. [bargmann.py](bargmann.py) checks the refined endpoints independently with a different eigenvalue floor and different tail and correction estimates. See [the data format and identities](refined.md). These checks use the same underlying interval library. [controls.py](controls.py) exercises failure cases and checks rational inequalities.
* The [fixed input](candidate.json) is sufficient; [refine.py](refine.py) is optional numerical search with NumPy 2.5.5 and SciPy 1.18.1. Run the latter only in a scratch folder: it writes candidate.json and floating-point results may differ. No quality of a numerical optimizer is assumed.


[Recorded output](check_output.txt) · [Research log](log.md) · [Selected timestamped tool results with reconstructed action labels](trace/actions.jsonl) · [Selected tool input excerpts matching the published source](trace/drafts.jsonl). These are redacted excerpts, not a full session export. Use [render.py](render.py) with Pandoc and LaTeX (newtx, sourcesanspro, fancyhdr, titlesec) to regenerate the reader PDF.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each). OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivations, verification, code and writing. Original text and data CC BY 4.0, original code Apache-2.0.


# CRA-OD

## Finite-Sample Power Limits and Distribution-Free Experimental Design for Weak Fault Isolation

**Yiming Sun · Chunyan Wang (corresponding author)**  
School of Intelligent Science and Engineering, Liaoning Technical University  
Supported by the Department of Education of Liaoning Province, China, grant LJ212610147051. Funding acquisition by Chunyan Wang.

[Power limits](#power-limits) · [Diagnosis](#diagnosis) · [Matched results](#matched-results) · [Reproduction](#reproduction) · [Citation](#citation)

A small negative bias can give the same reading as a gain loss at one input level. Switching inputs helps separate the faults, but every online measurement and every healthy reference consumes part of the same budget. Which readings are worth collecting when the diagnosis must be made by a deadline?

![Physical model, two input levels, contrast geometry and aligned Gaussian experiment](figures/Figure1.png)

*Figure 1.* Equal severities illustrate coincidence at low input. The study uses bias 0.4 and gain loss 0.3. The raw contrasts in panel c and the aligned Gaussian coordinates in panel d describe different experiments.

### Three contributions

1. Finite-sample power bounds quantify the value of a healthy reference for each target, even when the next input can depend on earlier observations.
2. A bivariate Gaussian representation on a continuous aligned family separates the loss from exclusive decisions from the competition for observations.
3. Symmetric blocks and signed ranks give a distribution-free set of plausible classes at a fixed deadline. A balanced design maximizes the smallest relative block information in the continuous allocation problem.

## Power limits

Let $M$ be the total budget, $r$ the reference count, $T=M-r$ and $z$ the standard normal quantile at $1-\alpha$. For Gaussian noise with known scale $\sigma$, the three separate upper bounds take the form $U_j=\Phi(d_j-z)$.

$$
d_H=\frac{a_0}{\sigma}\sqrt{\frac{rT}{M}},\qquad
d_B=\frac{a}{\sigma}\sqrt{\frac{rT}{M+8r}},\qquad
d_G=\frac{g}{2\sigma}\sqrt{T}.
$$

At $M=448$, $\alpha=0.05$, unit scale, severity floors $a_0=g_0=0.15$ and target severities $a=0.4$, $g=0.3$, the separate optima are

| Target | Reference share | Reference / low / high | Maximum power |
|---|---:|---:|---:|
| Health | 1/2 | 224 / 0 / 224 | 47.71% |
| Bias | 1/4 | 112 / 224 / 112 | 68.14% |
| Gain loss | 0 | 0 / 224 / 224 | 93.70% |

The bias expression requires the competing gain $6ar/(M+8r)$ to be admissible, which excludes $r<56$ here. Gain confirmation uses a feasible competing bias $3g/2$. The health construction requires $2g_0\ge a_0$. Exact attainment requires compatible integer counts. These are **separate confirmation targets**. A single three-class diagnosis must share one allocation.

With a specified common online midpoint, positive reference and online counts and a known common scale, every full causal transcript in the aligned family is equivalent to two Gaussian coordinates with identity covariance. For early stopping this refers to the padded transcript. Unrestricted locations need not have this property. At 112 references the equal-weight overlap bound is about 0.0124 percentage points. It gives a small exclusion near the corner of the power region. The full composite frontier remains unresolved.

## Diagnosis

![Observation blocks, signed ranks and class retention](figures/Figure2.png)

*Figure 2.* Healthy references $R$ and low/high readings $L,H$ produce three contrasts.

$$
D=R+H-L_1-L_2,\qquad Q=L-H,\qquad P=R-H.
$$

The first cancels gain loss, the second cancels bias and the third measures the high-input shift. Within each list the blocks use disjoint observations. Under independent, identically distributed continuous innovations the centered block noise is symmetric. The sign, Wilcoxon and rounded normal-score tests use exact integer score tails.

Health has one 5% exclusion test. Each fault has two 2.5% exclusion tests. A union bound within the true class allows shared readings across contrasts. Under the study assumptions the probability of losing the true class is at most 5% at the fixed deadline, averaging over the references. This guarantee does not permit repeated testing at arbitrary times. The G-only plan cannot separate health from bias and is a binary control.

## Matched results

Four noise laws × 2,048 draws × three truths give **24,576 scenarios**. Each draw is shared across truths and plans. The first 256 draws per law give **3,072 paired cases** across the three truths, a subset of the full experiment.

| Procedure | Correct singleton | Wrong singleton | Ambiguous | Empty | Mean observations |
|---|---:|---:|---:|---:|---:|
| CRA-FI, sequential | 558 | 29 | 2,481 | 4 | 420.6 |
| FI–NS, fixed | 1,494 | 50 | 1,527 | 1 | 448 |
| J3–NS, fixed | 1,465 | 54 | 1,553 | 0 | 448 |

FI–NS resolved 29 more cases correctly than J3–NS. Both used the full budget and made more wrong unique decisions than CRA-FI. J3 balances contrast information. An ambiguous set can also omit the truth, so the wrong singleton count alone does not measure total exclusion risk.

[Budget curves](figures/Figure3.png) · [Power region](figures/Figure4.png) · [Confirmation gaps](figures/Figure5.png) · [Cost and outcomes](figures/Figure6.png)

## Reproduction

Use **Python 3.13** on CPU. From the repository root in a fresh virtual environment run

```sh
python -m pip install -r requirements.txt
python -B reproduce.py
```

After installation this command works offline. It reads archived outcomes, checks five empirical summaries and two analytic CSVs, and writes seven LaTeX table bodies to `build/paper/` and six figures in PDF, SVG and 600 dpi PNG to `build/paper/figures/`. The analytic files are `build/bounds.csv` and `build/relaxed.csv`. The source archive remains unchanged.

| Command | Scope |
|---|---|
| `python -B reproduce.py --theory` | Fixed-quota bounds, overlap integration and the aligned two-pair relaxation |
| `python -B reproduce.py` | All figures and tables from frozen outcomes |
| `python -B reproduce.py --study` | Optional full fixed-budget simulation from seeds, array comparison and rebuild |
| `python -B reproduce.py --baseline` | Optional historical comparator replay in the separate environment below |

Use the wrapper for every mode. Individual study scripts assume an empty working directory. The two replay options are unnecessary for a paper rebuild.

### Files and data

| Path | Contents |
|---|---|
| `protocol.py` | Plans, sample generator, truth offsets and seed schedule |
| `study.py` | Physical blocks, discrete critical values, retained sets and Gaussian controls |
| `bounds.py`, `quadrature.py` | Power limits, integration and Gaussian joint decisions |
| `baseline.py` | Interface to the historical CRA-FI implementation |
| `tables.py`, `figures.py` | Seven table bodies and six figures from the archive and formulas |
| `results/outcomes.npz` | 288 arrays of shape (3, 2048), keyed by law_plan_truth_method |
| `results/cra.csv` | Historical retained sets and costs including references |
| `results/confirmation.csv`, `diagnosis.csv`, `paired.csv` | Marginal confirmations, diagnosis counts and paired differences |
| `results/gaussian.csv`, `gaussian_joint.csv`, `bounds.csv`, `relaxed.csv` | Gaussian comparisons and numerical bounds |
| `figures/` | Six frozen paper PNGs for viewing |
| `SHA256SUMS.txt` | SHA-256 of every release file except the checksum list itself |

The zero-based seed is `73141200 + 10000*j + i`, with laws in order gaussian, t5, exp, skew_mix and replicate i from 0 to 2047. Each draw supplies 149 references and 224 readings per input before prefix selection. The archive records decisions. Original observations are regenerated from these seeds. All data are simulated.

The six (reference, low, high) plans are FI (128,160,160), B (112,224,112), G (0,224,224), J2 (90,179,179), J3 (149,150,149) and JG (131,131,186). Array rows store separate bias and gain confirmations followed by a retained-set mask (health 1, bias 2, gain 4). In `diagnosis.csv` filter by n before aggregating. The paired and full rows overlap.

### Optional CRA-FI replay

Review [the comparator terms](THIRD_PARTY_NOTICES.md). If authorized, download [the pinned CRA-FI ZIP](https://github.com/sming7761-commits/CRA-FI/archive/64693a668ad139c0c6f56eb40b467e4e61fb81f5.zip). Extract it and place the directory containing `core.py` and `joint_evidence.py` alongside this repository as `../CRA-FI/`. The adapter checks both SHA-256 values after newline normalization.

Activate a separate Python 3.13 environment. In PowerShell run from the CRA-OD root

```powershell
python -m pip install -r requirements-baseline.txt
$env:CRA_FI_DIR = (Resolve-Path ../CRA-FI).Path
python -B reproduce.py --baseline
```

On POSIX systems use `export CRA_FI_DIR="$(cd ../CRA-FI && pwd)"` for the environment variable. This mode uses four CPU workers and compares all 3,072 decisions and costs with the archive before writing `build/cra.csv`.

## Citation

Yiming Sun and Chunyan Wang. *Finite-Sample Power Limits and Distribution-Free Experimental Design for Weak Fault Isolation*. Research manuscript and accompanying CRA-OD materials. Cite the specific revision used. See [CITATION.cff](CITATION.cff).

Original materials are provided for research transparency with rights reserved. See [COPYRIGHT](COPYRIGHT) and [third-party notices](THIRD_PARTY_NOTICES.md). No open-source license has been selected.

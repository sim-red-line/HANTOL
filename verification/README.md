# Information Gain and the Cost of Acceptance Under Local Differential Privacy

**HongSun Sim (심홍선)** · Reproducibility companion

Can one accepted report carry more information than the best direct report on the **same accepted population**? This directory contains mathematical checks, two counterexamples, figure code and a replay of a selected HANTOL STR1 experiment. The checks run offline. The manuscript, compressor source and training code are outside this package.

## Quick start

Run from the repository root with Python 3.11 or later. The three commands below use only the standard library.

```sh
python -B verification/counterexamples.py
python -B verification/plot.py figure-1.svg
python -B verification/verify.py
```

The first command checks two explicit matrices. The second draws both panels from the supplied data. Choose a new SVG filename each time. The third checks the SHA-256 inventory, regenerates 18 reference files in a temporary directory, compares every table and figure fragment, runs ten negative tests and ends with `PASS`. Allow a few minutes.

Keep `verification/` unchanged. Save generated files and virtual environments outside it. Use Python without `-O` or `-OO` because several checks use assertions.

## What is compared?

The parent channel has a rejection symbol. In **every** output column, including rejection, the largest probability is at most $D$ times the smallest. The usual local privacy parameter is $\ln D$. Acceptance can change the input distribution. Both the conditional channel and the best direct channel are evaluated at the accepted prior $\pi$ and the same factor $D$.

$G(a)$ is the supremum of this difference in mutual information, in **nats per accepted report**, with acceptance probability at least $a$. The supremum ranges over finite alphabets, priors and privacy factors. Counting rejection and weighting accepted information by its probability restores the direct-channel bound at the original prior.

| Quantity | Check |
| --- | --- |
| Unrestricted supremum $G(0)$ | 0.3747088328362 nats |
| Exact initial range | $G(a)=G_\infty(a)$ for $0\le a\le 0.157$ |
| Initial slope | $G'(0+) \approx -0.227650876235266$ |
| Switch of the large-$D$ optimizer | $a_c \approx 0.4806836283220$ |
| Rare rejection, $e=1-a$ | $G(1-e)/(e\ln(1/e)) \to 1/4$ as $e\downarrow 0$ |

Here $G_\infty$ takes $D$ to infinity first. The switch concerns that limiting curve. The finite checks support specific steps of the proofs and examples. They do not determine the entire intermediate curve.

## Two finite counterexamples

[`counterexamples.py`](counterexamples.py) constructs the conditional, parent and direct matrices with rational entries. It checks row sums, the rejection column, the accepted prior and the merge inequality certifying the direct optimum. It then compares disjoint information intervals with the large-$D$ limit at the **same acceptance floor**. Both examples disprove global equality with that limit.

| Inputs | $D$ | Rejection probability | Gain (nats) | Limiting gain (nats) |
| ---: | ---: | ---: | ---: | ---: |
| 6 | $2^{80}+1$ | 4.28766e−27 | 6.79177e−27 | 5.94395e−27 |
| 33 | 1025 | 1.00052e−4 | 1.39497e−4 | 1.35968e−4 |

The last two rows of [`rare.tsv`](reference/rare.tsv) give the exact acceptance fractions and outward bounds. The earlier rows follow the one-rare-input sequence. Use the fractions directly because rounding the first acceptance probability to binary64 gives one.

## Verification map

| Code | Role and output |
| --- | --- |
| [`certify.py`](certify.py) | Rational interval endpoints, integer square roots and padded Decimal logarithms. Computes [constants](reference/constants.tsv), [targets](reference/targets.tsv) and the rare-input examples. |
| [`compact.py`](compact.py) | Integer enclosure for Appendix A. The [box counts and margins](reference/compact.tsv) cover 18,482 visited nodes. Margin columns are scaled by $10^{28}$. |
| [`series.py`](series.py) | Second logarithm calculation using 64 terms and a rational tail bound. [Interval endpoints](reference/series.tsv) are scaled by $10^{54}$. |
| [`alternate.py`](alternate.py) and [`stress.py`](stress.py) | Supplementary numerical checks with a different mesh, linear programs and rounding tests. Growth calculations use asymptotic approximations. |
| [`graphics.py`](graphics.py) and [`plot.py`](plot.py) | Regenerate the [left](reference/left.tsv) and [right](reference/right.tsv) panel data, table and TikZ fragments, and a standalone SVG rendering. |
| [`trace.py`](trace.py) and [`condition.py`](condition.py) | Replay the recorded decisions and independently reconstruct probabilities from terminal widths. See [registers](reference/register.tsv) and [results](reference/files.tsv). |

To rebuild the figure from freshly calculated tables, create an empty directory outside `verification/` and run the following from the repository root.

```sh
mkdir figure-data
python -B verification/certify.py figure-data
python -B verification/compact.py figure-data
python -B verification/graphics.py figure-data
python -B verification/plot.py rebuilt.svg --tables figure-data
```

The left panel distinguishes the exact initial range, the limiting lower bound and the upper bound from monotonicity. The right panel compares normalized gains at matched rejection probabilities. Its horizontal coordinate uses base ten. The normalization uses the natural logarithm.

## STR1 experiment

The [sample directory](sample/) contains ten selected synthetic inputs, two archived records per input and their prediction traces. The records were selected to exhibit a positive gap. The same ten strings define both probability rows. Each raw string has **4,851 bytes** and every archive has **2,082 bytes**. The program is identifiable from the archive, while the file length alone is constant.

| File pattern | Contents |
| --- | --- |
| `xN.txt` | Raw bytes for N from 0 through 9. Preserve the exact bytes. Inputs 0–6 and 7–9 form two groups of block permutations. |
| `xNpJ.tol` | Archived record for program J. Row 0 uses `6)` and row 1 uses `3&`. |
| `xNpJ.bin` | Prediction data for 53 packets, followed by the transformed byte stream. Each packet starts with five little-endian unsigned 32-bit fields giving the selector, flag, final width minus one, packet byte count and bit count. One little-endian 16-bit numerator follows for each bit. |

For row $i$ and string $x$, the path mass is $W_i(x)=256^{-1603}\prod_{h=1}^{53}V_{ih}(x)$, where $V$ is the final inclusive width. Normalize each row over the ten strings. Equal lengths give a uniform file reference. The accepted prior on row 0 is 0.935.

| Result | Value |
| --- | ---: |
| Replayed packets | 1,060 |
| Minimum factor for the file reference | 30.47411896135 |
| Conditional information | 0.1771785281413 nats |
| Best direct information | 0.1677583227587 nats |
| Difference | 0.00942020538261 nats |
| Maximum acceptance of a compatible parent | 0.910919466285 |

The last value is a constructed parent-channel rate. It differs from the native path mass on the sample. Of the 1,023 overlapping nonempty subsets, 697 give a positive difference, 192 a negative one and 134 zero. These counts describe sensitivity to selection. The example establishes existence only. It gives no estimate of typical compression performance or saved bytes.

Replay starts from recorded integer predictions. It does not train the learner, repeat the search or require the encoder.

## Optional checks

- With NumPy and SciPy installed, run `python -B verification/verify.py --stress` to compare against [numerical baselines](numerics/). The main certificates are independent of those floating-point tests.
- On supported Windows x64 systems, extract the [STR1 decoder](https://github.com/sim-red-line/HANTOL/releases/download/STR1/HANTOL-STR1-decoder-exe.zip) outside this directory. Run `python -B verification/verify.py --restore PATH_TO_Restore.exe` to verify all 20 decoded files byte for byte. The verifier requires SHA-256 `54d5e9f0a7c27ecf2c56c09e650ea91bb48ae69d5849c7f1e9c0c4421e41e706` before executing the decoder.

Tested with CPython 3.15 on Windows x64. Optional numerical checks used NumPy 2.5.4 and SciPy 1.18.1.

OpenAI Codex (GPT-6) assisted with the verification programs, numerical checks, data organization, plotting and documentation. The integer prediction streams and archived records are experimental inputs.

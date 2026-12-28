# Exact Step-Size Thresholds for Two-Mode Hopkins Inverse Lithography on Periodic Binary Masks

Peiwei Wu and Qian Peng  
Preprint · v1.0.0 · December 28, 2026  
Corresponding author: Qian Peng <qianpeng@student.unimelb.edu.au>

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Python verifier](verify.py) · [Repository](https://github.com/zxcipo753/exact-step-size-thresholds-hopkins-two-mode-periodic-mask-ilt)

## Main result

For the two-row model in Section 1, a step is safe if every mask it changes
strictly decreases the loss. The following intervals are exact. Every larger
step admits a mask whose loss increases.

| Periodic width N | Safe step sizes η | Minimum decrease of 8192F per changed bit |
| --- | --- | ---: |
| 4 | 0 < η ≤ 512/441 | 138 |
| 8, 12, 16, … | 0 < η ≤ 1024/1003 | 497 |

The loss F is half the sum of squared intensity errors. Both bounds apply
to the total decrease divided by the number of bits changed in one update.
On the common interval ending at 1024/1003, the bound of 497 holds even at
width four. A fixed safe step reaches a projection fixed point in finitely
many changes. Such a point need not minimize F.

The update computes all gradients from the same mask and retains the old bit
at a tie. For example, at width eight, mask 190 becomes 186 at η = 1024/1003,
decreasing 8192F by 1,346. At η = 1024/1002 it becomes 178, increasing 8192F
by 862. Section 2 defines the encoding and Section 7 traces both updates.
The thresholds depend on the specific fields, target and loss normalization
in the paper.

## Verify the release

From the release directory, check the six files listed in
[the checksum manifest](SHA256SUMS.txt), then run the finite checks with
Python 3.9 or later. The script uses only the standard library and needs
no network connection or data files.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

The checksum command should report six successful checks. The verifier
should exit with status 0 and print a final PASS line with both thresholds.
It checks 8,192 local derivatives, scans all 256 width-four and 65,536
width-eight masks, and verifies 126,476 local inequalities. A second
calculation constructs potentials for 151 nonidentity intervals and tests
9,895,936 edge inequalities. The final checks cover endpoint ties, sharp
bounds, counterexamples and two failed simplifications.

To print the 221 width-four and 483 larger-width thresholds from the
appendix as reduced fractions, run

```sh
OMP_NUM_THREADS=1 python3 -I -B verify.py --thresholds
```

## Rebuild the paper

Use pdfLaTeX with Latin Modern, the AMS packages, geometry, booktabs,
microtype and hyperref. Run both passes in a separate output directory to
preserve the archived PDF and its checksum.

```sh
build_dir=$(mktemp -d)
pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build_dir" main.tex
pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build_dir" main.tex
printf '%s\n' "$build_dir/main.pdf"
```

## Citation and license

[Citation metadata](CITATION.cff) and [Zenodo metadata](.zenodo.json)
identify the authors and release. The release is available under the
[Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/).

## AI Disclosure

Peiwei Wu and Qian Peng conceived the research program, formulated the conceptual framework, algorithmic design, and experimental methodology, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.

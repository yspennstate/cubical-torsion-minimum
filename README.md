# Twenty-four squares for torsion in the four-dimensional grid

Yitzchak Shmalo ? 29 December 2026 ? Research preprint

[Read the manuscript](cubical-torsion.pdf) ? [TeX source](cubical-torsion.tex) ? [Computation audit](AUDIT.md) ? [Contributions](PROVENANCE.md)

Among finite sets of distinct unit coordinate squares in the four-dimensional integer grid, 24 is the least number whose union has torsion in first integral homology. At equality there is one family up to translation, axis permutations and reflections. Its union is a real projective plane. This is a computer-assisted proof. The exhaustive small cases are essential.

A square is encoded by its lower corner and two axis numbers starting at zero. For example, [[0,0,0,1],[2,3]] is the unit square based at (0,0,0,1) parallel to axes 2 and 3. The 24 faces are listed in [faces24.json](faces24.json) and printed in Section 2. The file [independent24.json](independent24.json) gives a second coordinate description.

## Verify the calculation

Download this directory with file bytes preserved. Use Python 3.10 or later with the standard library, without optimization flags. In a Git checkout on Windows, use `git -c core.autocrlf=false clone https://github.com/yspennstate/cubical-torsion-minimum.git` to keep line endings unchanged.

```sh
python -I -B verify.py
python -I -B verify.py --full
```

The first command checks the SHA-256 manifest, printed coordinates, signed walk, incidence calculation, symmetry and recorded search totals. The second also repeats all four searches and checks their complete JSON output. It can take several minutes. No network access, proprietary solver or floating-point tolerance is required to run these tests.

To typeset the paper, copy the TeX file to a separate build directory and run `pdflatex -no-shell-escape -halt-on-error cubical-torsion.tex` there three times. This requires a TeX installation including AMS classes and TikZ. PDF metadata can depend on the build environment. The manifest identifies the distributed PDF.

## What the proof leaves open

The bound concerns the number of squares. It gives neither the minimum for odd torsion by itself nor the smallest value of the rank-dependent expression in Section 8. In particular no coefficient or transition order of a statistical mechanics model is claimed here. The related [arithmetic periods preprint](https://github.com/yspennstate/potts-gauge-arithmetic-periods/tree/1b42404f8607e5dcb445d69c86f41b77d9eca580) explains the motivation.

The manuscript gives the funding, competing interest and generative AI declarations. Internal computational reviews are described in the accompanying records. No journal acceptance, external peer review or formal verification is claimed.

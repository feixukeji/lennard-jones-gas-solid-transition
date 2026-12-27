# The low-temperature gas–solid transition of the two-dimensional Lennard-Jones system

Xulei Sun · Yale University · xulei.sun@yale.edu

[Paper](main.pdf) · [LaTeX source](main.tex) · [Figure sources](figures/) · [Verification programs and data](verification/)

For classical particles in the plane interacting through the untruncated potential $r^{-12}-2r^{-6}$, the pressure has distinct one-sided derivatives in chemical potential at a coexistence point at every sufficiently low positive temperature. The densities of the coexisting gas and solid tend to zero and the triangular ground-state density, respectively. The solid satisfies a local crystallization test. The theorem gives no conclusion on long-range orientational order and no explicit threshold temperature.

The result also holds for $V_n(r)=(n r^{-12}-12r^{-n})/(12-n)$ with $3<n\le 3.22$. The paper proves the following lower bounds for the zero-temperature gain per unit physical length.

| Exponent | Lower bound | Proof |
| --- | --- | --- |
| $n=6$ | $\kappa_*(6)>0.00028$ | Sections 3–8 and Appendices A–D |
| $3.03\le n\le 3.22$ | $\kappa_*(n)>0.0646$ | Sections 3 and 9 and Appendices A and E |

The implication from a positive gain to a density jump and the bound for $3<n\le3.03$ are Theorems 1.9–1.11 of [Two-dimensional Lennard-Jones crystals at low temperature](https://doi.org/10.5281/zenodo.25617052). The bulk estimates are from [Crystallization for two-dimensional Lennard-Jones type potentials, version 3](https://doi.org/10.5281/zenodo.25646155).

## Run all numerical checks

The reference environment is Linux, Python 3.11, python-flint 0.9.0 and g++ 11.5. A C++17 compiler named `g++` with signed 128-bit integers must be available on the path. The only nonstandard Python dependency is python-flint. To install it in a Python environment, run `python -m pip install -r requirements.txt`.

Run the following command from the repository root.

```sh
python -B verify.py
```

The command runs the five checks in sequence and returns a nonzero exit code on failure. The last line on success is `ALL VERIFICATIONS PASSED`. The checks run offline. The strip checker is compiled in a temporary subdirectory of the repository and removed automatically. Run from a writable copy on a filesystem where executables can run.

| Directory under `verification/` | What is checked |
| --- | --- |
| `joining/` | Integer coordinate records in `strip.gz` for 832 periodic boundaries, the residual-angle construction, and the angular average including a between-sample bound |
| `surface/` | The kernels in `witness.json`, displacement moments, Fourier inequality, pair inequality and limiting surface cost |
| `range/` | Radial multipliers, the long-range surface estimate and the rigid comparison on 1900 closed exponent intervals |
| `minorant/` | The sharp (12,6) minorant, including the correction from the finite coefficient file to the infinite interpolation solution |

The two surface checks and the radial spectrum check each verify the minorant afresh. The two surface checks also recompute the weights. The calculations for other exponents use the general crystallization theorem as stated in the paper. Appendix A identifies the inputs from earlier results and the arithmetic used here.

On the reference run the angular bound was below 1.11192 and the surface bound above 1.11243. The Fourier check covered 130 blocks. The pair check used 1035 subintervals with zero cost and 1172 with cost covered by the pair excess. The minimum lower endpoint for the gain over the exponent intervals exceeded 0.06465115. Printed rounded values are for inspection. The comparisons use the enclosures before printing.

## Build the paper

With TeX Live 2024, run `pdflatex -halt-on-error main.tex` three times from the repository root. The diagrams use TikZ. The bibliography is included in the source.

## License and attribution

Copyright 2026 Xulei Sun. The paper and figure sources are licensed under [CC BY 4.0](LICENSE-paper.md). The verification programs and data are licensed under the [Apache License 2.0](LICENSE).

The minorant checker and its coefficient file come from [the crystallization repository](https://github.com/feixukeji/lennard-jones-crystallization/tree/main/anc/verification), copyright 2026 Xulei Sun and Ruiyang Hu, Apache License 2.0. The coefficient file is unchanged. The checker exposes the original derivative estimate as a function so that it can also be evaluated on smaller origin intervals.

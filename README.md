# Choosing temperatures on a harmonic chain

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers.

[Research note](proof.pdf) · [Source](proof.tex) · [Pattern comparison](baths.png)

A pinned chain has springs between first and second neighbors. Every site has an independent hot or cold Langevin bath. Does either the alternating pattern or the paired pattern maximize steady heat input per lattice site among all periodic assignments? The note gives a weak-spring argument and proposes a computer-assisted proof with pinning, first-neighbor stiffness and friction all equal to one over second-neighbor stiffness 0 through 2.

## Reproduction

Run `sh run.sh` with assertions enabled. Compare with [output.txt](output.txt). The tested environment used Python 3.12.3, NumPy 2.5.5, python-flint 0.9.0, SciPy 1.18.1, mpmath 1.3.0 and SymPy 1.14.0.

- [verify.py](verify.py) and [switch.py](switch.py) are the two proof checks. They only need NumPy and python-flint. Run `python3 -B verify.py cover.json` and `python3 -B switch.py`. The quadrature, rounding and interpolation arguments are detailed in Sections 6–9 of the note.
- [direct.py](direct.py) checks 60 finite-ring stationary covariances against discrete or continuum mode sums. It also computes the score difference at the printed switch by direct integration.
- [controls.py](controls.py) rejects 94 altered records. It checks bit order, all local mismatches, two symbolic coefficients and the parity formulas on 8,190 cyclic words.

To regenerate the plot use `python3 -B figure.py` with Matplotlib 3.11.2. Compile the note with `latexmk -pdf proof.tex` using TeX Live and newtx.

## Graph certificate

[cover.json](cover.json) is a list of successive blocks. Each has an integer end index and a length-512 vector of integer potentials with absolute values below 10^7. Starting at index zero, each block covers from the preceding endpoint through the given endpoint, inclusive, in units of 1/1024. The final index must be 2048. Each potential is indexed by a nine-bit string, first bit most significant. For every ten-bit edge the verifier checks the upper bound against the difference of prefix and suffix potentials. Summing these differences around an arbitrary periodic word gives zero.

Running `python3 -B generate.py` in a working copy replaces cover.json with the deterministic output of the optional search procedure. Verification of an existing certificate is independent of this step.

[Audit](audit.md) · [Development notes](log.md) · [Twenty selected excerpts](actions.jsonl)

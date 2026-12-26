# The low-temperature pressure of the one-dimensional circular Riesz gas

Zenodo: [doi:10.5281/zenodo.24953970](https://doi.org/10.5281/zenodo.24953970) (all versions).

Yitzchak Shmalo

For the one-dimensional circular Riesz gas with exponent 0<s<1 at unit density, we determine the low-temperature behaviour of the excess pressure in the thermodynamic limit: with the volume limit taken first (as a limsup or a liminf), the pressure plus (1/2) log beta tends to C_s = (1/2) log(2 pi) - (1/2) int_{-pi}^{pi} log h_s(theta) dtheta/(2 pi), where h_s(theta) = 4s(s+1) sum_{k>=1} (1 - cos k theta)/k^{s+2} is the symbol of the harmonic interaction of the lattice. The interaction has infinite range and is not summable, and the upper bound uses only finite blocks of nearest gaps. We also give the normalized form -2 beta zeta(s) - (1/2) log beta + C_s - 1 + o(1) of the log partition ratio per particle, show that, if the thermodynamic limit p(beta) exists, its one-sided derivatives satisfy -beta p'_pm(beta) -> 1/2, and record the finite-volume bound beta^2 Var_beta(E_N) <= N-1 and a zero-free region for the partition function that it implies. Analyticity of the pressure in beta, expected by Boursier, remains open; the zero-free region has width of order beta/sqrt(N) and says nothing about it.

`main.tex` and [`main.pdf`](main.pdf) are the paper. `python3 code/check_harmonic.py` computes the pinned harmonic pressure quoted in the remark of Section 5 and checks the Fourier normalization against dense determinants; output `data/harmonic.tsv`. It needs Python 3 with NumPy. `python3 code/check_constants.py` computes the constants C_s and the finite-size correction quoted in the same remark; it needs mpmath.

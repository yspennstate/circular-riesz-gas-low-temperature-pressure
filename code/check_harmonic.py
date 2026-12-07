"""Numerical checks of the microscopic Hessian and both determinant conventions."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.special import zeta


def symbol_on_grid(n, s):
    # Sum every positive k in a residue class, including all periodic images.
    r = np.arange(1, n+1)
    w = np.roll(n**(-s-2)*zeta(s+2, r/n), 1)
    return 4*s*(s+1)*(w.sum()-np.fft.fft(w).real)


def second_difference(n, s, disp, step, cutoff=10000):
    """Centered energy differences from (1), evaluated without the linear terms."""
    k = np.arange(1, cutoff+1)
    dw = np.array([disp[(i+k) % n]-disp[i] for i in range(n)])
    ratio = step*dw/k
    plus = np.expm1(-s*np.log1p(ratio))
    minus = np.expm1(-s*np.log1p(-ratio))
    return 2*np.sum((plus+minus)*k**(-s))/step**2


print("s\tn\tharmonic_pressure\tmax_check")
rng = np.random.default_rng(32024)
for s in (0.2,0.5,0.85):
    for n in (8,31,256,2048,16384):
        h = symbol_on_grid(n,s)
        assert np.min(h[1:])>0
        log_minor = np.log(h[1:]).sum()-np.log(n)
        pressure = ((n-1)*np.log(2*np.pi)-log_minor)/(2*n)
        checks = []
        if n <= 31:
            row = np.fft.ifft(h).real
            dense = np.array([np.roll(row,j) for j in range(n)])
            sign, ldet = np.linalg.slogdet(dense[1:,1:])
            assert sign>0 and abs(log_minor-ldet)<1e-9
            disp = rng.uniform(-1,1,n)
            disp -= disp[0]
            quad = disp @ dense @ disp
            ratio = abs(second_difference(n,s,disp,1e-4)/quad-1)
            assert ratio<1e-4
            checks = [abs(ldet-log_minor),ratio]
        print(s,n,f"{pressure:.10f}",f"{max(checks):.3g}" if checks else "NA",sep="\t")

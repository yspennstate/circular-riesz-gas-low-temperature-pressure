"""Constants of the remark in Section 5.

C_s = (1/2) log(2 pi) - (1/2) int_{-pi}^{pi} log h_s(theta) dtheta/(2 pi),
h_s(theta) = 4 s (s+1) sum_{k>=1} (1 - cos k theta)/k^{s+2}
           = 4 s (s+1) (zeta(s+2) - Re Li_{s+2}(e^{i theta})),
and the leading finite-size correction
(log(2 pi) + s log N - log c_s)/(2N),  c_s = -4 s (s+1) Gamma(-1-s) cos(pi (1+s)/2),
compared with the pinned harmonic pressures at N = 16384 printed by check_harmonic.py.
"""
import mpmath as mp

mp.mp.dps = 20
N = 16384
FINITE = {0.2: 0.872932, 0.5: 0.397586, 0.85: 0.111403}


def C(s):
    z = mp.zeta(s + 2)
    h = lambda t: 4 * s * (s + 1) * (z - mp.re(mp.polylog(s + 2, mp.exp(1j * t))))
    integral = mp.quad(lambda t: mp.log(h(t)), [0, mp.mpf("1e-6"), 0.01, 0.5, mp.pi]) / mp.pi
    return mp.re(0.5 * mp.log(2 * mp.pi) - 0.5 * integral)


for s, fin in FINITE.items():
    s_ = mp.mpf(s)
    c_s = -4 * s_ * (s_ + 1) * mp.gamma(-1 - s_) * mp.cos(mp.pi * (1 + s_) / 2)
    corr = (mp.log(2 * mp.pi) + s_ * mp.log(N) - mp.log(c_s)) / (2 * N)
    Cs = C(s_)
    print("s=%.2f  C_s=%s  C_s - p_N^harm=%s  correction=%s" % (
        s, mp.nstr(Cs, 12), mp.nstr(Cs - fin, 4), mp.nstr(corr, 4)))

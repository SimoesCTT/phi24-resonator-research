"""phi24 time-in-the-structure redesign (2026-12-30).

Group delay is inside the merit function, not compensated afterwards:
layer thicknesses were optimised (differential evolution + L-BFGS-B/Powell,
alternating Si/SiO2) for reflectance AND reflection group-delay flatness
tau_r(lambda) = -d(arg r)/d(omega) over 1200-2000 nm, dispersive measured
n,k (Si Franta 2017, SiO2 Malitson 1965, refractiveindex.info CC0; tables
below sampled every 25 nm from those datasets).

Merit: R-log shortfall vs 0.999-class targets (1200-2000 nm, wings
1100-2100 nm) + RMS deviation of tau_r from its median + p95-p5 spread.
Simulation only, normal incidence unless stated, air/stack/Si substrate.
Not fabricated. Run: python3 src/time_design.py  (writes results/time_design.json)
"""
import json, math, os
import numpy as np
C = 299792458.0
SI_NK = [[900.0, 3.61747, 0.002675], [925.0, 3.605548, 0.001891], [950.0, 3.5947, 0.001275], [975.0, 3.584425, 0.0008106], [1000.0, 3.575192, 0.0004887], [1025.0, 3.566823, 0.0002771], [1050.0, 3.558958, 0.0001419], [1075.0, 3.551696, 6.857e-05], [1100.0, 3.545136, 3.459e-05], [1125.0, 3.539011, 1.716e-05], [1150.0, 3.53338, 7.09e-06], [1175.0, 3.528176, 1.887e-06], [1200.0, 3.523158, 1.396e-07], [1225.0, 3.518642, 7.954e-08], [1250.0, 3.514456, 5.274e-08], [1275.0, 3.510456, 3.596e-08], [1300.0, 3.506661, 2.46e-08], [1325.0, 3.5031, 1.698e-08], [1350.0, 3.499865, 1.247e-08], [1375.0, 3.496724, 9.052e-09], [1400.0, 3.493722, 6.573e-09], [1425.0, 3.490944, 4.909e-09], [1450.0, 3.4884, 3.773e-09], [1475.0, 3.485924, 2.868e-09], [1500.0, 3.483492, 2.195e-09], [1525.0, 3.481338, 1.744e-09], [1550.0, 3.479244, 1.368e-09], [1575.0, 3.477192, 1.087e-09], [1600.0, 3.47531, 8.814e-10], [1625.0, 3.473488, 7.068e-10], [1650.0, 3.47172, 5.822e-10], [1675.0, 3.470047, 4.778e-10], [1700.0, 3.468477, 3.952e-10], [1725.0, 3.466995, 3.312e-10], [1750.0, 3.465547, 2.738e-10], [1775.0, 3.464213, 2.343e-10], [1800.0, 3.4629, 1.976e-10], [1825.0, 3.46165, 1.698e-10], [1850.0, 3.460432, 1.452e-10], [1875.0, 3.459262, 1.254e-10], [1900.0, 3.458131, 1.086e-10], [1925.0, 3.457037, 9.44e-11], [1950.0, 3.45603, 8.27e-11], [1975.0, 3.45508, 7.264e-11], [2000.0, 3.454141, 6.421e-11], [2025.0, 3.45321, 5.687e-11], [2050.0, 3.452315, 5.061e-11], [2075.0, 3.45145, 4.521e-11], [2100.0, 3.450638, 4.048e-11], [2125.0, 3.449883, 3.649e-11], [2150.0, 3.449138, 3.288e-11], [2175.0, 3.448411, 2.997e-11], [2200.0, 3.447693, 2.717e-11], [2225.0, 3.447023, 2.5e-11], [2250.0, 3.446354, 2.283e-11], [2275.0, 3.445705, 2.146e-11], [2300.0, 3.445059, 2.017e-11], [2325.0, 3.444469, 1.924e-11], [2350.0, 3.443919, 1.856e-11], [2375.0, 3.44337, 1.794e-11], [2400.0, 3.442828, 1.747e-11]]
SIO2_NK = [[900.0, 1.451747, -0.0], [925.0, 1.451371, -0.0], [950.0, 1.45104, -0.0], [975.0, 1.45075, -0.0], [1000.0, 1.4504, -0.0], [1025.0, 1.450065, -0.0], [1050.0, 1.449818, -0.0], [1075.0, 1.4495, -0.0], [1100.0, 1.449188, -0.0], [1125.0, 1.448876, -0.0], [1150.0, 1.448584, -0.0], [1175.0, 1.448377, -0.0], [1200.0, 1.448089, -0.0], [1225.0, 1.447811, -0.0], [1250.0, 1.447533, -0.0], [1275.0, 1.447174, -0.0], [1300.0, 1.446886, -0.0], [1325.0, 1.446624, -0.0], [1350.0, 1.44637, -0.0], [1375.0, 1.446093, -0.0], [1400.0, 1.44577, -0.0], [1425.0, 1.44552, -0.0], [1450.0, 1.445213, -0.0], [1475.0, 1.4449, -0.0], [1500.0, 1.444591, -0.0], [1525.0, 1.444288, -0.0], [1550.0, 1.443985, -0.0], [1575.0, 1.443694, -0.0], [1600.0, 1.443409, -0.0], [1625.0, 1.443123, -0.0], [1650.0, 1.442771, -0.0], [1675.0, 1.442459, -0.0], [1700.0, 1.442186, -0.0], [1725.0, 1.441849, -0.0], [1750.0, 1.441521, -0.0], [1775.0, 1.4412, -0.0], [1800.0, 1.440879, -0.0], [1825.0, 1.440562, -0.0], [1850.0, 1.44025, -0.0], [1875.0, 1.439893, -0.0], [1900.0, 1.439527, -0.0], [1925.0, 1.439161, -0.0], [1950.0, 1.438805, -0.0], [1975.0, 1.438456, -0.0], [2000.0, 1.438107, -0.0], [2025.0, 1.437753, -0.0], [2050.0, 1.437364, -0.0], [2075.0, 1.436976, -0.0], [2100.0, 1.436587, -0.0], [2125.0, 1.436206, -0.0], [2150.0, 1.435834, -0.0], [2175.0, 1.435433, -0.0], [2200.0, 1.435017, -0.0], [2225.0, 1.4346, -0.0], [2250.0, 1.434183, -0.0], [2275.0, 1.43378, -0.0], [2300.0, 1.43338, -0.0], [2325.0, 1.43294, -0.0], [2350.0, 1.43249, -0.0], [2375.0, 1.432054, -0.0], [2400.0, 1.431621, -0.0]]
STACKS = {'time24': {'materials': 'ABABABABABABABABABABABAB', 'thicknesses_nm': [34.729, 115.392, 102.894, 244.392, 100.653, 248.795, 102.661, 248.46, 101.667, 246.377, 101.242, 230.579, 97.746, 377.029, 137.136, 308.096, 158.183, 300.641, 178.616, 298.261, 170.529, 326.185, 140.961, 415.893]}, 'time28': {'materials': 'ABABABABABABABABABABABABABAB', 'thicknesses_nm': [32.427, 124.571, 87.367, 242.431, 105.003, 242.244, 101.765, 249.396, 101.854, 246.713, 101.686, 242.035, 97.266, 340.916, 137.801, 293.664, 146.791, 338.171, 54.258, 401.322, 156.207, 174.339, 153.001, 350.578, 138.267, 365.178, 141.848, 423.396]}, 'time34': {'materials': 'ABABABABABABABABABABABABABABABABAB', 'thicknesses_nm': [109.412, 259.94, 108.223, 264.774, 104.076, 265.306, 108.935, 246.334, 105.11, 287.073, 113.582, 224.949, 106.876, 259.616, 99.637, 470.461, 131.545, 465.925, 122.667, 116.203, 209.711, 219.011, 111.144, 277.906, 163.732, 432.025, 167.724, 299.047, 86.773, 221.671, 137.173, 358.427, 68.369, 361.225]}, 'v12_optimized20': {'materials': 'ABABABABABABABABABAB', 'thicknesses_nm': [77.232, 189.759, 83.764, 205.095, 90.83, 221.68, 98.473, 239.621, 106.735, 259.036, 115.663, 280.053, 125.306, 302.817, 135.719, 327.486, 146.957, 354.238, 159.084, 383.272]}, 'v12_refined24': {'materials': 'ABABABABABABABABABABABAB', 'thicknesses_nm': [71.466, 182.082, 107.072, 255.501, 96.47, 184.448, 100.357, 262.813, 109.985, 215.42, 78.435, 238.11, 163.069, 334.807, 133.29, 399.316, 135.897, 399.107, 143.31, 395.911, 149.162, 402.272, 157.462, 429.838]}}

def _nk(tab, lam):
    a = np.array(tab)
    return np.interp(lam, a[:,0], a[:,1]) - 1j*np.interp(lam, a[:,0], a[:,2])

def rt(thick, mats, lams):
    lams = np.asarray(lams, float); nA = _nk(SI_NK, lams); nB = _nk(SIO2_NK, lams)
    m00 = np.ones_like(lams, dtype=complex); m01 = np.zeros_like(lams, dtype=complex)
    m10 = np.zeros_like(lams, dtype=complex); m11 = np.ones_like(lams, dtype=complex)
    for d, mat in zip(thick, mats):
        n = nA if mat == "A" else nB
        delta = 2*np.pi*n*d/lams; cd = np.cos(delta); sd = np.sin(delta)
        a01 = 1j*sd/n; a10 = 1j*n*sd
        m00, m01, m10, m11 = (m00*cd+m01*a10, m00*a01+m01*cd,
                              m10*cd+m11*a10, m10*a01+m11*cd)
    B = m00+m01*nA; Cc = m10+m11*nA
    r = (B-Cc)/(B+Cc); t = 2/(B+Cc)
    return r, t, np.abs(r)**2, nA.real*np.abs(t)**2

def tau_r(thick, mats, lams):
    h = 0.05
    rp = rt(thick, mats, lams+h)[0]; rm = rt(thick, mats, lams-h)[0]
    dphi = np.angle(rp/rm)/(2*h)  # rad per nm
    return (lams*1e-9)**2/(2*np.pi*C)*dphi*1e24  # fs

def _width(lams, R, thr):
    ok = R >= thr; i = int(np.argmin(abs(lams-1550)))
    if not ok[i]: return 0.0
    a = i
    while a > 0 and ok[a-1]: a -= 1
    b = i
    while b < len(lams)-1 and ok[b+1]: b += 1
    return float(lams[b]-lams[a])

def _angle45(thick, mats, lams):
    th = math.radians(45); outs = []
    for pol in ("s", "p"):
        ns = _nk(SI_NK, lams); cos0 = math.cos(th)
        eta0 = cos0 if pol == "s" else 1/cos0
        coss = np.sqrt(1-(math.sin(th)/ns)**2)
        etas = ns*coss if pol == "s" else ns/coss
        m00 = np.ones_like(lams, dtype=complex); m01 = np.zeros_like(lams, dtype=complex)
        m10 = np.zeros_like(lams, dtype=complex); m11 = np.ones_like(lams, dtype=complex)
        for d, mat in zip(thick, mats):
            n = _nk(SI_NK, lams) if mat == "A" else _nk(SIO2_NK, lams)
            cost = np.sqrt(1-(math.sin(th)/n)**2)
            eta = n*cost if pol == "s" else n/cost
            delta = 2*np.pi*n*d*cost/lams; cd = np.cos(delta); sd = np.sin(delta)
            a01 = 1j*sd/eta; a10 = 1j*eta*sd
            m00, m01, m10, m11 = (m00*cd+m01*a10, m00*a01+m01*cd,
                                  m10*cd+m11*a10, m10*a01+m11*cd)
        B = m00+m01*etas; Cc = m10+m11*etas
        outs.append(np.abs((eta0*B-Cc)/(eta0*B+Cc))**2)
    return float((0.5*(outs[0]+outs[1])).mean())

def _pulse_fidelity(thick, mats, fwhm_nm=400.0):
    """Gaussian pulse at 1550 nm reflected; fidelity vs ideal constant-delay
    mirror (best-fit delay), 1 = undistorted."""
    lams = np.linspace(900, 2400, 6001); r = rt(thick, mats, lams)[0]
    f = C/(lams*1e-9); f0 = C/1550e-9
    sigma = (C/1550e-9**2*fwhm_nm*1e-9)/2.3548
    A = np.exp(-0.5*((f-f0)/sigma)**2); idx = np.argsort(f)
    f, A, r = f[idx], A[idx], r[idx]
    fu = np.linspace(f.min(), f.max(), 50001)
    Au = np.interp(fu, f, A); ru = np.interp(fu, f, r.real)+1j*np.interp(fu, f, r.imag)
    w = Au**2; base = w*ru; best = 0.0
    for tau_fs in np.linspace(-50, 50, 801):
        ov = abs(np.sum(base*np.exp(2j*np.pi*(fu-f0)*tau_fs*1e-15)))/np.sum(w)
        best = max(best, ov)
    return float(best**2)

def metrics(name):
    s = STACKS[name]; d = s["thicknesses_nm"]; m = s["materials"]
    lams = np.linspace(1000, 2200, 2401)
    R = rt(d, m, lams)[2]; tau = tau_r(d, m, lams)
    band = (lams >= 1200) & (lams <= 2000)
    rng = np.random.default_rng(20261230); tol_tau = []; tol_yield = []
    bl = np.linspace(1200, 2000, 201)
    for _ in range(300):
        dd = np.asarray(d)*(1+rng.normal(0, 0.01, len(d)))
        tr = tau_r(dd, m, bl); Rb = rt(dd, m, bl)[2]
        tol_tau.append(float(np.sqrt(np.mean((tr-tr.mean())**2))))
        tol_yield.append(bool(Rb.min() >= 0.99))
    return dict(label=name, layers=len(d), materials=m, thicknesses_nm=d,
        thickness_nm=float(np.sum(d)),
        mean_R_1200_2000=float(R[band].mean()), min_R_1200_2000=float(R[band].min()),
        mean_R_1000_2200=float(R.mean()), R_1550=float(R[np.argmin(abs(lams-1550))]),
        width_R999_contig_nm=_width(lams, R, 0.999),
        tau_r_mean_fs=float(tau[band].mean()),
        tau_r_rms_dev_fs=float(np.sqrt(np.mean((tau[band]-tau[band].mean())**2))),
        tau_r_p95_p5_fs=float(np.percentile(tau[band], 95)-np.percentile(tau[band], 5)),
        mean_R_45deg_1200_2000=_angle45(d, m, np.linspace(1200, 2000, 801)),
        tol_1pct_yield_minR99=float(np.mean(tol_yield)),
        tol_1pct_tau_rms_dev_mean_fs=float(np.mean(tol_tau)),
        pulse400_fidelity=_pulse_fidelity(d, m, 400.0),
        pulse200_fidelity=_pulse_fidelity(d, m, 200.0))

if __name__ == "__main__":
    out = {k: metrics(k) for k in STACKS}
    os.makedirs("results", exist_ok=True)
    json.dump(out, open("results/time_design.json", "w"), indent=1)
    for k, v in out.items():
        print(k, "meanR", round(v["mean_R_1200_2000"], 6),
              "tauRMS_fs", round(v["tau_r_rms_dev_fs"], 2),
              "pulse400_fid", round(v["pulse400_fidelity"], 4))

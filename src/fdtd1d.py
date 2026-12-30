"""1D Yee FDTD cross-check (own code, licence-clean; meep not installed).
Normal incidence, air/stack/Si substrate, constant n at target wavelength
(dispersion handled by TMM; FDTD checks the Maxwell solve itself).
Gaussian pulse, TFSF-free: soft source + reference-run subtraction for R,
flux ratio for T. Graded-conductivity absorbing layers both ends."""
import json, math
import numpy as np
exec(open('/home/hatch/workspace/phi24-rebuild/dispersive_fdtd.py').read().split("lams =")[0])

def fdtd(stack, lam0, dx=2.0):
    # units nm, c=1; dt = 0.5 dx (Courant)
    n_si, n_sio2 = nk(SI, lam0).real, nk(SIO2, lam0).real
    thick = sum(d for _, d in stack)
    pad_air, pad_sub, pml = 3000.0, 3000.0, 3600.0
    L = pml + pad_air + thick + pad_sub + pml
    N = int(L/dx); x = np.arange(N)*dx
    # subpixel-averaged eps: exact layer coverage per cell
    x0 = pml + pad_air; pos = x0
    bounds = [(0.0, x0, 1.0)]
    for mat, d in stack:
        bounds.append((pos, pos+d, (n_si if mat=='A' else n_sio2)**2)); pos += d
    bounds.append((pos, L, n_si**2))
    eps = np.zeros(N)
    for a, b, e in bounds:
        lo = np.maximum(x, a); hi = np.minimum(x+dx, b)
        eps += e*np.clip(hi-lo, 0, None)/dx
    sigma = np.zeros(N)
    for i in range(N):
        if x[i] < pml: sigma[i] = 0.04*((pml-x[i])/pml)**2
        if x[i] > L-pml: sigma[i] = 0.04*((x[i]-(L-pml))/pml)**2
    dt = 0.5*dx; steps = int(540000/dx*4)
    src = int((pml+800)/dx); mon_r = int((pml+1600)/dx); mon_t = int((pos+1600)/dx)
    omega = 2*math.pi/lam0; tau = 8*lam0; t0 = 4*tau
    cw = True
    def run(eps_arr):
        E = np.zeros(N); H = np.zeros(N)
        er = np.zeros(steps, dtype=complex); et = np.zeros(steps, dtype=complex)
        hr = np.zeros(steps, dtype=complex); ht = np.zeros(steps, dtype=complex)
        fr = ft = 0.0
        ca = (1-sigma*dt/(2*eps_arr))/(1+sigma*dt/(2*eps_arr))
        cb = (dt/dx/eps_arr)/(1+sigma*dt/(2*eps_arr))
        for t in range(steps):
            H[:-1] += (dt/dx)*(E[1:]-E[:-1])
            E[1:] = ca[1:]*E[1:] + cb[1:]*(H[1:]-H[:-1])
            E[src] += (min(1.0, t*dt/(30*lam0)) if cw else math.exp(-((t*dt-t0)/tau)**2))*math.sin(omega*t*dt)
            ph = np.exp(1j*omega*t*dt)
            er[t] = E[mon_r]*ph; et[t] = E[mon_t]*ph
            hr[t] = H[mon_r]*ph; ht[t] = H[mon_t]*ph
            fr += -E[mon_r]*H[mon_r] if t>steps*0.9 else 0; ft += -E[mon_t]*H[mon_t] if t>steps*0.9 else 0
        return er.sum(), et.sum(), hr.sum(), ht.sum(), fr, ft
    Er, Et, Hr, Ht, Fr, Ft = run(eps)
    eps_ref = np.ones(N)  # all-air incident reference
    Er0, Et0, Hr0, Ht0, Fr0, Ft0 = run(eps_ref)
    # directional decomposition (sign convention: forward wave H=-E/n)
    a_inc = (Er0 - Hr0)/2
    a_ref = (Er + Hr)/2
    a_tr  = (Et - Ht/n_si)/2
    R = 1 - Fr/Fr0
    T = Ft/Fr0
    return float(R), float(T)

res = {}
for name in ('fibonacci_S10','optimized_20L','periodic_34L'):
    for lam in (1200, 1550, 2000):
        R_fd, T_rel = fdtd(STACKS[name], lam)
        R_tm, T_tm, A_tm = tmm(STACKS[name], lam, True)
        res[f'{name}@{lam}'] = dict(R_fdtd=R_fd, R_tmm=R_tm, T_rel_fdtd=T_rel, T_tmm=T_tm)
        print(name, lam, 'R fdtd %.6f tmm %.6f  Trel %.6f Ttmm %.6f' % (R_fd, R_tm, T_rel, T_tm), flush=True)
json.dump(res, open('/home/hatch/workspace/phi24-rebuild/fdtd.json','w'), indent=2)

"""Grok advice follow-up: dispersion+absorption TMM + 1D FDTD cross-check.
Data: Iris measured_data.rs (refractiveindex.info CC0): Si Franta-25C 2017
tabulated nk, SiO2 Malitson 1965 formula (resampled nk in Iris table)."""
import json, math, re
import numpy as np

s = open('/home/hatch/workspace/iris-coating/core/src/measured_data.rs').read()
def table(name):
    m = re.search(rf'static {name}[^=]*= &\[([^\]]*)\];', s)
    pts = [(float(a), float(b), float(c)) for a, b, c in
           re.findall(r'\(([\d.]+),([\d.eE+-]+),([\d.eE+-]+)\)', m.group(1))]
    return np.array(pts)
SI, SIO2 = table('M207'), table('M211')
print('Si pts', len(SI), SI[0], SI[-1]); print('SiO2 pts', len(SIO2), SIO2[0], SIO2[-1])
def nk(tab, lam):
    n = np.interp(lam, tab[:,0], tab[:,1]); k = np.interp(lam, tab[:,0], tab[:,2])
    return n - 1j*k  # exp(+iwt) convention: absorbing
for lam in (1000,1200,1550,2000,2200):
    print(lam, 'Si', nk(SI,lam), 'SiO2', nk(SIO2,lam))

def fib_word(gen):
    a,b="A","AB"
    for _ in range(gen-1): a,b=b,b+a
    return b
D_SI, D_SIO2 = 1550/(4*3.47924), 1550/(4*1.44398)
opt = json.load(open('/home/hatch/workspace/phi24-rebuild/repo/results/optimized.json'))
STACKS = {
 'fibonacci_S10': [(c, D_SI if c=='A' else D_SIO2) for c in fib_word(9)],
 'periodic_ABx44': [(c, D_SI if c=='A' else D_SIO2) for c in 'AB'*44],
 'optimized_20L': list(zip(opt['phi24_optimized_20L']['materials'], opt['phi24_optimized_20L']['thicknesses_nm'])),
 'periodic_34L': list(zip(opt['periodic_34L']['materials'], opt['periodic_34L']['thicknesses_nm'])),
 'refined_24L': list(zip(opt['refined_24L']['materials'], opt['refined_24L']['thicknesses_nm'])),
}
def tmm(stack, lam, dispersive=True):
    # air / stack / Si substrate, normal incidence, complex n
    def idx(mat):
        if not dispersive: return 3.47924 if mat=='A' else 1.44398
        return nk(SI, lam) if mat=='A' else nk(SIO2, lam)
    ns = idx('A') if dispersive else 3.47924
    M = np.eye(2, dtype=complex)
    for mat, d in stack:
        n = idx(mat); delta = 2*math.pi*n*d/lam
        M = M @ np.array([[np.cos(delta), 1j*np.sin(delta)/n],
                          [1j*n*np.sin(delta), np.cos(delta)]])
    B, C = M[0,0]+M[0,1]*ns, M[1,0]+M[1,1]*ns
    r = (B-C)/(B+C); t = 2/(B+C)
    R, T = abs(r)**2, (ns.real)*abs(t)**2
    return R, T, max(0.0, 1-R-T)

lams = np.linspace(1000, 2200, 1201)
out = {}
for name, stack in STACKS.items():
    for mode in ('dispersive_k', 'constant_n'):
        RTA = np.array([tmm(stack, l, mode=='dispersive_k') for l in lams])
        m1200 = lams >= 1200
        i1550 = np.argmin(abs(lams-1550))
        out[f'{name}|{mode}'] = dict(
            mean_R_1000_2200=float(RTA[:,0].mean()), mean_R_1200_2200=float(RTA[m1200,0].mean()),
            R_1550=float(RTA[i1550,0]), T_1550=float(RTA[i1550,1]), A_1550=float(RTA[i1550,2]),
            mean_A_1000_2200=float(RTA[:,2].mean()), mean_A_1200_2200=float(RTA[m1200,2].mean()),
            max_A=float(RTA[:,2].max()))
        print(name, mode, {k: round(v,6) for k,v in out[f'{name}|{mode}'].items()})
json.dump(out, open('/home/hatch/workspace/phi24-rebuild/dispersive.json','w'), indent=2)

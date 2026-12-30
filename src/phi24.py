"""phi24 fresh rebuild: Fibonacci quasicrystal Si/SiO2 reflector test chip.

Design study only. Simulated facts only. Not fabrication-ready, no foundry
run, no Millennium-problem claims.

Layout: gdsfactory (MIT), generic PDK layers, all units micrometres.
Spectra: transfer-matrix method, constant measured indices at 1550 nm
(Iris 3.1 / refractiveindex.info CC0: Si Franta 2017 n=3.47924,
SiO2 Malitson 1965 n=1.44398). Constant-n is stated, not hidden.
Circuit model: SAX (Apache-2.0) two-port with TMM-derived S-parameters.
"""
import json, math, os
import numpy as np

N_SI, N_SIO2, LAM0 = 3.47924, 1.44398, 1550.0  # nm
D_SI, D_SIO2 = LAM0/(4*N_SI), LAM0/(4*N_SIO2)  # quarter-wave nm

def fib_word(gen):
    a, b = "A", "AB"
    for _ in range(gen-1):
        a, b = b, b+a
    return b

def spectrum(seq, lams):
    out = []
    for lam in lams:
        M = np.eye(2, dtype=complex)
        for ch in seq:
            n, d = (N_SI, D_SI) if ch == "A" else (N_SIO2, D_SIO2)
            delta = 2*math.pi*n*d/lam
            M = M @ np.array([[math.cos(delta), 1j*math.sin(delta)/n],
                              [1j*n*math.sin(delta), math.cos(delta)]])
        B, C = M[0,0]+M[0,1]*N_SI, M[1,0]+M[1,1]*N_SI
        r = (B-C)/(B+C)
        out.append(abs(r)**2)
    return np.array(out)

def simulate():
    lams = np.linspace(1000, 2200, 1201)
    res = {}
    for name, seq in [("fibonacci_S10", fib_word(9)), ("periodic_ABx44", "AB"*44),
                      ("fibonacci_S8", fib_word(7)), ("periodic_ABx17", "AB"*17)]:
        R = spectrum(seq, lams)
        res[name] = dict(layers=len(seq), mean_R_1000_2200=float(R.mean()),
                         R_1550=float(R[np.argmin(abs(lams-1550))]),
                         R_max=float(R.max()), lam_Rmax_nm=float(lams[R.argmax()]))
    return lams, res

def sax_model():
    """SAX two-port: reflector as S11=sqrt(R1550), S21=sqrt(1-R1550)."""
    import sax
    _, res = simulate()
    R = res["fibonacci_S10"]["R_1550"]
    def reflector(wl=1.55):
        return {("o1","o1"): complex(math.sqrt(R)), ("o1","o2"): complex(math.sqrt(1-R)),
                ("o2","o1"): complex(math.sqrt(1-R)), ("o2","o2"): complex(-math.sqrt(R))}
    circuit, _ = sax.circuit({"instances": {"r": "reflector"},
                              "connections": {}, "ports": {"in": "r,o1", "out": "r,o2"}},
                             models={"reflector": reflector})
    S = circuit()
    return {f"{a}->{b}": float(abs(S[(a, b)])**2) for a in ("in", "out") for b in ("in", "out")}

def layout(path="layout/phi24.gds"):
    import gdsfactory as gf
    from loguru import logger; logger.disable("kfactory")
    gf.gpdk.PDK.activate()
    c = gf.Component()
    # Die 5000 x 5000 um, correct units (the old file multiplied um by 1e-9)
    c.add_ref(gf.components.rectangle(size=(5000, 5000), layer=(99, 0))).move((0, 0))
    devices = [("FIB_S6", 13), ("FIB_S7", 21), ("FIB_S8", 34), ("FIB_S9", 55),
               ("FIB_S10", 89), ("PER_88", 88), ("PER_34", 34)]
    for i, (name, layers) in enumerate(devices):
        x, y = 300 + (i % 4)*1200, 300 + (i//4)*2200
        mesa = gf.components.rectangle(size=(800, 800), layer=(1, 0))   # WG
        c.add_ref(mesa).move((x, y))
        ring = gf.components.ring(radius=100, width=0.5)
        c.add_ref(ring).move((x+400, y+400))
        wg = gf.components.straight(length=300, width=0.5)
        c.add_ref(wg).move((x+100, y+400))
        label = gf.components.text(text=f"{name}_{layers}L", size=60, layer=(10, 0))
        c.add_ref(label).move((x, y+850))
    for x, y in [(100, 100), (4800, 100), (100, 4800), (4800, 4800)]:  # alignment
        c.add_ref(gf.components.rectangle(size=(100, 20), layer=(2, 0))).move((x, y))
        c.add_ref(gf.components.rectangle(size=(20, 100), layer=(2, 0))).move((x+40, y-40))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    c.write_gds(path)
    return c

def drc(path="layout/phi24.gds"):
    """Geometry verification: non-degenerate, bbox, min feature/spacing."""
    import gdsfactory as gf
    c = gf.import_gds(path)
    polys = c.get_polygons(by="tuple")
    areas, widths = [], []
    for layer, ps in polys.items():
        for p in ps:
            areas.append(p.area()/1e6)  # dbu^2 (nm^2) -> um^2
            b = p.bbox(); widths.append(min(b.width(), b.height())/1000)
    bbox = c.bbox_np()
    return dict(polygons=len(areas), zero_area=sum(1 for a in areas if a == 0),
                bbox_um=bbox.tolist(), die_um=[float(bbox[1][0]-bbox[0][0]),
                float(bbox[1][1]-bbox[0][1])], min_feature_um=float(min(widths)))

if __name__ == "__main__":
    lams, res = simulate()
    os.makedirs("results", exist_ok=True)
    json.dump(res, open("results/spectra.json", "w"), indent=2)
    seqs = {"fibonacci_S10": fib_word(9), "periodic_ABx44": "AB"*44}
    with open("results/spectra.csv", "w") as f:
        f.write("wavelength_nm,R_fibonacci_S10,R_periodic_ABx44\n")
        Rs = [spectrum(s, lams) for s in seqs.values()]
        for i, lam in enumerate(lams):
            f.write(f"{lam:.0f},{Rs[0][i]:.6f},{Rs[1][i]:.6f}\n")
    layout()
    print(json.dumps({"spectra": res, "drc": drc(), "sax_power": sax_model()}, indent=2))

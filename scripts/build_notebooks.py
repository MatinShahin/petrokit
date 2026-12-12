"""Build the example notebooks in examples/ (one per textbook).

    python scripts/build_notebooks.py          # write notebooks
    jupyter nbconvert --execute --inplace examples/*.ipynb

The worked examples use our own input data, not problems copied from the
books. Each notebook says which chapter topic of the book it follows.
"""
from __future__ import annotations

import pathlib

import nbformat as nbf

OUT = pathlib.Path(__file__).resolve().parents[1] / "examples"
OUT.mkdir(exist_ok=True)


def nb(cells):
    book = nbf.v4.new_notebook()
    book.cells = [nbf.v4.new_markdown_cell(c[3:]) if c.startswith("md:") else nbf.v4.new_code_cell(c)
                  for c in cells]
    book.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    return book


MCCAIN = [
    "md:# PVT worked examples (McCain, *The Properties of Petroleum Fluids*)\n\n"
    "Gas z-factor, gas properties and black-oil properties with `petrokit.pvt`. "
    "Inputs are our own example data.",
    "import numpy as np\nimport matplotlib.pyplot as plt\nfrom petrokit import pvt, Q_",
    "md:## 1. Sweet gas at reservoir conditions\nA 0.70-gravity gas at 2,500 psia and 190 °F.",
    "props = pvt.gas_properties(p=2500, T=190, gamma_g=0.70)\nfor k, v in props.items():\n    print(f'{k:18s} {v:.5g}')",
    "md:## 2. Sour gas: Wichert-Aziz correction\nSame gas with 8% H2S and 5% CO2. The correction lowers the pseudo-critical temperature, which changes z.",
    "sweet = pvt.z_factor(2500, 190, 0.70)\nsour = pvt.z_factor(2500, 190, 0.70, y_h2s=0.08, y_co2=0.05)\nprint(f'z sweet = {sweet:.4f}, z sour (corrected) = {sour:.4f}')",
    "md:## 3. Two independent z-factor fits of the Standing-Katz chart",
    "ppr = np.linspace(0.2, 10, 120)\nfig, ax = plt.subplots(figsize=(7, 4.5))\nfor tpr in (1.2, 1.5, 2.0, 3.0):\n    ax.plot(ppr, [pvt.z_factor_dak(tpr, p) for p in ppr], label=f'DAK, Tpr={tpr}')\n    ax.plot(ppr, [pvt.z_factor_hall_yarborough(tpr, p) for p in ppr], 'k:', lw=1)\nax.set_xlabel('pseudo-reduced pressure'); ax.set_ylabel('z'); ax.legend(); ax.set_title('DAK (colour) vs Hall-Yarborough (dotted)')\nplt.show()",
    "md:## 4. Black oil: properties above and below the bubble point\n35 °API oil, 0.75 gas gravity, initial GOR 650 scf/STB, 210 °F.",
    "p = np.linspace(200, 5000, 100)\nrows = [pvt.oil_properties(x, 210, 35, 0.75, 650) for x in p]\npb = rows[0]['pb_psia']\nprint(f'bubble point (Standing) = {pb:.0f} psia')\nfig, axs = plt.subplots(1, 3, figsize=(12, 3.6))\nfor ax, key, lab in zip(axs, ['Rs_scf_STB', 'Bo_rb_STB', 'mu_o_cp'], ['Rs, scf/STB', 'Bo, rb/STB', 'μo, cp']):\n    ax.plot(p, [r[key] for r in rows]); ax.axvline(pb, ls='--', c='gray'); ax.set_xlabel('p, psia'); ax.set_ylabel(lab)\nplt.tight_layout(); plt.show()",
    "md:## 5. Standing vs Vasquez-Beggs",
    "for m in ('standing', 'vasquez_beggs'):\n    r = pvt.oil_properties(2000, 210, 35, 0.75, 650, method=m)\n    print(f\"{m:14s} pb={r['pb_psia']:7.0f}  Rs={r['Rs_scf_STB']:6.1f}  Bo={r['Bo_rb_STB']:.4f}\")",
    "md:## 6. SI inputs with pint\nPass quantities in any unit; petrokit converts them.",
    "pvt.z_factor(Q_(17.2, 'MPa'), Q_(88, 'degC'), 0.70)",
]

AHMED = [
    "md:# Reservoir engineering worked examples (Ahmed, *Reservoir Engineering Handbook*)\n\n"
    "Volumetrics, radial flow, IPR, transient pressure, material balance and waterflood "
    "displacement with `petrokit.reservoir`. Inputs are our own example data.",
    "import numpy as np\nimport matplotlib.pyplot as plt\nfrom petrokit import reservoir as res, pvt",
    "md:## 1. Volumetric oil in place\n320 acres, 45 ft net pay, 19% porosity, 24% water saturation, Boi = 1.32 rb/STB.",
    "N = res.ooip(area=320, h=45, porosity=0.19, swi=0.24, Boi=1.32)\nprint(f'OOIP = {N/1e6:.2f} MMSTB')",
    "md:## 2. Steady-state and pseudo-steady-state rate, effect of skin",
    "base = dict(k=80, h=45, mu=0.9, Bo=1.32, re=1490, rw=0.354)\nfor s in (-2, 0, 5, 10):\n    q = res.radial_rate_pseudosteady(p_avg=3200, pwf=2200, skin=s, **base)\n    print(f'skin {s:>3}: q = {q:7.0f} STB/d')",
    "md:## 3. Vogel IPR from one well test\nTest: 900 STB/d at pwf = 1,600 psia; average pressure 2,800 psia (saturated).",
    "qmax = res.vogel_qmax(900, 1600, 2800)\npwf = np.linspace(0, 2800, 60)\nplt.plot([res.vogel_ipr(x, 2800, qmax) for x in pwf], pwf)\nplt.xlabel('q, STB/d'); plt.ylabel('pwf, psia'); plt.title(f'Vogel IPR, AOF = {qmax:.0f} STB/d'); plt.show()",
    "md:## 4. Transient drawdown: Ei solution vs semilog approximation",
    "args = dict(pi=4200, q=500, mu=1.1, Bo=1.3, k=40, h=35, porosity=0.17, ct=14e-6)\nfor t in (0.1, 1, 10, 100):\n    print(f't={t:>6} h  Ei: {res.pressure_line_source(r=0.33, t=t, **args):7.1f}  log: {res.pwf_log_approximation(rw=0.33, t=t, **args):7.1f} psia')",
    "md:## 5. Havlena-Odeh material balance\nSynthetic production history of a solution-gas-drive reservoir, built with petrokit PVT, then solved back for N.",
    "p = np.array([3000, 2700, 2400, 2100, 1800, 1500])\nT, api, gg, rsb = 200, 33, 0.78, 560\nprops = [pvt.oil_properties(x, T, api, gg, rsb) for x in p]\nBo = np.array([x['Bo_rb_STB'] for x in props]); Rs = np.array([x['Rs_scf_STB'] for x in props])\nBg = np.array([pvt.gas_fvf(x, T, pvt.z_factor(x, T, gg), unit='bbl/scf') for x in p])\nN_true = 30e6\nRp = np.array([560, 700, 900, 1150, 1400, 1700])\nEo = (Bo - Bo[0]) + (Rs[0] - Rs) * Bg\nNp = N_true * Eo / (Bo + (Rp - Rs) * Bg)\nterms = res.havlena_odeh_terms(p, Np, Rp, Bo, Rs, Bg, Bo[0], Rs[0], Bg[0])\nfit = res.ooip_havlena_odeh(terms['F'], terms['Et'])\nprint(f\"N recovered = {fit['N_STB']/1e6:.2f} MMSTB (true 30.00), r² = {fit['r2']:.4f}\")",
    "md:## 6. Waterflood: Welge tangent and breakthrough",
    "for mu_o in (1, 3, 10, 30):\n    w = res.welge_tangent(mu_w=0.5, mu_o=mu_o, swc=0.2, sor=0.25)\n    print(f\"μo={mu_o:>3} cp  Swf={w['Swf']:.3f}  PV at breakthrough={w['PVi_bt']:.3f}  Ed={w['Ed_bt']:.3f}\")",
]

ADE = [
    "md:# Drilling worked examples (Bourgoyne et al., *Applied Drilling Engineering*)\n\n"
    "Hydrostatics, mud weighting, well control, hydraulics, bit hydraulics and pore/fracture "
    "pressure with `petrokit.drilling`. Inputs are our own example data.",
    "from petrokit import drilling as dr",
    "md:## 1. Hydrostatics and buoyancy",
    "print(f'10.5 ppg mud at 9,500 ft: {dr.hydrostatic_pressure(10.5, 9500):.0f} psi')\nprint(f'buoyancy factor in 10.5 ppg mud: {dr.buoyancy_factor(10.5):.3f}')",
    "md:## 2. Weighting up 900 bbl of 10.5 ppg mud to 12.0 ppg with barite",
    "for fixed in (False, True):\n    r = dr.barite_to_weight_up(900, 10.5, 12.0, final_volume_fixed=fixed)\n    print('final volume fixed' if fixed else 'volume grows    ', {k: round(v, 1) for k, v in r.items()})",
    "md:## 3. Kick analysis\nShut in at 11,200 ft TVD with 11.0 ppg mud: SIDPP 420 psi, SICP 610 psi, pit gain 22 bbl, 8.5 in hole, 6.5 in drill collars.",
    "cap = dr.annular_capacity(8.5, 6.5)\nLk = dr.kick_length_from_volume(22, cap)\nprint(f'kick height       {Lk:.0f} ft')\nprint('kick fluid       ', dr.kick_density(11.0, sicp=610, sidpp=420, kick_length=Lk))\nprint(f'formation pressure {dr.formation_pressure_from_kick(11.0, 420, 11200):.0f} psi')\nprint(f'kill mud weight    {dr.kill_mud_weight(11.0, 420, 11200):.2f} ppg')",
    "md:## 4. Circulating system: Bingham plastic losses and ECD\n12 ppg mud, PV 22 cp, YP 14 lbf/100ft², 420 gpm.",
    "pipe = dr.bingham_pipe_loss(420, d=3.826, rho=12, pv=22, yp=14, length=10500)\nann = dr.bingham_annulus_loss(420, d_hole=8.5, d_pipe=4.5, rho=12, pv=22, yp=14, length=10500)\nprint('drill pipe:', pipe['regime'], f\"{pipe['dp_psi']:.0f} psi\")\nprint('annulus:   ', ann['regime'], f\"{ann['dp_psi']:.0f} psi\")\nprint(f\"ECD at TD: {dr.ecd(12, ann['dp_psi'], 10500):.2f} ppg\")",
    "md:## 5. Bit hydraulics: three 13/32 nozzles",
    "dr.bit_hydraulics(420, 12, [13, 13, 13], bit_diameter_in=8.5, pump_pressure_psi=3200)",
    "md:## 6. Pore pressure from sonic (Eaton) and fracture gradient",
    "pp = dr.eaton_pore_pressure(depth=11000, observed=118, normal=92)\nfg = dr.fracture_gradient_eaton(pp['gradient_psi_ft'], poisson=0.33, overburden_grad=0.98)\nprint(f\"pore pressure {pp['emw_ppg']:.2f} ppg, fracture gradient {fg['emw_ppg']:.2f} ppg\")",
]

if __name__ == "__main__":
    for name, cells in [("01_pvt_mccain", MCCAIN), ("02_reservoir_ahmed", AHMED), ("03_drilling_bourgoyne", ADE)]:
        nbf.write(nb(cells), OUT / f"{name}.ipynb")
        print("wrote", name)

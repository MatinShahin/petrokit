"""Render the animated GIFs used in the README (assets/*.gif).

    pip install "petrokit[plot]"
    python scripts/make_gifs.py

Each animation is computed with petrokit itself, so the pictures are a
visual test of the library too.
"""
from __future__ import annotations

import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

from petrokit import drilling, petrophysics, production, reservoir

OUT = pathlib.Path(__file__).resolve().parents[1] / "assets"
OUT.mkdir(exist_ok=True)

INK = "#1f2933"
MUTED = "#7b8794"
ACCENT = "#d9480f"
BLUE = "#1c7ed6"
GREEN = "#2b8a3e"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": INK,
    "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titleweight": "bold", "axes.titlesize": 11,
})


def save(anim, name, fps):
    path = OUT / name
    anim.save(path, writer=PillowWriter(fps=fps), dpi=80)
    print("wrote", path, f"{path.stat().st_size / 1024:.0f} KB")


# ---------------------------------------------------------------- 1. drawdown (Ahmed)
def drawdown_gif():
    pi, q, mu, Bo, k, h, phi, ct = 4000.0, 800.0, 1.2, 1.3, 50.0, 30.0, 0.18, 12e-6
    times = np.geomspace(0.05, 200, 40)  # hours
    r = np.geomspace(0.3, 3000, 300)
    xy = np.linspace(-1500, 1500, 161)
    X, Y = np.meshgrid(xy, xy)
    R = np.maximum(np.hypot(X, Y), 0.3)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.2), gridspec_kw={"width_ratios": [1, 1.25]})
    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.14, top=0.86, wspace=0.45)
    fig.suptitle("Pressure drawdown around a producing well: line-source (Ei) solution",
                 color=INK, fontweight="bold")

    p_map = np.asarray(reservoir.pressure_profile_line_source(pi, q, mu, Bo, k, h, phi, ct, R.ravel(), times[0])).reshape(R.shape)
    im = ax1.imshow(p_map, extent=[-1500, 1500, -1500, 1500], origin="lower", cmap="magma",
                    vmin=3500, vmax=pi)
    ax1.plot(0, 0, marker="v", color="white", ms=7)
    ax1.set_xticks([]); ax1.set_yticks([])
    ax1.set_title("Plan view (3,000 ft square)")
    cb = fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.03)
    cb.set_label("psia")
    circ = plt.Circle((0, 0), 1, fill=False, ls="--", color="white", lw=1)
    ax1.add_patch(circ)

    ax2.set_xscale("log")
    ax2.set_xlim(r[0], r[-1]); ax2.set_ylim(2900, 4050)
    ax2.set_xlabel("distance from well, ft"); ax2.set_ylabel("pressure, psia")
    ax2.set_title("Pressure profile p(r, t)")
    ax2.grid(True, which="major", color="#e4e7eb", lw=0.8)
    ghost_lines = []
    (line,) = ax2.plot([], [], color=ACCENT, lw=2.4)
    ri_line = ax2.axvline(1, color=MUTED, ls="--", lw=1)
    label = ax2.text(0.97, 0.06, "", transform=ax2.transAxes, ha="right", color=INK)

    def frame(i):
        t = times[i]
        p = reservoir.pressure_profile_line_source(pi, q, mu, Bo, k, h, phi, ct, r, t)
        pm = np.asarray(reservoir.pressure_profile_line_source(pi, q, mu, Bo, k, h, phi, ct, R.ravel(), t)).reshape(R.shape)
        im.set_data(pm)
        if i % 8 == 0 and i:
            (g,) = ax2.plot(r, p, color=MUTED, lw=0.8, alpha=0.6)
            ghost_lines.append(g)
        line.set_data(r, p)
        ri = reservoir.radius_of_investigation(k, t, phi, mu, ct)
        ri_line.set_xdata([ri, ri])
        circ.set_radius(min(ri, 2100))
        label.set_text(f"t = {t:6.2f} h    r_inv = {ri:5.0f} ft\npwf = {p[0]:5.0f} psia")
        return im, line, ri_line, label, circ

    save(FuncAnimation(fig, frame, frames=len(times), blit=False), "drawdown.gif", fps=10)
    plt.close(fig)


# ---------------------------------------------------------------- 2. Buckley-Leverett (Ahmed)
def buckley_leverett_gif():
    mu_w, mu_o, swc, sor = 0.5, 3.0, 0.2, 0.2
    w = reservoir.welge_tangent(mu_w, mu_o, swc, sor)
    sw = np.linspace(swc, 1 - sor, 300)
    fw = reservoir.fractional_flow(sw, mu_w, mu_o, swc, sor)
    pvs = np.linspace(0.02, w["PVi_bt"] * 1.6, 40)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.2))
    fig.subplots_adjust(left=0.07, right=0.97, bottom=0.14, top=0.86, wspace=0.28)
    fig.suptitle("Waterflood front: Buckley-Leverett with Welge's tangent", color=INK, fontweight="bold")

    ax1.plot(sw, fw, color=BLUE, lw=2.2, label="fractional flow fw")
    xs = np.array([swc, w["Sw_avg_bt"]])
    ax1.plot(xs, (xs - swc) / (w["Sw_avg_bt"] - swc), color=ACCENT, lw=1.5, ls="--", label="Welge tangent")
    ax1.plot(w["Swf"], w["fw_front"], "o", color=ACCENT)
    ax1.annotate(f"front Sw = {w['Swf']:.2f}", (w["Swf"], w["fw_front"]), xytext=(10, -22),
                 textcoords="offset points", color=ACCENT)
    ax1.set_xlim(swc - 0.02, 1 - sor + 0.02); ax1.set_ylim(0, 1.05)
    ax1.set_xlabel("water saturation Sw"); ax1.set_ylabel("fw")
    ax1.set_title("Fractional flow (μo/μw = 6)")
    ax1.legend(frameon=False, loc="upper left")

    ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
    ax2.set_xlabel("dimensionless distance from injector to producer"); ax2.set_ylabel("Sw")
    ax2.set_title("Saturation profile")
    ax2.axvline(1.0, color=MUTED, lw=1)
    ax2.text(0.985, 0.95, "producer", rotation=90, ha="right", va="top", color=MUTED)
    fill = [ax2.fill_between([0, 1], [swc, swc], color=BLUE, alpha=0.25)]
    (line,) = ax2.plot([], [], color=BLUE, lw=2.4)
    label = ax2.text(0.04, 0.06, "", transform=ax2.transAxes, color=INK)

    def frame(i):
        pv = pvs[i]
        prof = reservoir.buckley_leverett_profile(pv, mu_w, mu_o, swc, sor)
        x, s = np.asarray(prof["xD"]), np.asarray(prof["Sw"])
        x = np.concatenate([[0.0], x]); s = np.concatenate([[1 - sor], s])
        x = np.clip(x, 0, 1.0)
        line.set_data(x, s)
        fill[0].remove()
        fill[0] = ax2.fill_between(x, s, color=BLUE, alpha=0.25)
        status = "after breakthrough" if pv > w["PVi_bt"] else "before breakthrough"
        label.set_text(f"PV injected = {pv:.2f}  ({status})")
        return line, label

    save(FuncAnimation(fig, frame, frames=len(pvs), blit=False), "buckley_leverett.gif", fps=8)
    plt.close(fig)


# ---------------------------------------------------------------- 3. mud-weight window (Bourgoyne)
def mud_window_gif():
    depth = np.linspace(1000, 14000, 260)
    # synthetic sonic log: normal compaction trend, undercompacted below 9,000 ft
    dt_normal = 200 * np.exp(-1.1e-4 * depth) + 50
    dt_obs = dt_normal * (1 + 0.28 / (1 + np.exp(-(depth - 9500) / 500)))
    pore = np.array([drilling.eaton_pore_pressure(D, o, n)["emw_ppg"] for D, o, n in zip(depth, dt_obs, dt_normal)])
    ov = 0.85 + 0.15 * (depth / depth.max())  # overburden gradient, psi/ft
    pois = 0.25 + 0.15 * (depth / depth.max())
    frac = np.array([drilling.fracture_gradient_eaton(p * 0.052, nu, o)["emw_ppg"]
                     for p, nu, o in zip(pore, pois, ov)])
    mud = pore + 0.5  # trip margin

    fig, ax = plt.subplots(figsize=(6.4, 6.0))
    fig.subplots_adjust(left=0.13, right=0.96, bottom=0.1, top=0.88)
    ax.set_title("Drilling window: pore pressure (Eaton) to fracture gradient", color=INK)
    ax.set_xlim(8, 19); ax.set_ylim(14000, 1000)
    ax.set_xlabel("equivalent mud weight, ppg"); ax.set_ylabel("true vertical depth, ft")
    ax.grid(True, color="#e4e7eb", lw=0.8)
    (lp,) = ax.plot([], [], color=BLUE, lw=2.2, label="pore pressure")
    (lf,) = ax.plot([], [], color=ACCENT, lw=2.2, label="fracture gradient")
    (lm,) = ax.plot([], [], color=GREEN, lw=1.6, ls="--", label="mud weight (+0.5 ppg)")
    (bit,) = ax.plot([], [], marker="v", color=INK, ms=11, ls="none")
    ax.legend(frameon=False, loc="lower left")
    label = ax.text(0.97, 0.97, "", transform=ax.transAxes, ha="right", va="top", color=INK)
    win = [None]
    frames = np.linspace(8, len(depth) - 1, 45).astype(int)

    def frame(j):
        i = frames[j]
        d = depth[: i + 1]
        lp.set_data(pore[: i + 1], d); lf.set_data(frac[: i + 1], d); lm.set_data(mud[: i + 1], d)
        bit.set_data([mud[i]], [depth[i]])
        if win[0] is not None:
            win[0].remove()
        win[0] = ax.fill_betweenx(d, pore[: i + 1], frac[: i + 1], color=GREEN, alpha=0.08)
        margin = frac[i] - mud[i]
        label.set_text(f"bit at {depth[i]:6,.0f} ft\npore {pore[i]:4.1f} ppg   frac {frac[i]:4.1f} ppg\n"
                       f"kick margin to fracture {margin:3.1f} ppg")
        return lp, lf, lm, bit, label

    save(FuncAnimation(fig, frame, frames=len(frames), blit=False), "mud_window.gif", fps=8)
    plt.close(fig)


# ---------------------------------------------------------------- 4. nodal analysis (production)
def nodal_gif():
    J, pb, gor, api, gg = 2.2, 2600.0, 700.0, 35.0, 0.75
    pressures = np.linspace(3600, 1900, 24)
    well = dict(p_wh=250, gor=gor, api=api, gamma_g=gg, T_wh=110, T_bh=210, depth=8500, d_in=2.441,
                water_cut=0.2)
    q_vlp = np.linspace(80, 4200, 22)
    vlp = [production.tubing_pressure_traverse(q_oil=q, n_steps=30, **well)["pwf_psia"] for q in q_vlp]

    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    fig.subplots_adjust(left=0.12, right=0.96, bottom=0.12, top=0.88)
    ax.set_title("Nodal analysis as the reservoir depletes: Vogel IPR vs Beggs-Brill VLP", color=INK)
    ax.plot(q_vlp, vlp, color=BLUE, lw=2.4, label="VLP, 2-7/8\" tubing, 250 psi WHP")
    (ipr_l,) = ax.plot([], [], color=ACCENT, lw=2.4, label="IPR (composite)")
    (op,) = ax.plot([], [], "o", color=INK, ms=9, zorder=5)
    trail_q, trail_p = [], []
    (trail,) = ax.plot([], [], ":", color=MUTED, lw=1.2)
    ax.set_xlim(0, 4200); ax.set_ylim(0, 3800)
    ax.set_xlabel("oil rate, STB/d"); ax.set_ylabel("bottom-hole flowing pressure, psia")
    ax.grid(True, color="#e4e7eb", lw=0.8)
    ax.legend(frameon=False, loc="upper right")
    label = ax.text(0.03, 0.06, "", transform=ax.transAxes, color=INK)

    def frame(i):
        pr_ = pressures[i]
        pbe = min(pb, pr_)
        aof = J * (pr_ - pbe) + J * pbe / 1.8
        qs = np.linspace(0, aof * 0.999, 60)
        ipr_l.set_data(qs, [production.ipr_pwf(q, pr_, J, pb) for q in qs])
        vlp_i = np.interp(qs, q_vlp, vlp)
        diff = np.array([production.ipr_pwf(q, pr_, J, pb) for q in qs]) - vlp_i
        idx = np.where(np.diff(np.sign(diff)) < 0)[0]
        if len(idx):
            j = idx[-1]
            f = diff[j] / (diff[j] - diff[j + 1])
            q_op = qs[j] + f * (qs[j + 1] - qs[j])
            p_op = production.ipr_pwf(q_op, pr_, J, pb)
            op.set_data([q_op], [p_op]); trail_q.append(q_op); trail_p.append(p_op)
            trail.set_data(trail_q, trail_p)
            label.set_text(f"reservoir pressure {pr_:5.0f} psia\noperating point {q_op:5.0f} STB/d at {p_op:5.0f} psia")
        else:
            op.set_data([], [])
            label.set_text(f"reservoir pressure {pr_:5.0f} psia\nno intersection: well cannot flow, needs artificial lift")
        return ipr_l, op, trail, label

    save(FuncAnimation(fig, frame, frames=len(pressures), blit=False), "nodal.gif", fps=4)
    plt.close(fig)


# ---------------------------------------------------------------- 5. log quick-look (petrophysics), static
def quicklook_png():
    las = petrophysics.read_las(str(OUT.parent / "examples" / "data" / "synthetic_well.las"))
    c = las["curves"]
    r = petrophysics.quicklook(c["DEPT"], c["GR"], c["RT"], c["RHOB"], c["NPHI"], rw=0.05)
    z = np.asarray(r["depth"], float)
    fig, axs = plt.subplots(1, 5, figsize=(10, 6.2), sharey=True)
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.1, top=0.86, wspace=0.08)
    fig.suptitle("Quick-look interpretation of a LAS file with petrokit.petrophysics", color=INK, fontweight="bold")
    axs[0].plot(c["GR"], z, color=GREEN, lw=0.8); axs[0].set_xlabel("GR, API"); axs[0].set_xlim(0, 150)
    axs[1].semilogx(c["RT"], z, color=INK, lw=0.8); axs[1].set_xlabel("RT, ohm·m"); axs[1].set_xlim(0.2, 200)
    axs[2].plot(c["RHOB"], z, color=ACCENT, lw=0.8); axs[2].set_xlim(1.95, 2.95); axs[2].set_xlabel("RHOB, g/cc")
    t2 = axs[2].twiny(); t2.plot(c["NPHI"], z, color=BLUE, lw=0.8, ls="--"); t2.set_xlim(0.45, -0.15)
    t2.set_xlabel("NPHI", color=BLUE)
    phie = np.nan_to_num(np.asarray(r["phie"], float)); sw = np.nan_to_num(np.asarray(r["sw"], float))
    vsh = np.nan_to_num(np.asarray(r["vsh"], float))
    axs[3].fill_betweenx(z, 0, vsh, color="#a6a6a6", label="Vsh")
    axs[3].fill_betweenx(z, 1 - phie, 1, color=BLUE, alpha=0.5, label="φe")
    axs[3].set_xlim(0, 1); axs[3].set_xlabel("volume fraction"); axs[3].legend(frameon=True, fontsize=8, loc="upper left")
    axs[4].plot(sw, z, color=BLUE, lw=0.9); axs[4].set_xlim(0, 1); axs[4].set_xlabel("Sw")
    pay = np.asarray(r["net_pay"])
    axs[4].fill_betweenx(z, 0, 1, where=pay, color=ACCENT, alpha=0.25, label="net pay")
    axs[4].legend(frameon=False, fontsize=8, loc="lower right")
    for a in axs:
        a.grid(True, color="#e4e7eb", lw=0.6)
    axs[0].invert_yaxis(); axs[0].set_ylabel("depth, ft")
    s = r["summary"]
    axs[4].set_title(f"net pay {s['net_pay_ft']:.0f} ft\nφ {s['phi_avg_pay']:.2f}  Sw {s['sw_avg_pay']:.2f}", fontsize=9)
    fig.savefig(OUT / "quicklook.png", dpi=90)
    plt.close(fig)
    print("wrote", OUT / "quicklook.png")


if __name__ == "__main__":
    nodal_gif()
    quicklook_png()
    drawdown_gif()
    buckley_leverett_gif()
    mud_window_gif()

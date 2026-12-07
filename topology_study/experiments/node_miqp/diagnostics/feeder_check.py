"""E15 checks of the real-feeder case (ptid.runs.feeder_case): the case against the dataset, the loads, and the
three-phase LinDistFlow against an exact four-wire sweep on the same feeder and loads.

    python -B experiments/node_miqp/diagnostics/feeder_check.py [layout] [seed] [index]
    python -B experiments/node_miqp/diagnostics/feeder_check.py plot     (figures/e15_f397_grid.png, e15_real_feeders.png,
                                                                          e15_ieee_grid.png)
    python -B experiments/node_miqp/diagnostics/feeder_check.py plot_tree    (figures/e15_f397_tree.png: F397's reduced
                                                                          tree and the seed-81 results)

Exact sweep: phase-to-neutral voltages V_i,phi = V0 e^{j theta_phi} - sum_{j, psi} Z[i phi, j psi] I_j,psi with
Z = sum over shared elements of z_p delta + z_n (the neutral carries the return of every phase current; no shunts),
I = conj(S / V), iterated to 1e-12. LinDistFlow linearizes |V|^2 at 1 pu with the phases 120 degrees apart."""
import sys

import numpy as np

from ptid.cases import edp_feeder as E
from ptid.runs.feeder_case import make_feeder
from ptid.runs.node_study import BASE_KV, BASE_KW, BASE_MVA, Simulator, model_of


def exact(f, p, q, v0):
    spec, zb, n = E.spec(f.feeder), BASE_KV**2/BASE_MVA, f.n
    Mz = lambda z: (np.eye(3)*complex(z[0], z[1])+np.ones((3, 3))*complex(z[2], z[3]))/zb
    km = f.kid_meters()
    shared = [(range(n), Mz(E.path(f.feeder, spec["pcc"], spec["cabinet"])))]
    for inside, a, b, _ in spec["roots"]:
        shared.append(([i for j in inside for i in km[j]], Mz(E.path(f.feeder, a, b))))
    for j, ((bus, junction), meters) in enumerate(zip(spec["kids"], km)):
        if f.kept(j):
            shared.append((meters, Mz(E.path(f.feeder, junction, bus))))
    Z = np.zeros((3*n, 3*n), complex)
    for meters, m in shared:
        idx = np.array([3*i+ph for i in meters for ph in range(3)])
        Z[np.ix_(idx, idx)] += np.tile(m, (len(meters), len(meters)))
    r, phases = f.services(), f.meter_phases()
    for i in range(n):
        ph = list(phases[i])
        Z[np.ix_([3*i+a for a in ph], [3*i+b for b in ph])] += Mz((r[i]/2, .4*r[i]/2, r[i]/2, .4*r[i]/2))[np.ix_(ph, ph)]
    S = np.zeros((len(p), 3*n), complex)
    for i, ph in enumerate(phases):
        for a in ph:
            S[:, 3*i+a] = 3*(p[:, i]+1j*q[:, i])/len(ph)
    src = np.asarray(v0)[:, None]*np.tile(np.exp(1j*E.THETA), n)[None, :]
    V = src.copy()
    for _ in range(200):
        new = src-np.conj(S/V) @ Z.T
        err, V = np.max(np.abs(new-V)), new
        if err < 1e-12:
            break
    m = np.abs(V).reshape(len(p), n, 3)
    return np.stack([m[:, i, list(ph)].mean(axis=1) for i, ph in enumerate(phases)], axis=1)


def main(layout="F397", seed=81, index=0):
    f = make_feeder(layout, int(seed), int(index))
    print(f.name, "n", f.n, "start hour", f.start, "hours", f.hours, "check", E.check(f.feeder))
    true = f.truth()[0]
    print("truth:", sorted(len(C) for C in true), " dropped buses:", f.drop)
    print("root lines (phase r, ohm):", [(len(c), round(r, 6)) for c, r, _ in [(f.root_lines()[k], *f.roots[k][1:])
                                                                            for k in range(len(f.roots))]])
    p, q, v0 = f.loads()
    kw = p*BASE_KW
    pf = p[p > 0]/np.hypot(p, q)[p > 0]
    print(f"loads: mean {kw.mean():.3f} kW per meter, feeder peak {kw.sum(1).max():.1f} kW, max meter "
          f"{kw.max():.2f} kW, pf {np.nanmin(pf):.3f}-{np.nanmax(pf):.3f}, zero meters {np.flatnonzero(kw.max(0) == 0)}")
    v_lin, s = f.flow(p, q, v0)
    v_ex = exact(f, p, q, v0)
    drop = v0[:, None]-v_ex
    print(f"voltage: min {v_ex.min():.4f} pu, largest drop {drop.max()*100:.2f}%; LinDistFlow - exact: max "
          f"|d| {np.abs(v_lin-v_ex).max():.2e} pu, {np.abs(v_lin-v_ex).max()/drop.max()*100:.2f}% of the largest drop")
    phases = f.meter_phases()
    for name, ph in (("phase 1", (0,)), ("phase 2", (1,)), ("phase 3", (2,)), ("3-phase", (0, 1, 2))):
        idx = [i for i, x in enumerate(phases) if tuple(x) == ph]
        print(f"  {name}: {len(idx)} meters, mean drop {drop[:, idx].mean()*100:.3f}%")
    data = Simulator(f).history()
    model, load = model_of(data)
    from ptid.method.model import balance, load_share
    u = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])
    loss = (s.real-p.sum(1)).mean()/p.sum(1).mean()
    print(f"history: {data['P'].shape}; losses {loss*100:.2f}% of the metered power; the gate's share "
          f"{load_share(data['P'], u)*100:+.2f}% (gate 1%), PCC load modelled: {load}")
    # the cabinet lines' size in the readings: the voltage change they cause at their meters, over the meter noise
    for k, (C, (_, r, _)) in enumerate(zip(f.root_lines(), f.roots)):
        flow = p[:, list(C)].sum(1)
        print(f"  cabinet line {k} ({len(C)} meters, {r*1e3:.3f} mOhm): drop at its meters, mean "
              f"{(2*r/(BASE_KV**2/BASE_MVA)*flow).mean()*100:.4f}% (balanced view), meter noise 0.05%")


def plot(out="experiments/node_miqp/figures/e15_f397_grid.png"):
    """The feeder as the dataset draws it (Buscord_indexed.txt, metres): every bus and element below the transformer,
    the loaded buses with their meters, the two target lines (blue) and the three 1 m bus cables (red), with zoomed
    windows of the junctions where those cables sit."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fd = "39_7"
    t = E.tree(fd)
    xy = {}
    for line in (E.RUN/"Buscord_indexed.txt").read_text().splitlines():
        a = line.split()
        if len(a) == 3 and a[0] not in xy:
            xy[a[0]] = (float(a[1]), float(a[2]))
    buses = ["39", *t]
    x0, y0 = xy["39"]
    P = {b: (xy[b][0]-x0, xy[b][1]-y0) for b in buses}
    meters = {b: n for b, n in zip(("1036", "1034", "1033", "1030"), (15, 18, 22, 13))}
    target = {("1035", "1032"): "18.2 m, 3.83 mOhm\n53 meters below", ("1032", "1031"): "8.9 m, 1.88 mOhm\n35 meters below"}
    stubs = {("1035", "1036"), ("1032", "1034"), ("1031", "1033")}
    fig = plt.figure(figsize=(12, 9))
    gs = fig.add_gridspec(3, 2, width_ratios=[1.25, 1], hspace=.35, wspace=.15)
    main = fig.add_subplot(gs[:, 0])
    zooms = [fig.add_subplot(gs[k, 1]) for k in range(3)]

    def draw(a, zoom):
        for b, (par, z) in t.items():
            u, v = (par, b)
            L = 1000*z[0]/.21 if abs(z[0]-z[2]) < 1e-12 else None
            col, lw, ls = "0.45", 1.6, "-"
            if (u, v) in target:
                col, lw = "#1f5fa8", 4
            elif (u, v) in stubs:
                col, lw, ls = "#c0392b", 4, "-"
            a.plot(*zip(P[u], P[v]), color=col, lw=lw, ls=ls, solid_capstyle="round", zorder=2)
        for b in buses:
            x, y = P[b]
            if b in meters:
                a.scatter(x, y, s=40+8*meters[b] if not zoom else 260, marker="s", color="#f0b429", ec="k", zorder=4)
            else:
                a.scatter(x, y, s=18 if not zoom else 60, color="k", zorder=3)
        a.set_aspect("equal")
        a.grid(alpha=.25)
    draw(main, False)
    sx, sy = P["39"]
    main.scatter(sx, sy, s=160, marker="^", color="k", zorder=5)
    main.annotate("transformer TD400895\n(630 kVA), LV bus 39 = PCC", (sx, sy), (sx-60, sy-12), fontsize=9,
                  arrowprops=dict(arrowstyle="-", color="0.4"))
    offset = {"1036": (-62, 4), "1034": (-62, -2), "1033": (-62, -9), "1030": (-48, -6)}
    for b, n in meters.items():
        x, y = P[b]
        main.annotate(f"bus {b}: {n} meters", (x, y), (x+offset[b][0], y+offset[b][1]), fontsize=9,
                      arrowprops=dict(arrowstyle="-", color="0.5"))
    for (u, v), txt in target.items():
        (x1, y1), (x2, y2) = P[u], P[v]
        main.annotate(f"target {u}->{v}\n{txt}", ((x1+x2)/2, (y1+y2)/2),
                      ((x1+x2)/2+14, (y1+y2)/2+(14 if u == "1035" else -16)),
                      fontsize=9, color="#1f5fa8", arrowprops=dict(arrowstyle="-", color="#1f5fa8"))
    windows = [("1035", "1036"), ("1032", "1034"), ("1031", "1033")]
    for k, (j, b) in enumerate(windows):
        cx, cy = P[j]
        main.add_patch(plt.Rectangle((cx-3, cy-3), 6, 6, fill=False, ec="#c0392b", lw=1.2, zorder=6))
        main.text(cx+4, cy-1, f"zoom {k+1}", color="#c0392b", fontsize=8, va="center")
    main.set_xlabel("east (m, from bus 39)")
    main.set_ylabel("north (m, from bus 39)")
    main.set_title("Feeder 39_7 as in the dataset's GIS coordinates\n26 buses, 25 elements; blue: the two target lines; "
                   "red: the three 1 m bus cables, dropped from the case", fontsize=10)
    main.set_xlim(-75, 60)
    for k, (a, (j, b)) in enumerate(zip(zooms, windows)):
        draw(a, True)
        cx, cy = P[j]
        a.set_xlim(cx-2.5, cx+2.5)
        a.set_ylim(cy-1.6, cy+1.6)
        z = E.path(fd, j, b)
        a.text(*P[j], f"  junction {j}", fontsize=8, va="bottom")
        a.text(P[b][0], P[b][1]-.45, f"bus {b} ({meters[b]} meters)", fontsize=8, ha="center", va="top")
        (x1, y1), (x2, y2) = P[j], P[b]
        a.text((x1+x2)/2, (y1+y2)/2+.25, f"{1000*z[0]/.21:.2f} m, {1e3*z[0]:.2f} mOhm", color="#c0392b",
               fontsize=9, ha="center")
        a.set_title(f"zoom {k+1}: {j} -> {b}, ill (a tenth of the 9 m target): dropped", fontsize=9, color="#c0392b")
        a.tick_params(labelsize=7)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(out)


def plot_all(out="experiments/node_miqp/figures/e15_real_feeders.png"):
    """The four real-feeder layouts in their GIS coordinates: every element (grey), the junction lines (blue, with
    meters behind and milliohm a conductor), the loaded buses' own cables holding 2 or more meters (green), dropped
    lines (red), loaded buses (squares, area by meters)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from ptid.runs.feeder_case import LAYOUTS
    xy = {}
    for line in (E.RUN/"Buscord_indexed.txt").read_text().splitlines():
        a = line.split()
        if len(a) == 3 and a[0] not in xy:
            xy[a[0]] = (float(a[1]), float(a[2]))
    titles = {"F397": "TD400895 feeder51 (case note)", "F34": "TD006563 feeder34 (like A2s)",
              "F95": "TD009183 feeder95 (like A2p)", "F83": "TD008656 feeder83 (like A1)"}
    fig, axes = plt.subplots(2, 2, figsize=(13, 12))
    for a, (layout, fd) in zip(axes.ravel(), ((k, v) for k, v in LAYOUTS.items() if k in titles)):
        t, sp = E.tree(fd), E.spec(fd)
        x0, y0 = xy[sp["pcc"]]
        P = {b: (xy[b][0]-x0, xy[b][1]-y0) for b in [sp["pcc"], *t]}
        size = {}
        for c in E.customers(fd):
            size[c[1]] = size.get(c[1], 0)+1

        def segs(u, v):                          # the elements from u down to v
            out, at = [], v
            while at != u:
                out.append((t[at][0], at))
                at = t[at][0]
            return out
        for b, (par, _) in t.items():
            a.plot(*zip(P[par], P[b]), color="0.7", lw=1, zorder=1)
        for inside, u, v, _ in sp["roots"]:
            n_in = sum(size[sp["kids"][k][0]] for k in inside)
            for e in segs(u, v):
                a.plot(*zip(P[e[0]], P[e[1]]), color="#1f5fa8", lw=3.5, zorder=2)
            mx, my = P[v]
            a.annotate(f"{n_in} meters\n{1e3*E.path(fd, u, v)[0]:.2f} mOhm", P[v], (mx+8, my+4), fontsize=8,
                       color="#1f5fa8", arrowprops=dict(arrowstyle="-", color="#1f5fa8", lw=.6), zorder=6)
        for b, j in sp["kids"]:
            if j == b:
                continue
            col = "#c0392b" if b in sp["drop"] else "#2e8b57"
            if size[b] < 2 and b not in sp["drop"]:
                continue
            for e in segs(j, b):
                a.plot(*zip(P[e[0]], P[e[1]]), color=col, lw=2.5, zorder=2)
        for b, n in size.items():
            a.scatter(*P[b], s=20+6*n, marker="s", color="#f0b429", ec="k", lw=.6, zorder=4)
        a.scatter(*P[sp["pcc"]], s=120, marker="^", color="k", zorder=5)
        a.scatter(*P[sp["cabinet"]], s=40, color="k", zorder=5)
        a.set_aspect("equal", adjustable="datalim")
        a.grid(alpha=.25)
        n = sum(size.values())
        a.set_title(f"{layout}: {titles[layout]}\n{n} meters on {len(size)} buses; true lines "
                    f"{', '.join(str(len(C)) for C in sorted(make_feeder(layout, 81).truth()[0], key=len, reverse=True))}",
                    fontsize=10)
        a.tick_params(labelsize=7)
    fig.text(.5, .012, "triangle: transformer LV bus (PCC); black dot: the first junction; squares: buses with meters "
             "(area by meters); axes: metres from the PCC\nblue: junction lines (meters behind, resistance a conductor); "
             "green: a bus's own cable with 2 or more meters; dropped lines (< 1 milliohm, F397's three 1 m cables) are "
             "too short to see here", ha="center", fontsize=9)
    fig.tight_layout(rect=(0, .04, 1, 1))
    fig.savefig(out, dpi=150)
    print(out)


def plot_ieee(out="experiments/node_miqp/figures/e15_ieee_grid.png"):
    """The IEEE European LV Test Feeder in its coordinates: every element (grey), the true group lines (blue; labelled
    when 13 or more meters are behind), the two consecutive 2.0 milliohm lines 280 -> 373 and 373 -> 391 (orange), the
    junction lines under 1 milliohm that the derivation merges (red), customers (squares, by phase)."""
    import collections
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fd = "ieee"
    t, sp = E.tree(fd), E.spec(fd)
    xy = {r["Busname"]: (float(r["x"]), float(r["y"])) for r in E._csv("Buscoords.csv", 1)}
    x0, y0 = xy[sp["pcc"]]
    P = {b: (xy[b][0]-x0, xy[b][1]-y0) for b in [sp["pcc"], *t]}
    at = E.loads_at("ieee")
    ch = collections.defaultdict(list)
    for b, (par, _) in t.items():
        ch[par].append(b)
    down = {}
    for b in reversed(list(_order(sp["head"], ch))):
        down[b] = len(at.get(b, ()))+sum(down[c] for c in ch[b])

    def segs(u, v):
        out, x = [], v
        while x != u:
            out.append((t[x][0], x))
            x = t[x][0]
        return out
    fig, a = plt.subplots(figsize=(13, 10))
    for b, (par, _) in t.items():
        a.plot(*zip(P[par], P[b]), color="0.75", lw=.9, zorder=1)
    marked = {("280", "373"), ("373", "391")}
    for inside, u, v, _ in sp["roots"]:
        col = "#e67e22" if (u, v) in marked else "#1f5fa8"
        for e in segs(u, v):
            a.plot(*zip(P[e[0]], P[e[1]]), color=col, lw=3 if (u, v) in marked else 2.2, zorder=2)
        if len(inside) >= 13 or (u, v) in marked:
            mx, my = P[v]
            a.annotate(f"{u}->{v}: {len(inside)} meters, {1e3*E.path(fd, u, v)[0]:.2f} mOhm", P[v], (mx+10, my+6),
                       fontsize=7.5, color=col, arrowprops=dict(arrowstyle="-", color=col, lw=.5), zorder=6)
    kept = {sp["cabinet"], *(r[2] for r in sp["roots"]), *(b for b, _ in sp["kids"])}
    keep = {b for b in t if at.get(b) or sum(1 for c in ch[b] if down[c]) >= 2}
    for b in keep - kept:                                   # junctions whose line is merged (< 1 milliohm)
        u = t[b][0]
        while u not in keep:
            u = t[u][0]
        if 1 < down[b] < len(sp["kids"]):
            for e in segs(u, b):
                a.plot(*zip(P[e[0]], P[e[1]]), color="#c0392b", lw=4, zorder=3)
            mx, my = P[b]
            a.annotate(f"{u}->{b}: {down[b]} meters, {1e3*E.path(fd, u, b)[0]:.2f} mOhm (< 1: merged)", P[b],
                       (mx-30, my-7), fontsize=7.5, color="#c0392b", ha="right",
                       arrowprops=dict(arrowstyle="-", color="#c0392b", lw=.5), zorder=6)
    colors = ["#f0b429", "#8e44ad", "#16a085"]
    for b, loads in at.items():
        for c in loads:
            a.scatter(*P[b], s=34, marker="s", color=colors[c[2][0]], ec="k", lw=.5, zorder=4)
    for k, ph in enumerate("ABC"):
        a.scatter([], [], s=34, marker="s", color=colors[k], ec="k", lw=.5, label=f"customer on phase {ph}")
    a.scatter(*P[sp["pcc"]], s=150, marker="^", color="k", zorder=5, label="transformer LV bus 1 (PCC)")
    a.scatter(*P[sp["cabinet"]], s=40, color="k", zorder=5, label=f"first junction (bus {sp['cabinet']})")
    a.plot([], [], color="#1f5fa8", lw=2.2, label="true group line (2 or more meters behind)")
    a.plot([], [], color="#e67e22", lw=3, label="280->373 and 373->391 (2.0 milliohm each)")
    a.plot([], [], color="#c0392b", lw=4, label="junction line under 1 milliohm (merged, not in the truth)")
    a.legend(fontsize=8, loc="lower right")
    a.set_aspect("equal", adjustable="datalim")
    a.grid(alpha=.25)
    a.set_xlabel("east (m, from bus 1)")
    a.set_ylabel("north (m, from bus 1)")
    a.set_title(f"FIEEE: IEEE European LV Test Feeder, {len(t)+1} buses, 55 single-phase customers; "
                f"{len(sp['roots'])} true group lines (labelled: 13 or more meters)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(out)


def plot_tree(rows="experiments/node_miqp/e15_3ph_81.jsonl", out="experiments/node_miqp/figures/e15_f397_tree.png"):
    """F397 as the method sees it: the reduced tree (transformer, junctions, loaded buses with their meters), each
    element's length and phase-conductor resistance, the three true lines (meter sets of 53, 35 and 13), and what SB
    and X240 report on each seed-81 load draw (every load three-phase)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import read_rows
    fd, spec = "39_7", E.spec("39_7")
    mohm = lambda a, b: 1e3*E.path(fd, a, b)[0]
    # bus: (x, y)
    P = {"39": (0, 0), "1035": (0, -2), "1032": (0, -4), "1031": (0, -6), "1036": (-2.2, -2), "1034": (-2.2, -4),
         "1033": (-2.2, -6), "1030": (0, -8)}
    meters = {"1036": 15, "1034": 18, "1033": 22, "1030": 13}
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(13, 7.2), gridspec_kw=dict(width_ratios=[1.05, 1]))
    blue, grey, red = "#1f5fa8", "#8a8985", "#c0392b"

    def edge(a, b, color, lw, text, side=1, ls="-"):
        (x0, y0), (x1, y1) = P[a], P[b]
        ax.plot([x0, x1], [y0, y1], color=color, lw=lw, ls=ls, solid_capstyle="round", zorder=1)
        ax.annotate(text, ((x0+x1)/2, (y0+y1)/2), xytext=(10*side, 0), textcoords="offset points",
                    ha="left" if side > 0 else "right", va="center", fontsize=8.5, color=color)
    edge("39", "1035", grey, 2, f"transformer TD400895 to the first junction\n{mohm('39', '1035'):.1f} mOhm "
         "(shared by all 68 meters: no line)")
    edge("1035", "1032", blue, 5, f"true line 1: 1035 -> 1032, 18.2 m, {mohm('1035', '1032'):.2f} mOhm\n"
         "53 meters below (buses 1034, 1033, 1030)")
    edge("1032", "1031", blue, 5, f"true line 2: 1032 -> 1031, 8.9 m, {mohm('1032', '1031'):.2f} mOhm\n"
         "35 meters below (buses 1033, 1030)")
    edge("1031", "1030", blue, 5, f"true line 3: 1031 -> 1030, 16.9 m, {mohm('1031', '1030'):.2f} mOhm\n"
         "13 meters (bus 1030)")
    for bus, j in (("1036", "1035"), ("1034", "1032"), ("1033", "1031")):
        (x0, y0), (x1, y1) = P[j], P[bus]
        ax.plot([x0, x1], [y0, y1], color=red, lw=1.5, ls=(0, (2, 1.5)), zorder=1)
        ax.annotate(f"~1 m cable, {mohm(j, bus):.2f} mOhm:\ndropped (meters at the junction)", P[bus],
                    xytext=(-18, 0), textcoords="offset points", ha="right", va="center", fontsize=8, color=red)
    ax.scatter(*P["39"], s=220, marker="^", color="black", zorder=3)
    for b in ("1035", "1032", "1031"):
        ax.scatter(*P[b], s=60, color="black", zorder=3)
        ax.annotate(f"junction {b}", P[b], xytext=(-8, 8), textcoords="offset points", ha="right", fontsize=8)
    for b, k in meters.items():
        ax.scatter(*P[b], s=260, marker="s", color="#efb22a", edgecolor="black", zorder=3)
        ax.annotate(f"bus {b}\n{k} meters", P[b], xytext=(0, -24), textcoords="offset points", ha="center",
                    va="top", fontsize=8.5)
    ax.annotate("LV bus 39 = PCC", P["39"], xytext=(12, 4), textcoords="offset points", fontsize=8.5)
    ax.set_xlim(-5.6, 6.2)
    ax.set_ylim(-9.4, 0.8)
    ax.axis("off")
    ax.set_title("F397: feeder 39_7 (EDP, TD400895), the reduced tree\n68 meters; every load three-phase in E15",
                 fontsize=10)
    # right: seed-81 results per draw
    true_sizes = {53: "line 1 (53)", 35: "line 2 (35)", 13: "line 3 (13)"}
    lines_out = []
    for r in read_rows(rows):
        f = mc.case_of(r["feeder"])
        if f.feeder != fd:
            continue
        true = [tuple(sorted(C)) for C in f.truth()[0]]
        bus_of = {i: b for b, ms in zip(("1036", "1034", "1033", "1030"), f.kid_meters()) for i in ms}
        lines_out.append((f.name.replace("main_edp_feeder_", ""), f.start, r, true, bus_of))
    from ptid.method import mast
    y = 0.97
    bx.axis("off")
    bx.text(0, y, "Seed 81, what each method reports (8 days, all loads three-phase)", fontsize=10, weight="bold",
            transform=bx.transAxes, va="top")
    y -= .07
    for name, start, r, true, bus_of in sorted(lines_out):
        bx.text(0, y, f"{name} (start hour {start})", fontsize=9.5, weight="bold", transform=bx.transAxes, va="top")
        y -= .05
        for arm in ("SB", "X240"):
            t = [tuple(sorted(C)) for C in r["arms"][arm]["tree"] if 1 < len(C) < 68]
            k = 68-mast.metrics([list(C) for C in t], [list(C) for C in true], 68)["mast_distance"]
            got = ", ".join(true_sizes[len(C)] for C in true if C in t) or "none"
            miss = ", ".join(true_sizes[len(C)] for C in true if C not in t) or "none"
            bx.text(.02, y, f"{'proposed (X240)' if arm == 'X240' else 'SB'}: MAST {k}/68; found {got}; missed {miss}",
                    fontsize=8.8, transform=bx.transAxes, va="top", color=blue if arm == "X240" else "black")
            y -= .045
            for C in t:
                if C in true:
                    continue
                comp = {}
                for i in C:
                    comp[bus_of[i]] = comp.get(bus_of[i], 0)+1
                txt = " + ".join(f"{v} of bus {b}" for b, v in sorted(comp.items()))
                bx.text(.05, y, f"extra line of {len(C)} meters: {txt}", fontsize=8.2, color=red,
                        transform=bx.transAxes, va="top")
                y -= .04
        y -= .03
    bx.text(0, y, "Buses 1036, 1034 and 1033 hang on ~1 m cables (dropped), so their meters sit at their junctions\n"
            "and have no line of their own. Line 3 (1031 -> 1030) has the largest resistance but only 13 meters.\n"
            "Both X240 draws put bus 1030 with part of bus 1033 instead of line 2 or line 3.",
            fontsize=8.2, color=grey, transform=bx.transAxes, va="top")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(out)


def plot_structure(layout, rows="experiments/node_miqp/e15_3ph_81.jsonl", out=None):
    """Any real-feeder layout's reduced tree (feeder_case.FeederCase): the trunk to the first junction, every junction
    line (blue: meters below, phase-conductor milliohm), each loaded bus's cable (green when it is a true line, grey
    with one meter, red dashed when dropped), and what SB and X240 report on each seed-81 draw in `rows`."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from ptid.method import mast
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import read_rows
    f = make_feeder(layout, 81, 0)
    fd, spec, km = f.feeder, E.spec(f.feeder), f.kid_meters()
    out = out or f"experiments/node_miqp/figures/e15_{layout.lower()}_tree.png"
    mohm = lambda a, b: 1e3*E.path(fd, a, b)[0]
    below = {spec["cabinet"]: f.n}
    ch = {spec["pcc"]: [spec["cabinet"]], spec["cabinet"]: []}
    for inside, a, b, _ in spec["roots"]:
        ch.setdefault(a, []).append(b)
        ch.setdefault(b, [])
        below[b] = sum(len(km[j]) for j in inside)
    for j, (bus, junction) in enumerate(spec["kids"]):
        ch.setdefault(junction, []).insert(0, ("kid", j))
    xy, nxt = {}, [0.]

    def place(node, depth):
        kids = ch.get(node, []) if not isinstance(node, tuple) else []
        for c in kids:
            place(c, depth+1)
        if kids:
            xy[node] = (sum(xy[c][0] for c in kids)/len(kids), -depth)
        else:
            xy[node] = (nxt[0], -depth)
            nxt[0] += 1.
    place(spec["pcc"], 0)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(14, 7.5), gridspec_kw=dict(width_ratios=[1.15, 1]))
    blue, green, grey, red = "#1f5fa8", "#2e8b57", "#8a8985", "#c0392b"

    def line(a, b, color, lw, text, ls="-"):
        (x0, y0), (x1, y1) = xy[a], xy[b]
        ax.plot([x0, x1], [y0, y1], color=color, lw=lw, ls=ls, solid_capstyle="round", zorder=1)
        left = isinstance(b, tuple) and x1 <= x0       # a bus cable to the left: its label on the left
        t = .62 if isinstance(b, tuple) else .5
        ax.annotate(text, (x0+t*(x1-x0), y0+t*(y1-y0)), xytext=(-8 if left else 8, 0), textcoords="offset points",
                    ha="right" if left else "left", va="center", fontsize=7.8, color=color)
    line(spec["pcc"], spec["cabinet"], grey, 2, f"trunk {mohm(spec['pcc'], spec['cabinet']):.2f} mOhm\n(all {f.n})")
    for k, (inside, a, b, _) in enumerate(spec["roots"]):
        line(a, b, blue, 5, f"junction line {k+1}: {below[b]} meters\n{mohm(a, b):.2f} mOhm")
    for j, (bus, junction) in enumerate(spec["kids"]):
        n_j, z = len(km[j]), mohm(junction, bus)
        if not f.kept(j):
            line(junction, ("kid", j), red, 1.5, f"{z:.2f} mOhm: dropped", ls=(0, (2, 1.5)))
        else:
            line(junction, ("kid", j), green if n_j >= 2 else grey, 3 if n_j >= 2 else 1.5,
                 f"{n_j} meter{'s' if n_j > 1 else ''}, {z:.2f} mOhm" + ("" if n_j >= 2 else "\n(one meter: no line)"))
        x, y = xy[("kid", j)]
        ax.scatter([x], [y], s=240, marker="s", color="#efb22a", edgecolor="black", zorder=3)
        ax.annotate(f"bus {bus}\n{n_j} meter{'s' if n_j > 1 else ''}", (x, y), xytext=(0, -16), textcoords="offset points",
                    ha="center", va="top", fontsize=8)
    for node in ch:
        if node != spec["pcc"] and not isinstance(node, tuple):
            ax.scatter(*xy[node], s=50, color="black", zorder=3)
            ax.annotate(node, xy[node], xytext=(-6, 6), textcoords="offset points", ha="right", fontsize=7.5)
    ax.scatter(*xy[spec["pcc"]], s=220, marker="^", color="black", zorder=3)
    ax.annotate(f"LV bus {spec['pcc']} = PCC", xy[spec["pcc"]], xytext=(10, 4), textcoords="offset points", fontsize=8)
    xs = [p[0] for p in xy.values()]
    ys = [p[1] for p in xy.values()]
    ax.set_xlim(min(xs)-1, max(xs)+1.6)
    ax.set_ylim(min(ys)-.9, .5)
    ax.axis("off")
    tx = next((r["transformer"] + " " + r["feeder"] for r in __import__("csv").DictReader(
        open("experiments/node_miqp/e15_feeder_screen.csv")) if r["head"] == spec["head"]), "")
    ax.set_title(f"{layout}: feeder {fd} (EDP, {tx}), the reduced tree\n{f.n} meters; true lines "
                 f"{', '.join(str(len(C)) for C in sorted(f.truth()[0], key=len, reverse=True))}", fontsize=10)
    bx.axis("off")
    y = .97
    bx.text(0, y, "Seed 81, what each method reports (8 days, all loads three-phase)", fontsize=10, weight="bold",
            transform=bx.transAxes, va="top")
    y -= .07
    bus_of = {i: spec["kids"][j][0] for j, ms in enumerate(km) for i in ms}
    for r in sorted(read_rows(rows), key=lambda r: r["feeder"]["name"]):
        g = mc.case_of(r["feeder"])
        if g.label.split("_")[2] != layout:
            continue
        true = [tuple(sorted(C)) for C in g.truth()[0]]
        bx.text(0, y, f"{g.name.replace('main_edp_feeder_', '')} (start hour {g.start})", fontsize=9.5, weight="bold",
                transform=bx.transAxes, va="top")
        y -= .045
        for arm in ("SB", "X240"):
            t = [tuple(sorted(C)) for C in r["arms"][arm]["tree"] if 1 < len(C) < g.n]
            k = g.n-mast.metrics([list(C) for C in t], [list(C) for C in true], g.n)["mast_distance"]
            got = ", ".join(str(len(C)) for C in true if C in t) or "none"
            miss = ", ".join(str(len(C)) for C in true if C not in t) or "none"
            bx.text(.02, y, f"{'proposed (X240)' if arm == 'X240' else 'SB'}: MAST {k}/{g.n}; true lines found {got}; "
                    f"missed {miss}", fontsize=8.5, transform=bx.transAxes, va="top",
                    color=blue if arm == "X240" else "black")
            y -= .04
            for C in t:
                if C in true:
                    continue
                comp = {}
                for i in C:
                    comp[bus_of[i]] = comp.get(bus_of[i], 0)+1
                bx.text(.05, y, f"extra line of {len(C)}: " + " + ".join(f"{v} of bus {b}" for b, v in
                                                                      sorted(comp.items())),
                        fontsize=7.8, color=red, transform=bx.transAxes, va="top")
                y -= .036
        y -= .025
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(out)


def _order(head, ch):
    out, todo = [], [head]
    while todo:
        b = todo.pop()
        out.append(b)
        todo.extend(ch[b])
    return out


if __name__ == "__main__":
    if sys.argv[1:2] == ["plot"]:
        plot()
        plot_all()
        plot_ieee()
    elif sys.argv[1:2] == ["plot_ieee"]:
        plot_ieee()
    elif sys.argv[1:2] == ["plot_tree"]:
        plot_tree()
    elif sys.argv[1:2] == ["plot_structure"]:
        for lay in sys.argv[2:]:
            plot_structure(lay)
    else:
        main(*sys.argv[1:])

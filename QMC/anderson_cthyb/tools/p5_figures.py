"""P5 figures: the (x, y) crossover maps and the Hartree--Fock comparison.

Usage
-----
    python tools/p5_hf.py --scan results/p5_coarse.jsonl --out results/p5_hf.json
    python tools/p5_figures.py --scan results/p5_coarse.jsonl --hf results/p5_hf.json \
                              --outdir results/p5_figures

Reads the merged scan file (see ``tools/p5_run.py --merge``) **and the separate Hartree--Fock
artifact** (see ``tools/p5_hf.py``) and writes

* ``p5_maps.png``     -- heatmaps of ``n_d``, ``D_occ``, ``M_loc^2``, ``chi_loc``, ``C_eff`` and
                         the Hartree--Fock comparison, each with the mean-field ``U_c`` arc drawn
                         on it *and labelled as the mean-field criterion, not a boundary*;
* ``p5_profiles.png``  -- the same quantities against ``y`` at each ``x``, with error bars, which
                         is where a crossover shows up as a smooth inflection;
* ``p5_table.json``   -- the numbers behind both, with uncertainties.

This lives in ``tools/`` and not ``src/`` because ``src/`` must never import ``matplotlib``: the
solver has to stay independent of all plotting code.  Nothing here feeds back into a measurement.

The HF panels come from ``results/p5_hf.json`` and not from the scan records.  Hartree--Fock is a
benchmark, ``AGENTS.md`` forbids it inside the CT-HYB solver, and the scan file therefore contains
solver output only; an earlier revision embedded an ``hf`` block in every record and failed the
architecture test.  ``--hf`` is required rather than optional, because "the HF panel is silently
missing" is the failure mode that looks like a completed figure.

What the colour scales are not
------------------------------
Spec section 1.3 and ``AGENTS.md`` both forbid reading a colour threshold as a phase boundary.
Every mapped quantity here varies smoothly; the maps are of the *magnitude of the moment
fluctuations* and of the double occupancy, and the panel titles say so.  Colour limits are set from
the data range with no "interesting" threshold chosen, and no contour is drawn at a hand-picked
level.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import textwrap

import numpy as np

import matplotlib
matplotlib.use("Agg")  # no display; this only ever writes files
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

from hartree_fock import analytic_critical_line  # noqa: E402
import phase_scan as ps  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p5_hf  # noqa: E402  (the HF benchmark tool; tools/ may import src/, never the reverse)

#: ``(key, panel title, units/meaning)``.  The titles state what each quantity is, because the
#: failure mode this project guards against is a reader supplying "order parameter" themselves.
PANELS = [
    ("n_d", r"$n_d = n_\uparrow + n_\downarrow$", "total impurity occupation"),
    ("D_occ", r"$D_{occ} = \langle n_\uparrow n_\downarrow\rangle$", "double occupancy"),
    ("M_loc^2", r"$M_{loc}^2 = \langle (n_\uparrow - n_\downarrow)^2\rangle$",
     "local-moment fluctuations (segment lengths)"),
    ("chi_loc", r"$\chi_{loc} = \int_0^\beta d\tau\, C_{zz}(\tau)$", "local spin susceptibility"),
    ("C_eff", r"$C_{eff} = 4\chi_{loc}/\beta$", "Curie weight: 1 free moment, 0 screened"),
    ("hf_m", r"HF $|m| = |n_\uparrow - n_\downarrow|/2$",
     "mean-field polarisation: the largest self-consistent root found, NOT a boundary"),
]


def load(path: str, hf_path: str) -> dict:
    """``{(x, y): record}`` from a merged scan file plus ``{(x, y): hf}`` from the HF artifact."""
    scan = ps.read_scan(path)
    if scan["manifest"] is None:
        raise SystemExit(f"{path}: no manifest -- not a scan file produced by tools/p5_run.py")
    points = {}
    for rec in scan["points"].values():
        points[(rec["params"]["x"], rec["params"]["y"])] = rec
    if not points:
        raise SystemExit(f"{path}: manifest present but no completed points")

    art = p5_hf.read(hf_path)
    # A panel quietly built from a stale HF artifact is worse than no panel: the two files would
    # then describe different scans and the comparison would look complete while comparing the
    # wrong thing.  The artifact records the hash of the scan it was built from, so this is checked
    # rather than assumed.  A missing --hf is caught here too, as an unreadable file.
    if art["manifest"] is None:
        raise SystemExit(f"{hf_path}: no manifest -- not an HF artifact produced by tools/p5_hf.py")
    actual = p5_hf.sha256(path)
    if art["manifest"]["source_scan_sha256"] != actual:
        raise SystemExit(
            f"{hf_path} was built from {art['manifest']['source_scan']} with sha256 "
            f"{art['manifest']['source_scan_sha256'][:16]}..., but {path} now hashes to "
            f"{actual[:16]}....  Re-run tools/p5_hf.py on this scan."
        )
    hf = {}
    for rec in art["points"].values():
        p = rec["params"]
        hf[(p["x"], p["y"])] = rec
    missing = sorted(set(points) - set(hf))
    if missing:
        raise SystemExit(f"{hf_path}: no HF record for {missing}; re-run tools/p5_hf.py on {path}")
    return {"manifest": scan["manifest"], "points": points, "hf": hf, "hf_manifest": art["manifest"]}


def grids(scan: dict, key: str) -> tuple:
    """``(x, y, Z, E)`` for one observable; ``E`` is zero where the quantity has no error."""
    points = scan["points"]
    xs = sorted({x for x, _ in points})
    ys = sorted({y for _, y in points})
    Z = np.full((len(ys), len(xs)), np.nan)
    E = np.zeros_like(Z)
    for (x, y), rec in points.items():
        i, j = ys.index(y), xs.index(x)
        if key == "hf_m":
            # The *polarised* seed's root, not the symmetric one's.  The symmetric branch is
            # identically m = 0 at every point -- it is a self-consistent root on both sides of
            # U_c (finding F4) -- so plotting it would give a panel of exact zeros that looks like
            # a working comparison.  Where the polarised seed relaxes back to the symmetric root
            # this is 0 and the point is genuinely unpolarised; where it does not, this is the
            # mean-field polarisation.  It is a property of a *root*, not a boundary: see
            # p5_hf.HF_CAVEAT and test_the_hf_criterion_and_the_polarised_root_are_kept_apart.
            Z[i, j] = abs(scan["hf"][(x, y)]["polarised_seed"]["m"])
        elif key == "C_eff":
            Z[i, j] = rec["observables"]["C_eff"]
        else:
            Z[i, j] = rec["observables"][key]["value"]
            E[i, j] = rec["observables"][key]["error"]
    return np.array(xs), np.array(ys), Z, E


def _uc_arc(xs: np.ndarray, gamma: float) -> tuple:
    """The mean-field ``U_c(x)`` arc, in ``(x, y)`` coordinates, as ``(x, y)`` arrays."""
    x = np.linspace(xs.min(), xs.max(), 801)
    u = np.asarray(analytic_critical_line(x, gamma=gamma), dtype=float)
    good = np.isfinite(u)
    return x[good], u[good]  # y = U/Gamma and Gamma = 1, so y_c(x) = U_c(x)


def _caveat(fig, text: str) -> None:
    """The interpretation guard, on the figure itself.

    ``matplotlib`` does not wrap ``fig.text`` reliably, so the lines are wrapped here; a caveat
    that runs off the edge of the image is a caveat nobody reads.
    """
    fig.text(0.5, 0.012, textwrap.fill(text, 150), ha="center", va="bottom",
             fontsize=8, color="0.25")


def maps(scan: dict, outpath: str) -> None:
    manifest = scan["manifest"]["config"]
    gamma = manifest["gamma"]
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.0))
    for ax, (key, label, meaning) in zip(axes.ravel(), PANELS):
        xs, ys, Z, E = grids(scan, key)
        # pcolormesh takes (y, x) with shading='nearest' so the cell centres are the points.
        mesh = ax.pcolormesh(xs, ys, Z, shading="nearest", cmap="viridis")
        ax.set_title(f"{label}\n{meaning}", fontsize=10)
        ax.set_xlabel(r"$x = -\epsilon_d/U$")
        ax.set_ylabel(r"$y = U/\Gamma$")
        # Ticks at the sampled points, not at round numbers: the grid is deliberately coarse, and
        # a reader must be able to see how coarse rather than read interpolated structure as data.
        ax.set_xticks(xs)
        ax.set_yticks(ys)
        cb = fig.colorbar(mesh, ax=ax, fraction=0.046, pad=0.03)
        cb.ax.tick_params(labelsize=8)
        ux, uy = _uc_arc(xs, gamma)
        if ux.size:
            ax.plot(ux, uy, "w--", lw=1.6, label=r"HF $U_c$ (mean-field, eq. 4.4)")
            ax.legend(fontsize=7, loc="upper right", framealpha=0.75)
    fig.suptitle(
        "P5 coarse scan -- local-moment crossover map, not a phase diagram",
        fontsize=13,
    )
    _caveat(
        fig,
        "Both axes are control parameters, not order parameters; "
        r"$\langle S_z\rangle \equiv 0$ at every point and is never an order parameter here. "
        "The dashed arc is where the Hartree-Fock linear-stability criterion $U N_0 = 1$ is met -- "
        "a mean-field artefact shown for comparison, and not a boundary of the interacting model. "
        f"$\\beta\\Gamma = {manifest['beta']:.0f}$, $D/\\Gamma = {manifest['D']:.0f}$, "
        f"$h = \\beta/n_\\tau = {manifest['h']:.5f}$ (lattice; $O(h)$ discretisation bias is "
        "not extrapolated away).",
    )
    fig.tight_layout(rect=(0, 0.045, 1, 0.965))
    fig.savefig(outpath, dpi=150)
    plt.close(fig)


def profiles(scan: dict, outpath: str) -> None:
    """The same quantities against ``y`` at fixed ``x``: a crossover is an inflection, not a jump."""
    manifest = scan["manifest"]["config"]
    gamma = manifest["gamma"]
    keys = [("C_eff", None), ("M_loc^2", "M_loc^2"), ("D_occ", "D_occ"), ("chi_loc", "chi_loc")]
    fig, axes = plt.subplots(1, 4, figsize=(18.0, 4.4))
    xs_all = sorted({x for x, _ in scan["points"]})
    cmap = plt.get_cmap("viridis")
    for ax, (key, obs) in zip(axes, keys):
        for j, x in enumerate(xs_all):
            pts = sorted((y, rec) for (xx, y), rec in scan["points"].items() if xx == x)
            if not pts:
                continue
            ys = np.array([y for y, _ in pts])
            if key == "C_eff":
                v = np.array([rec["observables"]["C_eff"] for _, rec in pts])
                e = np.zeros_like(v)
            else:
                v = np.array([rec["observables"][obs]["value"] for _, rec in pts])
                e = np.array([rec["observables"][obs]["error"] for _, rec in pts])
            ax.errorbar(ys, v, yerr=e, marker="o", ms=4, lw=1.2, capsize=2,
                        color=cmap(j / max(1, len(xs_all) - 1)), label=rf"$x={x:g}$")
        ax.set_xlabel(r"$y = U/\Gamma$")
        ax.set_title(key if key != "M_loc^2" else r"$M_{loc}^2$", fontsize=10)
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("value")
    axes[0].legend(fontsize=7, ncol=1)
    fig.suptitle("P5 coarse scan -- crossover diagnostics vs $y$ (smooth change, no jump)",
                 fontsize=12)
    _caveat(
        fig,
        "Error bars are $\\tau_{int}$/jackknife over correlated samples, not $\\sigma/\\sqrt{N}$. "
        "The variation with $y$ is smooth at this resolution; no feature here is reported as a "
        "critical point, and a finer $y$ grid would be needed before quoting a crossover scale. "
        f"$\\beta\\Gamma = {manifest['beta']:.0f}$, $h = {manifest['h']:.5f}$.",
    )
    fig.tight_layout(rect=(0, 0.06, 1, 0.94))
    fig.savefig(outpath, dpi=150)
    plt.close(fig)


def table(scan: dict, outpath: str) -> dict:
    """The plotted numbers, with uncertainties, as JSON."""
    manifest = scan["manifest"]["config"]
    rows = []
    for (x, y), rec in sorted(scan["points"].items()):
        o = rec["observables"]
        h = scan["hf"][(x, y)]
        row = {
            "x": x, "y": y, "U": rec["params"]["U"], "eps_d": rec["params"]["eps_d"],
            "n_up": o["n_up"]["value"], "n_dn": o["n_dn"]["value"], "n_d": o["n_d"]["value"],
            "D_occ": o["D_occ"]["value"], "D_occ_err": o["D_occ"]["error"],
            "M_loc^2": o["M_loc^2"]["value"], "M_loc^2_err": o["M_loc^2"]["error"],
            "chi_loc": o["chi_loc"]["value"], "chi_loc_err": o["chi_loc"]["error"],
            "C_eff": o["C_eff"],
            "sign": rec["sign"]["value"], "n_negative_sign": rec["n_negative_sign"],
            "tau_int_D_occ": o["D_occ"]["tau_int"], "tau_int_M_loc^2": o["M_loc^2"]["tau_int"],
            "tau_int_chi_loc": o["chi_loc"]["tau_int"],
            "n_eff_chi_loc": o["chi_loc"]["n_eff"],
            "chi2_over_dof": {k: v["ratio"] for k, v in rec["chi2_over_chains"].items()},
            "hf_symmetric_m": h["symmetric"]["m"],
            "hf_polarised_m": h["polarised_seed"]["m"],
            "hf_polarised_root_exists": h["polarised_root_exists"],
            "hf_U_c_linear_stability": h["U_c_linear_stability"],
            "hf_above_U_c": h["above_U_c"],
            "wall_seconds": rec["wall_seconds"],
        }
        rows.append(row)
    doc = {"config": manifest, "convention": ps.CONVENTION_NOTE,
           "hf_caveat": p5_hf.HF_CAVEAT, "hf_source": scan["hf_manifest"], "rows": rows}
    with open(outpath, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=1, sort_keys=True)
    return doc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--scan", required=True)
    ap.add_argument("--hf", required=True,
                    help="HF artifact from tools/p5_hf.py; required, not optional")
    ap.add_argument("--outdir", default="results/p5_figures")
    args = ap.parse_args(argv)

    scan = load(args.scan, args.hf)
    os.makedirs(args.outdir, exist_ok=True)
    maps(scan, os.path.join(args.outdir, "p5_maps.png"))
    profiles(scan, os.path.join(args.outdir, "p5_profiles.png"))
    table(scan, os.path.join(args.outdir, "p5_table.json"))
    print(f"{args.scan}: {len(scan['points'])} points -> {args.outdir}", flush=True)

    # A scan whose sign is not exactly 1 has a bug, not physics (AGENTS.md); say so loudly here
    # rather than letting it be discovered from a plot.
    bad = [k for k, r in scan["points"].items() if r["n_negative_sign"] or r["sign"]["value"] < 1.0]
    print(f"negative-sign points: {len(bad)}" + (f" {bad}" if bad else ""), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

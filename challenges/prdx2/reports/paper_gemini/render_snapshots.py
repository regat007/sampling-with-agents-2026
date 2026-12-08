"""Render publication-grade 3D molecular snapshots and quantitative panels for the PRDX2 mini-paper.

Uses true depth-sorted orthographic 3D projection (PyMOL/ChimeraX-style shaded spheres,
tapered bond cylinders, smooth Catmull-Rom backbone ribbon tubes, and dashed distance
monitors) all superposed into the exact 7KIZ chain A rigid-core reference frame.

Generates under challenges/prdx2/reports/paper_gemini/figures/:
  - fig1_active_site_snapshots.png  (6-panel 3D active-site comparison across FF, CYM, SOH, CYS, R127A, 3TJJ)
  - fig2_causal_evidence.png        (3-panel quantitative TMD release, work/energies, and 1 ns release traces)
  - fig4_cr_arm_and_his83.png       (2-panel dimer Cp-Cr' gap snapshot + His83-Asp46-Leu104 triad snapshot)
"""

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import index_to_one, three_to_index

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle, FancyBboxPatch

HERE = Path(__file__).resolve().parent
PRDX2 = HERE.parents[1]
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

REVISED_CORE = sorted((set(range(8, 41)) | set(range(70, 161))) - set(range(90, 97)) - set(range(143, 154)))
MOD_MAP = {"CSO": "C", "CSD": "C", "OCS": "C", "MSE": "M", "SOH": "C", "CYM": "C"}

# CPK-inspired high-contrast publication palette
ATOM_COLORS = {
    "C": "#64748b",
    "N": "#2563eb",
    "O": "#dc2626",
    "S": "#eab308",
}
ATOM_RADII = {
    "C": 0.42,
    "N": 0.45,
    "O": 0.44,
    "S": 0.62,
}

# Standard heavy-atom sidechain bonds (from CA outward)
SC_BONDS = {
    "CYS": [("CA", "CB"), ("CB", "SG")],
    "CYM": [("CA", "CB"), ("CB", "SG")],
    "SOH": [("CA", "CB"), ("CB", "SG"), ("SG", "OD")],
    "CSO": [("CA", "CB"), ("CB", "SG"), ("SG", "OD")],
    "ARG": [("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "NE"), ("NE", "CZ"), ("CZ", "NH1"), ("CZ", "NH2")],
    "ALA": [("CA", "CB")],
    "THR": [("CA", "CB"), ("CB", "OG1"), ("CB", "CG2")],
    "HIS": [("CA", "CB"), ("CB", "CG"), ("CG", "ND1"), ("ND1", "CE1"), ("CE1", "NE2"), ("NE2", "CD2"), ("CD2", "CG")],
    "HIP": [("CA", "CB"), ("CB", "CG"), ("CG", "ND1"), ("ND1", "CE1"), ("CE1", "NE2"), ("NE2", "CD2"), ("CD2", "CG")],
    "ASP": [("CA", "CB"), ("CB", "CG"), ("CG", "OD1"), ("CG", "OD2")],
    "LEU": [("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2"), ("CA", "C"), ("C", "O")],
    "PRO": [("N", "CA"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "N")],
}


def kabsch_fit(p: np.ndarray, q: np.ndarray):
    pc, qc = p.mean(0), q.mean(0)
    u, _, vt = np.linalg.svd((p - pc).T @ (q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    u[:, -1] *= d
    return u @ vt, pc, qc


def catmull_rom_chain(pts: np.ndarray, n_sub: int = 12) -> np.ndarray:
    """Smooth cubic Catmull-Rom spline passing exactly through CA points."""
    if len(pts) < 4:
        return pts
    ext = np.vstack([2 * pts[0] - pts[1], pts, 2 * pts[-1] - pts[-2]])
    out = []
    t = np.linspace(0.0, 1.0, n_sub, endpoint=False)[:, None]
    for i in range(1, len(ext) - 2):
        p0, p1, p2, p3 = ext[i - 1], ext[i], ext[i + 1], ext[i + 2]
        seg = 0.5 * (
            (2 * p1)
            + (-p0 + p2) * t
            + (2 * p0 - 5 * p1 + 4 * p2 - p3) * (t ** 2)
            + (-p0 + 3 * p1 - 3 * p2 + p3) * (t ** 3)
        )
        out.append(seg)
    out.append(pts[-1:])
    return np.vstack(out)


def load_cif_chain_atoms(cif_gz: Path, chain_id: str) -> dict[int, tuple[str, dict[str, np.ndarray]]]:
    with gzip.open(cif_gz, "rt", encoding="utf-8") as h:
        model = MMCIFParser(QUIET=True).get_structure("s", h)[0]
    ch = model[chain_id]
    out = {}
    for r in ch:
        if "CA" in r and (r.id[0] == " " or r.get_resname() in MOD_MAP):
            atoms = {a.get_name(): a.coord.astype(float) for a in r if not a.get_name().startswith("H")}
            out[int(r.id[1])] = (r.get_resname().strip(), atoms)
    return out


def load_openmm_end_atoms(model_name: str, state_xml_gz: Path, chain_id: str = "A") -> dict[int, tuple[str, dict[str, np.ndarray]]]:
    top_p = PRDX2 / "outputs" / "gemini" / "models" / model_name / "topology.cif.gz"
    with gzip.open(top_p, "rt", encoding="utf-8") as h:
        top = app.PDBxFile(h).topology
    with gzip.open(state_xml_gz, "rt", encoding="utf-8") as h:
        st = mm.XmlSerializer.deserialize(h.read())
    xyz = st.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    # Unwrap dimer cleanly relative to chain A core CA center using minimum image
    box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstrom)
    a_v, b_v, c_v = box[0], box[1], box[2]

    # Collect target chain atoms and unwrap relative to residue 127 CA
    ch_obj = next(c for c in top.chains() if c.id == chain_id)
    ref_pt = None
    for r in ch_obj.residues():
        if int(r.id) == 127:
            for a in r.atoms():
                if a.name == "CA":
                    ref_pt = xyz[a.index].copy()
    out = {}
    for r in ch_obj.residues():
        if r.name in ("HOH", "NA", "CL"):
            continue
        atoms = {}
        for a in r.atoms():
            if a.element is not None and a.element.symbol == "H":
                continue
            d = xyz[a.index] - ref_pt
            d -= c_v * np.round(d[2] / c_v[2])
            d -= b_v * np.round(d[1] / b_v[1])
            d -= a_v * np.round(d[0] / a_v[0])
            atoms[a.name] = ref_pt + d
        out[int(r.id)] = (r.name, atoms)
    return out


def load_openmm_dimer_atoms(model_name: str, state_xml_gz: Path) -> dict[str, dict[int, tuple[str, dict[str, np.ndarray]]]]:
    top_p = PRDX2 / "outputs" / "gemini" / "models" / model_name / "topology.cif.gz"
    with gzip.open(top_p, "rt", encoding="utf-8") as h:
        top = app.PDBxFile(h).topology
    with gzip.open(state_xml_gz, "rt", encoding="utf-8") as h:
        st = mm.XmlSerializer.deserialize(h.read())
    xyz = st.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstrom)
    a_v, b_v, c_v = box[0], box[1], box[2]

    # Anchor on A:51 CA so A:51 and partner B:172 stay in same minimum image
    ref_pt = None
    for c in top.chains():
        if c.id == "A":
            for r in c.residues():
                if int(r.id) == 51:
                    for a in r.atoms():
                        if a.name == "CA":
                            ref_pt = xyz[a.index].copy()
    dimer = {}
    for c in top.chains():
        if c.id not in ("A", "B"):
            continue
        out = {}
        for r in c.residues():
            if r.name in ("HOH", "NA", "CL"):
                continue
            atoms = {}
            for a in r.atoms():
                if a.element is not None and a.element.symbol == "H":
                    continue
                d = xyz[a.index] - ref_pt
                d -= c_v * np.round(d[2] / c_v[2])
                d -= b_v * np.round(d[1] / b_v[1])
                d -= a_v * np.round(d[0] / a_v[0])
                atoms[a.name] = ref_pt + d
            out[int(r.id)] = (r.name, atoms)
        dimer[c.id] = out
    return dimer


def load_3tjj_mapped_to_prdx2(ref_7kiz: dict) -> dict[int, tuple[str, dict[str, np.ndarray]]]:
    p_3tjj = PRDX2 / "outputs" / "claude" / "pdb_cache" / "3TJJ.cif.gz"
    with gzip.open(p_3tjj, "rt", encoding="utf-8") as h:
        ch = MMCIFParser(QUIET=True).get_structure("3tjj", h)[0]["A"]
    one = lambda rn: MOD_MAP.get(rn) or index_to_one(three_to_index(rn))
    r7_nums = sorted(ref_7kiz)
    seq7 = "".join(one(ref_7kiz[n][0]) for n in r7_nums)
    r3_list = [r for r in ch if "CA" in r and (r.id[0] == " " or r.get_resname() in MOD_MAP)]
    seq3 = "".join(one(r.get_resname()) for r in r3_list)
    aln = Align.PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                                open_gap_score=-10, extend_gap_score=-0.5).align(seq7, seq3)[0]
    mapped = {}
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for k in range(a1 - a0):
            r = r3_list[b0 + k]
            atoms = {a.get_name(): a.coord.astype(float) for a in r if not a.get_name().startswith("H")}
            mapped[r7_nums[a0 + k]] = (r.get_resname().strip(), atoms)
    return mapped


def align_chain_to_ref(chain_atoms: dict, ref_atoms: dict) -> dict:
    core_ok = [n for n in REVISED_CORE if n in chain_atoms and n in ref_atoms and "CA" in chain_atoms[n][1] and "CA" in ref_atoms[n][1]]
    p = np.array([chain_atoms[n][1]["CA"] for n in core_ok])
    q = np.array([ref_atoms[n][1]["CA"] for n in core_ok])
    rot, pc, qc = kabsch_fit(p, q)
    out = {}
    for n, (rn, ad) in chain_atoms.items():
        out[n] = (rn, {k: (v - pc) @ rot + qc for k, v in ad.items()})
    return out


def compute_active_site_camera(ref_7kiz: dict, ref_5ijt: dict) -> tuple[np.ndarray, np.ndarray]:
    """Compute orthonormal 3x3 camera basis (right, up, view_out) for clean active-site view."""
    c_origin = 0.45 * ref_7kiz[51][1]["CA"] + 0.35 * ref_7kiz[127][1]["CZ"] + 0.20 * ref_5ijt[51][1]["SG"]
    # x-axis (right): along Arg127 -> 5IJT LU Cys51 release direction so FF->LU swings cleanly right/up!
    v_x = ref_5ijt[51][1]["SG"] - ref_7kiz[127][1]["CZ"]
    v_x /= np.linalg.norm(v_x)
    # rough up: along helix axis (55 -> 48)
    v_up_hint = ref_7kiz[48][1]["CA"] - ref_7kiz[55][1]["CA"]
    v_z = np.cross(v_x, v_up_hint)
    v_z /= np.linalg.norm(v_z)
    v_y = np.cross(v_z, v_x)
    v_y /= np.linalg.norm(v_y)
    # Slight tilt for better 3D separation of Arg150 and Thr48
    ang = np.radians(18.0)
    v_y2 = np.cos(ang) * v_y + np.sin(ang) * v_z
    v_z2 = -np.sin(ang) * v_y + np.cos(ang) * v_z
    cam = np.vstack([v_x, v_y2, v_z2])  # rows = right, up, z_out
    return c_origin, cam


def draw_molecular_panel(
    ax,
    chain_atoms: dict,
    origin: np.ndarray,
    cam: np.ndarray,
    title: str,
    subtitle: str,
    ribbon_color: str,
    highlight_residues: list[tuple[int, str, str]],
    dist_monitors: list[tuple[tuple[int, str], tuple[int, str], str, str]],
    ghost_chain: dict | None = None,
    ghost_color: str = "#cbd5e1",
    extra_chain: dict | None = None,
    extra_color: str = "#d97706",
    loop_range: tuple[int, int] = (43, 60),
    xlim=(-9.5, 11.0),
    ylim=(-8.5, 9.5),
):
    """Depth-sorted PyMOL-style molecular rendering."""
    proj = lambda pt: (pt - origin) @ cam.T  # returns (x, y, z) where larger z is closer to viewer

    draw_items = []  # (z_depth, draw_fn)

    # Optional ghost FF backbone reference (thin translucent grey ribbon)
    if ghost_chain is not None:
        g_pts = np.array([proj(ghost_chain[n][1]["CA"]) for n in range(loop_range[0], loop_range[1] + 1) if n in ghost_chain])
        g_sp = catmull_rom_chain(g_pts, 10)
        for i in range(len(g_sp) - 1):
            p1, p2 = g_sp[i], g_sp[i + 1]
            z = 0.5 * (p1[2] + p2[2]) - 1.5
            draw_items.append((z, lambda a=ax, q1=p1, q2=p2: a.plot([q1[0], q2[0]], [q1[1], q2[1]],
                                                                    color=ghost_color, lw=3.0, alpha=0.45, solid_capstyle="round")))

    # Context background helices/strands near Arg127 (123-131) & Arg150 (145-154)
    for seg_range, seg_col, seg_lw in (((123, 131), "#cbd5e1", 3.6), ((145, 154), "#e2e8f0", 3.2)):
        pts = [proj(chain_atoms[n][1]["CA"]) for n in range(seg_range[0], seg_range[1] + 1) if n in chain_atoms]
        if len(pts) >= 4:
            sp = catmull_rom_chain(np.array(pts), 8)
            for i in range(len(sp) - 1):
                p1, p2 = sp[i], sp[i + 1]
                z = 0.5 * (p1[2] + p2[2]) - 0.5
                draw_items.append((z, lambda a=ax, q1=p1, q2=p2, sc=seg_col, lw=seg_lw:
                                   a.plot([q1[0], q2[0]], [q1[1], q2[1]], color=sc, lw=lw, alpha=0.85, solid_capstyle="round")))

    # Main Cp-loop + helix a2 ribbon (43-60), with 48-55 vividly colored
    for n1, n2 in zip(range(loop_range[0], loop_range[1]), range(loop_range[0] + 1, loop_range[1] + 1)):
        pass
    l_nums = [n for n in range(loop_range[0], loop_range[1] + 1) if n in chain_atoms]
    l_pts = np.array([proj(chain_atoms[n][1]["CA"]) for n in l_nums])
    l_sp = catmull_rom_chain(l_pts, 10)
    for i in range(len(l_sp) - 1):
        res_approx = l_nums[min(i // 10, len(l_nums) - 1)]
        p1, p2 = l_sp[i], l_sp[i + 1]
        z = 0.5 * (p1[2] + p2[2])
        is_active = 48 <= res_approx <= 55
        col = ribbon_color if is_active else "#94a3b8"
        lw = 5.6 if is_active else 3.8
        draw_items.append((z, lambda a=ax, q1=p1, q2=p2, c=col, w=lw: (
            a.plot([q1[0], q2[0]], [q1[1], q2[1]], color="#1e293b", lw=w + 1.3, solid_capstyle="round", alpha=0.55),
            a.plot([q1[0], q2[0]], [q1[1], q2[1]], color=c, lw=w, solid_capstyle="round"),
        )))

    # Optional superposed experimental chain (e.g. 3TJJ gold ribbon + CSO124/Arg200/Arg223)
    if extra_chain is not None:
        e_nums = [n for n in range(loop_range[0], loop_range[1] + 1) if n in extra_chain]
        e_pts = np.array([proj(extra_chain[n][1]["CA"]) for n in e_nums])
        e_sp = catmull_rom_chain(e_pts, 10)
        for i in range(len(e_sp) - 1):
            p1, p2 = e_sp[i], e_sp[i + 1]
            z = 0.5 * (p1[2] + p2[2]) + 0.1
            draw_items.append((z, lambda a=ax, q1=p1, q2=p2: (
                a.plot([q1[0], q2[0]], [q1[1], q2[1]], color="#78350f", lw=5.4, solid_capstyle="round", alpha=0.55),
                a.plot([q1[0], q2[0]], [q1[1], q2[1]], color=extra_color, lw=4.2, solid_capstyle="round", alpha=0.92),
            )))
        for res_n, sc_c in ((51, "#f59e0b"), (127, "#60a5fa"), (150, "#93c5fd")):
            if res_n not in extra_chain:
                continue
            rn, ad = extra_chain[res_n]
            bonds = SC_BONDS.get(rn, SC_BONDS.get("CYS"))
            for a1, a2 in bonds:
                if a1 in ad and a2 in ad:
                    p1, p2 = proj(ad[a1]), proj(ad[a2])
                    z = 0.5 * (p1[2] + p2[2]) + 0.15
                    draw_items.append((z, lambda a=ax, q1=p1, q2=p2, c=sc_c:
                                       a.plot([q1[0], q2[0]], [q1[1], q2[1]], color=c, lw=2.3, solid_capstyle="round")))
            for aname, coord in ad.items():
                if aname in ("N", "C", "O") and res_n != 104:
                    continue
                elem = "S" if aname.startswith("S") else ("N" if aname.startswith("N") else ("O" if aname.startswith("O") else "C"))
                p = proj(coord)
                rad = ATOM_RADII.get(elem, 0.35) * (0.95 if res_n == 51 and elem in ("S", "O") else 0.72)
                col = "#fbbf24" if (res_n == 51 and elem == "S") else ("#ea580c" if (res_n == 51 and elem == "O") else ATOM_COLORS.get(elem, sc_c))
                draw_items.append((p[2] + 0.2, lambda a=ax, q=p, r=rad, c=col: (
                    a.add_patch(Circle((q[0], q[1]), r, facecolor=c, edgecolor="#1e293b", lw=0.7, alpha=0.95)),
                    a.add_patch(Circle((q[0] - 0.28 * r, q[1] + 0.28 * r), 0.26 * r, facecolor="white", edgecolor="none", alpha=0.55)),
                )))

    # Highlighted sidechains (ball-and-stick with depth-sorted cylinders & shaded spheres)
    label_anchors = {}
    for res_n, sc_tint, lbl in highlight_residues:
        if res_n not in chain_atoms:
            continue
        rn, ad = chain_atoms[res_n]
        bonds = SC_BONDS.get(rn, [])
        for a1, a2 in bonds:
            if a1 in ad and a2 in ad:
                p1, p2 = proj(ad[a1]), proj(ad[a2])
                z = 0.5 * (p1[2] + p2[2]) + 0.05
                draw_items.append((z, lambda a=ax, q1=p1, q2=p2, c=sc_tint: (
                    a.plot([q1[0], q2[0]], [q1[1], q2[1]], color="#1e293b", lw=3.2, solid_capstyle="round", alpha=0.65),
                    a.plot([q1[0], q2[0]], [q1[1], q2[1]], color=c, lw=2.1, solid_capstyle="round"),
                )))
        used_atoms = {x for pair in bonds for x in pair}
        for aname in used_atoms:
            if aname not in ad:
                continue
            elem = "S" if aname.startswith("S") else ("N" if aname.startswith("N") else ("O" if aname.startswith("O") else "C"))
            p = proj(ad[aname])
            is_hero = (res_n == 51 and elem in ("S", "O")) or (res_n == 127 and aname in ("CZ", "NH1", "NH2"))
            rad = ATOM_RADII.get(elem, 0.36) * (1.15 if is_hero else 0.78)
            col = sc_tint if elem == "C" else ATOM_COLORS.get(elem, sc_tint)
            if res_n == 51 and aname == "OD":
                col = "#f97316"  # unmistakable orange sulfenic oxygen!
            draw_items.append((p[2] + 0.1, lambda a=ax, q=p, r=rad, c=col: (
                a.add_patch(Circle((q[0], q[1]), r, facecolor=c, edgecolor="#0f172a", lw=0.75)),
                a.add_patch(Circle((q[0] - 0.28 * r, q[1] + 0.28 * r), 0.28 * r, facecolor="white", edgecolor="none", alpha=0.60)),
            )))
        anchor_atom = next((k for k in ("SG", "CZ", "OG1", "NE2", "OD2", "CB", "CA") if k in ad), "CA")
        label_anchors[res_n] = (proj(ad[anchor_atom]), lbl, sc_tint)

    # Render everything back-to-front!
    draw_items.sort(key=lambda item: item[0])
    for _, fn in draw_items:
        fn()

    # Foreground dashed distance monitors with crisp pill badges
    for (r1, a1), (r2, a2), dcol, dlbl in dist_monitors:
        if r1 in chain_atoms and r2 in chain_atoms and a1 in chain_atoms[r1][1] and a2 in chain_atoms[r2][1]:
            p1, p2 = proj(chain_atoms[r1][1][a1]), proj(chain_atoms[r2][1][a2])
            d_val = float(np.linalg.norm(chain_atoms[r1][1][a1] - chain_atoms[r2][1][a2]))
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], ls="--", lw=1.8, color=dcol, zorder=90)
            mx, my = 0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])
            txt = f"{dlbl}{d_val:.1f} Å" if dlbl else f"{d_val:.1f} Å"
            ax.text(mx, my, txt, fontsize=7.6, fontweight="bold", color=dcol, ha="center", va="center",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=dcol, lw=0.9, alpha=0.95), zorder=95)

    # Clean residue labels placed with slight offsets
    offsets = {
        51: (1.0, 1.45),
        127: (-1.5, -1.65),
        150: (-1.6, 1.35),
        48: (-1.6, 1.35),
        83: (-1.3, 1.35),
        46: (1.2, -1.25),
        104: (1.2, 1.15),
    }
    for res_n, (p, lbl, tint) in label_anchors.items():
        if not lbl:
            continue
        dx, dy = offsets.get(res_n, (0.8, 0.8))
        if lbl == "Ala127":
            dx, dy = (-0.5, 1.25)
        ax.text(p[0] + dx, p[1] + dy, lbl, fontsize=7.2, fontweight="bold", color="#0f172a",
                ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=tint, lw=0.7, alpha=0.90), zorder=92)

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#cbd5e1")
        sp.set_linewidth(0.9)
    ax.set_title(title, fontsize=9.2, fontweight="bold", color="#0f172a", loc="left", pad=4)
    ax.text(0.02, 0.03, subtitle, transform=ax.transAxes, fontsize=7.2, color="#334155",
            bbox=dict(boxstyle="round,pad=0.22", fc="#f8fafc", ec="#cbd5e1", lw=0.6, alpha=0.92), zorder=98)


def make_fig1_snapshots():
    c_7kiz = load_cif_chain_atoms(PRDX2 / "data" / "7KIZ.cif.gz", "A")
    c_5ijt = align_chain_to_ref(load_cif_chain_atoms(PRDX2 / "data" / "5IJT.cif.gz", "E"), c_7kiz)
    c_3tjj = align_chain_to_ref(load_3tjj_mapped_to_prdx2(c_7kiz), c_7kiz)

    c_cym = align_chain_to_ref(
        load_openmm_end_atoms("cym_hip", PRDX2 / "outputs" / "claude" / "smd" / "tmd_k100k" / "cym_hip" / "end_00.xml.gz", "A"),
        c_7kiz,
    )
    c_soh = align_chain_to_ref(
        load_openmm_end_atoms("soh_bbmatched", PRDX2 / "outputs" / "claude" / "smd" / "tmd_k100k_ends" / "soh_bbmatched" / "end_00.xml.gz", "A"),
        c_7kiz,
    )
    c_cys = align_chain_to_ref(
        load_openmm_end_atoms("cys_hip", PRDX2 / "outputs" / "claude" / "smd" / "tmd_k100k" / "cys_hip" / "end_00.xml.gz", "A"),
        c_7kiz,
    )
    c_r127a = align_chain_to_ref(
        load_openmm_end_atoms("cym_hip_r127a", PRDX2 / "outputs" / "claude" / "smd" / "tmd_k100k" / "cym_hip_r127a" / "end_00.xml.gz", "A"),
        c_7kiz,
    )

    origin, cam = compute_active_site_camera(c_7kiz, c_5ijt)
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.6), dpi=200)
    fig.patch.set_facecolor("white")

    common_hi = [(51, "#f59e0b", "Cys51"), (127, "#2563eb", "Arg127"), (150, "#64748b", "Arg150"), (48, "#0d9488", "Thr48")]

    draw_molecular_panel(
        axes[0, 0], c_7kiz, origin, cam,
        "A. Crystal FF Baseline (7KIZ)",
        "Folded α2 helix (O50–N54 = 3.2 Å)\nCys51 buried & H-bonded to Arg127 + Thr48",
        ribbon_color="#334155",
        highlight_residues=common_hi,
        dist_monitors=[((51, "SG"), (127, "CZ"), "#1d4ed8", ""), ((127, "CZ"), (150, "CZ"), "#64748b", "R–R ")],
    )
    draw_molecular_panel(
        axes[0, 1], c_cym, origin, cam,
        "B. Reduced Thiolate (CYM) Pulled LU",
        "LOCKED (0/20 thiolate chains released!)\nα2 unwound, yet Cys51⁻ drags Arg127 along",
        ribbon_color="#2563eb",
        highlight_residues=[(51, "#eab308", "Cys51⁻"), (127, "#1d4ed8", "Arg127⁺"), (150, "#64748b", "Arg150"), (48, "#0d9488", "Thr48")],
        dist_monitors=[((51, "SG"), (127, "CZ"), "#dc2626", "LOCKED ")],
        ghost_chain=c_7kiz,
    )
    draw_molecular_panel(
        axes[0, 2], c_soh, origin, cam,
        "C. Sulfenic Acid (SOH) Pulled LU",
        "RELEASED (5/5 pulls; 9/10 ever >6 Å)\nNeutral SOH detaches cleanly from Arg127",
        ribbon_color="#ea580c",
        highlight_residues=[(51, "#f97316", "Cys51-SOH"), (127, "#2563eb", "Arg127"), (150, "#64748b", "Arg150"), (48, "#0d9488", "Thr48")],
        dist_monitors=[((51, "SG"), (127, "CZ"), "#ea580c", "OPEN ")],
        ghost_chain=c_7kiz,
    )
    draw_molecular_panel(
        axes[1, 0], c_cys, origin, cam,
        "D. Causal Control 1: Neutral Thiol (CYS)",
        "RELEASED (3/3 pulls; 6/6 ever >6 Å)\nRemoving −1 charge alone breaks the lock",
        ribbon_color="#059669",
        highlight_residues=[(51, "#10b981", "Cys51-SH"), (127, "#2563eb", "Arg127"), (150, "#64748b", "Arg150"), (48, "#0d9488", "Thr48")],
        dist_monitors=[((51, "SG"), (127, "CZ"), "#059669", "OPEN ")],
        ghost_chain=c_7kiz,
    )
    draw_molecular_panel(
        axes[1, 1], c_r127a, origin, cam,
        "E. Causal Control 2: R127A in CYM",
        "RELEASED (3/3 pulls; 6/6 chains >9.5 Å CB)\nDeleting Arg127 breaks the thiolate lock",
        ribbon_color="#db2777",
        highlight_residues=[(51, "#eab308", "Cys51⁻"), (127, "#db2777", "Ala127"), (150, "#64748b", "Arg150"), (48, "#0d9488", "Thr48")],
        dist_monitors=[((51, "SG"), (127, "CB"), "#db2777", "CB ")],
        ghost_chain=c_7kiz,
    )
    draw_molecular_panel(
        axes[1, 2], c_soh, origin, cam,
        "F. Crystal Validation: hPRDX4 CSO (3TJJ)",
        "3TJJ (gold, 1.91 Å) vs pulled SOH (orange)\n48–55 RMSD = 0.69 Å; Arg150 unflipped (5.9 Å)",
        ribbon_color="#ea580c",
        highlight_residues=[(51, "#f97316", "PRDX2 SOH"), (127, "#2563eb", "Arg127"), (150, "#64748b", "Arg150")],
        dist_monitors=[((127, "CZ"), (150, "CZ"), "#0f766e", "R–R ")],
        extra_chain=c_3tjj,
        extra_color="#f59e0b",
    )

    fig.suptitle(
        "Figure 1. Atomistic Active-Site Snapshots Across PRDX2 Redox States and Causal Controls (Aligned in Rigid-Core Frame)",
        fontsize=11.5, fontweight="bold", color="#0f172a", y=0.988,
    )
    fig.subplots_adjust(left=0.02, right=0.98, top=0.92, bottom=0.02, wspace=0.06, hspace=0.18)
    out_p = FIG_DIR / "fig1_active_site_snapshots.png"
    fig.savefig(out_p)
    plt.close(fig)
    print(f"Wrote {out_p}")


def make_fig2_causal_evidence():
    tmd = json.loads((PRDX2 / "analysis" / "smd" / "tmd_summary.json").read_text(encoding="utf-8"))["states"]
    rel = json.loads((PRDX2 / "analysis" / "release" / "release_summary.json").read_text(encoding="utf-8"))["states"]
    ase_rows = list(csv.DictReader((PRDX2 / "analysis" / "states" / "active_site_energies.csv").open(encoding="utf-8")))

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.4), dpi=200, gridspec_kw={"width_ratios": [1.35, 1.0, 1.15]})
    fig.patch.set_facecolor("white")

    # Panel A: All 6 TMD states — End SG51-Res127 scatter + release ratio (42 trajectories!)
    ax = axes[0]
    order = ["cym_hip", "cym_hip_s2", "cym", "soh_bbmatched", "cys_hip", "cym_hip_r127a"]
    labels = ["CYM\n(seed 1)", "CYM\n(seed 2)", "CYM\n(His83 HID)", "SOH\n(sulfenic)", "CYS\n(thiol)", "CYM\nR127A (CB)"]
    cols = ["#1d4ed8", "#3b82f6", "#60a5fa", "#ea580c", "#059669", "#db2777"]
    rng = np.random.default_rng(11)

    ax.axvspan(-0.5, 2.5, color="#eff6ff", alpha=0.75, zorder=0)
    ax.axvspan(2.5, 5.5, color="#fff7ed", alpha=0.55, zorder=0)
    for i, (st, col) in enumerate(zip(order, cols)):
        sr = tmd[st]["sidechain_release_headline"]
        vals = np.array(sr["end_values_A"], dtype=float)
        jit = rng.uniform(-0.15, 0.15, size=len(vals))
        mk = "^" if st == "cym_hip_r127a" else "o"
        ax.scatter(np.full(len(vals), i) + jit, vals, color=col, marker=mk, s=42, alpha=0.9, edgecolor="#0f172a", lw=0.6, zorder=4)
        ax.hlines(np.mean(vals), i - 0.28, i + 0.28, color="#0f172a", lw=2.2, zorder=5)
        if st == "cym_hip_r127a":
            ax.hlines(9.5, i - 0.38, i + 0.38, color="#db2777", ls=":", lw=1.6, zorder=3)
            ax.text(i, max(vals) + 0.45, f"{sr['n_end_released']}/{sr['n_total']}\n(3/3 pulls)", ha="center", va="bottom",
                    fontsize=7.1, fontweight="bold", color=col)
        else:
            ax.text(i, max(vals) + 0.45, f"{sr['n_end_released']}/{sr['n_total']}\n({sr['n_pulls_any_chain_end_released']}/{sr['n_pulls_total']} pulls)",
                    ha="center", va="bottom", fontsize=7.1, fontweight="bold", color=col)
    ax.axhline(6.0, color="#dc2626", ls="--", lw=1.2, label="CZ127 release (6.0 Å)")
    ax.axhline(3.86, color="#64748b", ls=":", lw=1.0, label="7KIZ FF CZ127 (3.9 Å)")
    ax.text(1.0, 14.35, "HIP THIOLATE: 0/16 (0/8 pulls)", ha="center", fontsize=6.9, fontweight="bold", color="#1e40af",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#93c5fd", lw=0.8))
    ax.text(4.05, 14.35, "LOCK BROKEN: 11/11 (p=1.3e-5)", ha="center", fontsize=6.9, fontweight="bold", color="#c2410c",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#fdba74", lw=0.8))
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylim(2.8, 15.3)
    ax.set_ylabel("End SG51–Res127 (CZ or CB) distance, Å", fontsize=8.5)
    ax.set_title("A. Side-Chain Release Across All 48 TMD Curves", fontsize=9.3, fontweight="bold", loc="left")
    ax.legend(fontsize=6.8, loc="center left")
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Final TMD Work & Active-Site In-Vacuo Energies (mechanism indicator)
    ax = axes[1]
    w_states = ["cym_hip", "cym_hip_s2", "soh_bbmatched", "cys_hip", "cym_hip_r127a"]
    w_lbls = ["CYM s1", "CYM s2", "SOH", "CYS", "R127A"]
    w_cols = ["#1d4ed8", "#3b82f6", "#ea580c", "#059669", "#db2777"]
    w_m = [tmd[s]["work_stats"]["final_R0_0p03nm"]["W_aligned_from_0p22nm"]["mean_W_kJmol"] for s in w_states]
    w_se = [tmd[s]["work_stats"]["final_R0_0p03nm"]["W_aligned_from_0p22nm"]["se_W_kJmol"] for s in w_states]
    x = np.arange(len(w_states))
    bars = ax.bar(x, w_m, yerr=w_se, capsize=3, width=0.60, color=w_cols, alpha=0.88, edgecolor="#1e293b", lw=0.7)
    for b, val in zip(bars, w_m):
        ax.text(b.get_x() + b.get_width() / 2, val + 18, f"{val:.0f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(w_lbls, fontsize=8)
    ax.set_ylim(0, 740)
    ax.set_ylabel("Aligned TMD work ΔW(2.2→0.3 Å), kJ/mol", fontsize=8.4)
    ax.set_title("B. Non-Equilibrium Unfolding Work", fontsize=9.3, fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25)

    # Inset cleanly in upper white space: In-vacuo Arg127 + Arg150 energies (CYM >> SOH > CYS)
    ins = ax.inset_axes([0.14, 0.67, 0.82, 0.28])
    e_map = {}
    for r in ase_rows:
        e_map.setdefault(r["state"], []).append((float(r["Arg127_tot_kJ"]), float(r["Arg150_coul_kJ"])))
    e_sts = ["cym_hip", "soh_bbmatched", "cys_hip"]
    e_r127 = [abs(np.mean([v[0] for v in e_map[s]])) for s in e_sts]
    e_r150 = [abs(np.mean([v[1] for v in e_map[s]])) for s in e_sts]
    ex = np.arange(3)
    ins.bar(ex - 0.18, e_r127, 0.34, color=["#1d4ed8", "#ea580c", "#059669"], alpha=0.92, label="|E(Arg127)|")
    ins.bar(ex + 0.18, e_r150, 0.34, color=["#93c5fd", "#fdba74", "#6ee7b7"], alpha=0.92, label="|E(Arg150)|")
    ins.set_xticks(ex)
    ins.set_xticklabels(["CYM", "SOH", "CYS"], fontsize=6.8)
    ins.set_ylabel("|E| kJ/mol", fontsize=6.4)
    ins.tick_params(axis="y", labelsize=6.2)
    ins.set_title("In-vacuo active-site |E| (ε=1, mechanism indicator)", fontsize=6.6, pad=2)
    ins.legend(fontsize=5.6, frameon=False, loc="upper right")
    ins.set_facecolor("#f8fafc")

    # Panel C: Unbiased 1 ns release traces (10-ps rolling mean for clean publication look!)
    ax = axes[2]
    rel_root = PRDX2 / "analysis" / "release" / "results"
    smooth = lambda y, w=11: np.convolve(y, np.ones(w) / w, mode="same") if len(y) > w else y
    for st, col, lbl in (
        ("cym_hip", "#1d4ed8", "CYM 1 ns (n=2, Q3 locked)"),
        ("soh_bbmatched", "#ea580c", "SOH 1 ns (n=4, wanders)"),
        ("cys_hip", "#059669", "CYS 1 ns (n=4, wanders)"),
    ):
        sdir = rel_root / st
        if not sdir.is_dir():
            continue
        first = True
        for rf in sorted(sdir.glob("release_*.csv")):
            rows = list(csv.DictReader(rf.open(encoding="utf-8")))
            t = np.array([float(r["time_ps"]) / 1000.0 for r in rows])
            for c, ls in (("A", "-"), ("B", "--")):
                y_o50 = smooth(np.array([float(r[f"{c}_O50_N54"]) for r in rows]))
                y_arg = smooth(np.array([float(r[f"{c}_SG51_CZ127"]) for r in rows]))
                ax.plot(t[5:-5], y_arg[5:-5], color=col, ls=ls, lw=1.6, alpha=0.88, label=lbl if first else None)
                ax.plot(t[5:-5], y_o50[5:-5], color=col, ls=ls, lw=0.95, alpha=0.28)
                first = False
    ax.axhline(4.0, color="#64748b", ls=":", lw=1.0, label="FF H-bond / pocket (<4–5 Å)")
    ax.text(0.50, 9.20, "Faint: O50–N54 (stays open 5–9 Å in all)", ha="center", fontsize=6.8, color="#475569")
    ax.text(0.50, 3.05, "Bold: SG51–Arg127 (CYM locked at 3.85 Å)", ha="center", fontsize=6.8, fontweight="bold", color="#1d4ed8")
    ax.set_xlabel("Unbiased NPT release time, ns", fontsize=8.4)
    ax.set_ylabel("Distance (10 ps rolling mean), Å", fontsize=8.4)
    ax.set_ylim(2.7, 9.7)
    ax.set_title("C. Unbiased 1 ns Release (0/10 Refold to FF)", fontsize=9.3, fontweight="bold", loc="left")
    ax.legend(fontsize=6.4, loc="center right", framealpha=0.92)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    out_p = FIG_DIR / "fig2_causal_evidence.png"
    fig.savefig(out_p)
    plt.close(fig)
    print(f"Wrote {out_p}")


def make_fig4_cr_arm_and_his83():
    c_7kiz_A = load_cif_chain_atoms(PRDX2 / "data" / "7KIZ.cif.gz", "A")
    c_7kiz_B = load_cif_chain_atoms(PRDX2 / "data" / "7KIZ.cif.gz", "B")
    c_5ijt_E = load_cif_chain_atoms(PRDX2 / "data" / "5IJT.cif.gz", "E")
    c_5ijt_F = load_cif_chain_atoms(PRDX2 / "data" / "5IJT.cif.gz", "F")

    # Align 5IJT dimer onto 7KIZ chain A core!
    core_ok = [n for n in REVISED_CORE if n in c_5ijt_E and n in c_7kiz_A]
    rot, pc, qc = kabsch_fit(
        np.array([c_5ijt_E[n][1]["CA"] for n in core_ok]),
        np.array([c_7kiz_A[n][1]["CA"] for n in core_ok]),
    )
    xform = lambda d: {n: (rn, {k: (v - pc) @ rot + qc for k, v in ad.items()}) for n, (rn, ad) in d.items()}
    c5_E = xform(c_5ijt_E)
    c5_F = xform(c_5ijt_F)

    # Also load SOH pulled dimer (aligned on chain A core)
    soh_dim = load_openmm_dimer_atoms("soh_bbmatched", PRDX2 / "outputs" / "claude" / "smd" / "tmd_k100k_ends" / "soh_bbmatched" / "end_00.xml.gz")
    rot_s, pcs, qcs = kabsch_fit(
        np.array([soh_dim["A"][n][1]["CA"] for n in core_ok]),
        np.array([c_7kiz_A[n][1]["CA"] for n in core_ok]),
    )
    xf_s = lambda d: {n: (rn, {k: (v - pcs) @ rot_s + qcs for k, v in ad.items()}) for n, (rn, ad) in d.items()}
    soh_A, soh_B = xf_s(soh_dim["A"]), xf_s(soh_dim["B"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9), dpi=200)
    fig.patch.set_facecolor("white")

    # --- Panel A: Dimer Cp (A:46-56) vs Partner Cr-arm (B:165-179) in SOH pulled vs 5IJT disulfide ---
    p_cp = soh_A[51][1]["SG"]
    p_cr_ff = soh_B[172][1]["SG"]
    p_cr_lu = c5_F[172][1]["SG"]
    orig1 = 0.4 * p_cp + 0.3 * p_cr_ff + 0.3 * p_cr_lu
    vx = p_cr_ff - p_cp
    vx /= np.linalg.norm(vx)
    vy_h = c5_E[51][1]["SG"] - c_7kiz_A[51][1]["SG"]
    vz = np.cross(vx, vy_h)
    vz /= np.linalg.norm(vz)
    vy = np.cross(vz, vx)
    cam1 = np.vstack([vx, vy, vz])
    pr1 = lambda pt: (pt - orig1) @ cam1.T

    # Draw SOH pulled Cp (orange) & partner Cr-arm still FF (slate-blue) + 5IJT Cp & Cr-arm disulfide (teal)
    def plot_rib(ax, d, r_lo, r_hi, col, lw=4.5, alpha=0.9, ls="-", label=None):
        pts = np.array([pr1(d[n][1]["CA"]) for n in range(r_lo, r_hi + 1) if n in d])
        sp = catmull_rom_chain(pts, 10)
        ax.plot(sp[:, 0], sp[:, 1], color=col, lw=lw, alpha=alpha, ls=ls, solid_capstyle="round", label=label)

    plot_rib(ax1, c_7kiz_A, 45, 58, "#cbd5e1", lw=3.5, alpha=0.65, label="7KIZ FF Cp-loop (A:45–58)")
    plot_rib(ax1, soh_A, 45, 58, "#ea580c", lw=5.0, alpha=0.95, label="Pulled SOH Cp-loop (A:45–58, LU)")
    plot_rib(ax1, soh_B, 165, 180, "#2563eb", lw=4.6, alpha=0.85, label="Pulled SOH partner Cr-arm (B:165–180, still FF)")
    plot_rib(ax1, c5_E, 45, 58, "#0f766e", lw=3.8, alpha=0.85, ls="--", label="5IJT S–S Cp-loop (E:45–58)")
    plot_rib(ax1, c5_F, 165, 180, "#14b8a6", lw=4.2, alpha=0.90, ls="--", label="5IJT S–S partner Cr-arm (F:165–180, moved!)")

    # Key sulfur spheres & distance lines
    for pt, col, lbl, off in (
        (soh_A[51][1]["SG"], "#f97316", "SOH Cys51 Sγ", (-1.5, -2.0)),
        (soh_B[172][1]["SG"], "#2563eb", "Partner Cys172′ Sγ\n(still FF!)", (0.4, -2.3)),
        (c5_E[51][1]["SG"], "#0f766e", "5IJT Cys51–Cys172′\nS–S (2.06 Å)", (4.2, 1.4)),
        (c5_F[172][1]["SG"], "#14b8a6", "", (0, 0)),
    ):
        q = pr1(pt)
        ax1.add_patch(Circle((q[0], q[1]), 0.72, facecolor=col, edgecolor="#0f172a", lw=0.9, zorder=10))
        if lbl:
            ax1.text(q[0] + off[0], q[1] + off[1], lbl, fontsize=7.3, fontweight="bold", color=col,
                     ha="center", bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=col, lw=0.7, alpha=0.9), zorder=12)

    q_cp, q_cr = pr1(soh_A[51][1]["SG"]), pr1(soh_B[172][1]["SG"])
    d_gap = float(np.linalg.norm(soh_A[51][1]["SG"] - soh_B[172][1]["SG"]))
    ax1.plot([q_cp[0], q_cr[0]], [q_cp[1], q_cr[1]], ls="--", lw=2.0, color="#dc2626", zorder=9)
    ax1.text(0.5 * (q_cp[0] + q_cr[0]), 0.5 * (q_cp[1] + q_cr[1]) + 0.9, f"Gap remains {d_gap:.1f} Å!\n(Cr-arm must also unfold)",
             ha="center", fontsize=7.6, fontweight="bold", color="#dc2626",
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#dc2626", lw=0.9), zorder=13)
    ax1.set_xlim(-13.5, 14.5)
    ax1.set_ylim(-10.5, 11.5)
    ax1.set_aspect("equal")
    ax1.set_xticks([])
    ax1.set_yticks([])
    ax1.legend(fontsize=6.5, loc="upper left", framealpha=0.92)
    ax1.set_title("A. Why Cp Opening Alone Is Not Enough: The 14 Å Cr-Arm Gap", fontsize=9.3, fontweight="bold", loc="left")

    # --- Panel B: Close-up of the unstudied His83–Asp46–Leu104 bridge in 7KIZ ---
    orig2 = c_7kiz_A[83][1]["CG"].copy()
    vx2 = c_7kiz_A[46][1]["OD2"] - c_7kiz_A[104][1]["O"]
    vx2 /= np.linalg.norm(vx2)
    vy2_h = c_7kiz_A[83][1]["CA"] - c_7kiz_A[83][1]["CE1"]
    vz2 = np.cross(vx2, vy2_h)
    vz2 /= np.linalg.norm(vz2)
    vy2 = np.cross(vz2, vx2)
    cam2 = np.vstack([vx2, vy2, vz2])

    draw_molecular_panel(
        ax2, c_7kiz_A, orig2, cam2,
        "B. Unstudied His83–Asp46–Leu104 Protonation Bridge (7KIZ)",
        "Dual H-bond donor geometry requires His83 = HIP (+1)\nNeutral HID causes Chain B Cp-loop drift (O50–N54 4.0 Å); HIP restores symmetry",
        ribbon_color="#475569",
        highlight_residues=[
            (83, "#7c3aed", "His83 (HIP)"),
            (46, "#dc2626", "Asp46\n(Cp anchor)"),
            (104, "#0284c7", "Leu104 O"),
        ],
        dist_monitors=[
            ((83, "ND1"), (46, "OD2"), "#7c3aed", "ND1–OD2 "),
            ((83, "NE2"), (104, "O"), "#0284c7", "NE2–O "),
        ],
        loop_range=(44, 54),
        xlim=(-7.5, 9.0),
        ylim=(-6.2, 6.8),
    )

    fig.tight_layout()
    out_p = FIG_DIR / "fig4_cr_arm_and_his83.png"
    fig.savefig(out_p)
    plt.close(fig)
    print(f"Wrote {out_p}")


if __name__ == "__main__":
    make_fig1_snapshots()
    make_fig2_causal_evidence()
    make_fig4_cr_arm_and_his83()

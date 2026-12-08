"""Compile a publication-grade two-column mini-paper PDF for the PRDX2 challenge.

Design: Nature Structural & Molecular Biology / PNAS communication layout with
  - Dark-navy journal header banner, shaded Abstract + Significance box
  - True two-column prose frames + full-width figure headers
  - 4 publication figures (6-panel 3D active-site snapshots, 3-panel causal evidence,
    1,009-chain Prx family atlas overlay, and 2-panel Cr-arm + His83-Asp46 snapshots)
  - Summary data table + honest limitations + verified PubMed reference list.

Output: challenges/prdx2/reports/paper_gemini/PRDX2_mini_paper_gemini_2026-12-08.pdf
"""

from __future__ import annotations

import json
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.lib.utils import ImageReader
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    FrameBreak,
    Image,
    NextPageTemplate,
    PageBreak,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)

HERE = Path(__file__).resolve().parent
PRDX2 = HERE.parents[1]
FIG_DIR = HERE / "figures"
ATLAS_FIG = PRDX2 / "analysis" / "family_atlas" / "atlas_overlay.png"
OUT_PDF = HERE / "PRDX2_mini_paper_gemini_2026-12-08.pdf"

NAVY = "#0f172a"
BLUE = "#1d4ed8"
SLATE = "#334155"
MUTED = "#475569"
BORDER = "#cbd5e1"
SOFT_BG = "#f1f5f9"
ACCENT_BG = "#eff6ff"


def scaled_img(path: Path, max_w_cm: float, max_h_cm: float) -> Image:
    w, h = ImageReader(str(path)).getSize()
    scale = min((max_w_cm * cm) / w, (max_h_cm * cm) / h)
    return Image(str(path), width=w * scale, height=h * scale)


def build_mini_paper():
    pw, ph = A4  # 21.0 x 29.7 cm
    m_x = 1.6 * cm
    m_top = 1.45 * cm
    m_bot = 1.45 * cm
    full_w = pw - 2 * m_x  # 17.8 cm
    gutter = 0.65 * cm
    col_w = (full_w - gutter) / 2.0  # 8.575 cm

    def draw_chrome(canvas, doc):
        canvas.saveState()
        # Subtle header rule on pages 2+
        if doc.page > 1:
            canvas.setStrokeColor(colors.HexColor(BORDER))
            canvas.setLineWidth(0.5)
            canvas.line(m_x, ph - 1.05 * cm, pw - m_x, ph - 1.05 * cm)
            canvas.setFont("Helvetica-Bold", 7.2)
            canvas.setFillColor(colors.HexColor(BLUE))
            canvas.drawString(m_x, ph - 0.92 * cm, "COMMUNICATION  |  SAMPLING WITH AGENTS 2026")
            canvas.setFont("Helvetica", 7.2)
            canvas.setFillColor(colors.HexColor(MUTED))
            canvas.drawRightString(pw - m_x, ph - 0.92 * cm, "Redox-Gated Electrostatic Charge Lock in Human PRDX2")
        # Footer
        canvas.setStrokeColor(colors.HexColor(BORDER))
        canvas.setLineWidth(0.4)
        canvas.line(m_x, 1.15 * cm, pw - m_x, 1.15 * cm)
        canvas.setFont("Helvetica", 7.2)
        canvas.setFillColor(colors.HexColor(MUTED))
        canvas.drawString(m_x, 0.78 * cm, "PRDX2 Table (Gemini & Claude under Human Oversight) · 8 Dec 2026 · github.com/regat007/sampling-with-agents-2026")
        canvas.setFont("Helvetica-Bold", 7.5)
        canvas.setFillColor(colors.HexColor(NAVY))
        canvas.drawRightString(pw - m_x, 0.78 * cm, f"{doc.page}")
        canvas.restoreState()

    # Page templates:
    # 1. p1_hero: top full-width banner + abstract (11.5 cm), then two columns below (15.0 cm)
    top1_h = 11.5 * cm
    bot1_h = ph - m_top - m_bot - top1_h - 0.25 * cm
    tpl_p1 = PageTemplate(
        id="p1_hero",
        frames=[
            Frame(m_x, ph - m_top - top1_h, full_w, top1_h, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="p1_top"),
            Frame(m_x, m_bot, col_w, bot1_h, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="p1_left"),
            Frame(m_x + col_w + gutter, m_bot, col_w, bot1_h, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="p1_right"),
        ],
        onPage=draw_chrome,
    )

    # 2. fig_tall: large top figure + caption (13.3 cm) + two columns below (13.2 cm) — for Fig 1
    top_tall = 13.3 * cm
    bot_tall = ph - m_top - m_bot - top_tall - 0.25 * cm
    tpl_fig_tall = PageTemplate(
        id="fig_tall",
        frames=[
            Frame(m_x, ph - m_top - top_tall, full_w, top_tall, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="ft_top"),
            Frame(m_x, m_bot, col_w, bot_tall, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="ft_left"),
            Frame(m_x + col_w + gutter, m_bot, col_w, bot_tall, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="ft_right"),
        ],
        onPage=draw_chrome,
    )

    # 3. fig_med: medium top figure + caption (9.2 cm) + two columns below (17.3 cm) — for Fig 2, Fig 3, Fig 4
    top_med = 9.2 * cm
    bot_med = ph - m_top - m_bot - top_med - 0.25 * cm
    tpl_fig_med = PageTemplate(
        id="fig_med",
        frames=[
            Frame(m_x, ph - m_top - top_med, full_w, top_med, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="fm_top"),
            Frame(m_x, m_bot, col_w, bot_med, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="fm_left"),
            Frame(m_x + col_w + gutter, m_bot, col_w, bot_med, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="fm_right"),
        ],
        onPage=draw_chrome,
    )

    # 4. two_col: pure two-column page (for Discussion, Methods, References)
    full_h = ph - m_top - m_bot
    tpl_2col = PageTemplate(
        id="two_col",
        frames=[
            Frame(m_x, m_bot, col_w, full_h, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="c_left"),
            Frame(m_x + col_w + gutter, m_bot, col_w, full_h, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0, id="c_right"),
        ],
        onPage=draw_chrome,
    )

    doc = BaseDocTemplate(
        str(OUT_PDF),
        pagesize=A4,
        pageTemplates=[tpl_p1, tpl_fig_tall, tpl_fig_med, tpl_2col],
        title="An Electrostatic Arg127 Charge Lock Decouples Helix Unwinding from Peroxidatic Cysteine Release in Human PRDX2",
        author="PRDX2 Table — Gemini & Claude under Human Oversight",
    )

    ss = getSampleStyleSheet()
    s_kicker = ParagraphStyle("kicker", parent=ss["Normal"], fontName="Helvetica-Bold", fontSize=7.6, leading=10,
                              textColor=colors.white)
    s_title = ParagraphStyle("title", parent=ss["Title"], fontName="Helvetica-Bold", fontSize=15.4, leading=18.8,
                             textColor=colors.HexColor(NAVY), alignment=TA_LEFT, spaceBefore=6, spaceAfter=4)
    s_authors = ParagraphStyle("auth", parent=ss["Normal"], fontName="Helvetica-Bold", fontSize=8.6, leading=11.5,
                               textColor=colors.HexColor(SLATE), spaceAfter=1.5)
    s_affil = ParagraphStyle("aff", parent=ss["Normal"], fontName="Helvetica-Oblique", fontSize=7.6, leading=10.0,
                             textColor=colors.HexColor(MUTED), spaceAfter=6)
    s_abs_h = ParagraphStyle("absh", parent=ss["Normal"], fontName="Helvetica-Bold", fontSize=8.3, leading=10.5,
                             textColor=colors.HexColor(BLUE), spaceAfter=2)
    s_abs = ParagraphStyle("abs", parent=ss["Normal"], fontName="Helvetica", fontSize=8.0, leading=10.6,
                           textColor=colors.HexColor(NAVY), alignment=TA_JUSTIFY)
    s_h1 = ParagraphStyle("h1", parent=ss["Heading2"], fontName="Helvetica-Bold", fontSize=9.8, leading=12.2,
                          textColor=colors.HexColor(NAVY), spaceBefore=5.5, spaceAfter=2.0)
    s_h2 = ParagraphStyle("h2", parent=ss["Heading3"], fontName="Helvetica-Bold", fontSize=8.5, leading=10.6,
                          textColor=colors.HexColor(BLUE), spaceBefore=4.0, spaceAfter=1.2)
    s_body = ParagraphStyle("body", parent=ss["Normal"], fontName="Times-Roman", fontSize=8.35, leading=10.7,
                            textColor=colors.HexColor(NAVY), alignment=TA_JUSTIFY, spaceAfter=3.0)
    s_bullet = ParagraphStyle("bul", parent=s_body, leftIndent=8, firstLineIndent=-6.5, spaceAfter=2.2)
    s_cap = ParagraphStyle("cap", parent=ss["Normal"], fontName="Helvetica", fontSize=7.35, leading=9.5,
                           textColor=colors.HexColor(SLATE), alignment=TA_JUSTIFY, spaceBefore=2.0, spaceAfter=1.5)
    s_cell = ParagraphStyle("cell", parent=ss["Normal"], fontName="Helvetica", fontSize=7.1, leading=9.2,
                            textColor=colors.HexColor(NAVY))
    s_ref = ParagraphStyle("ref", parent=ss["Normal"], fontName="Times-Roman", fontSize=7.6, leading=9.8,
                           textColor=colors.HexColor(SLATE), leftIndent=11, firstLineIndent=-11, spaceAfter=1.8)

    def P(txt, st=s_body):
        return Paragraph(txt, st)

    def B(items):
        return [Paragraph(f"&bull;&nbsp;{t}", s_bullet) for t in items]

    story = []

    # ======================= PAGE 1: BANNER + ABSTRACT + INTRO =======================
    banner = Table(
        [[Paragraph("COMMUNICATION &nbsp;&middot;&nbsp; COMPUTATIONAL STRUCTURAL BIOLOGY &nbsp;&middot;&nbsp; SAMPLING WITH AGENTS 2026", s_kicker),
          Paragraph("<para align='right'>8 December 2026 (15:00 UTC · Final)</para>", s_kicker)]],
        colWidths=[13.0 * cm, 4.8 * cm],
    )
    banner.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor(NAVY)),
        ("LEFTPADDING", (0, 0), (-1, -1), 7),
        ("RIGHTPADDING", (0, 0), (-1, -1), 7),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
    ]))
    story.append(banner)
    story.append(P(
        "An Electrostatic Arg127 Charge Lock Decouples Helix Unwinding from Peroxidatic Cysteine Release in Human PRDX2",
        s_title,
    ))
    story.append(P(
        "PRDX2 Challenge Table: Autonomous AI Agents (Gemini &amp; Claude) under Human Scientific Oversight (C. Laughton &amp; Project Lead)",
        s_authors,
    ))
    story.append(P(
        "Sampling with Agents Workshop 2026 &middot; OpenMM 8.2 / AMBER ff14SB + AM1-BCC/GAFF2 SOH &middot; Code &amp; data: github.com/regat007/sampling-with-agents-2026",
        s_affil,
    ))

    abs_tbl = Table(
        [[Paragraph(
            "<font name='Helvetica-Bold' color='#1d4ed8'>ABSTRACT</font><br/>"
            "Human peroxiredoxin-2 (PRDX2) scavenges hydrogen peroxide via a buried catalytic thiolate (Cys51<super>&minus;</super>) "
            "in a fully folded (FF) &alpha;2-helix pocket, but disulfide resolution with partner Cys172&prime; (~14 &Aring; away) "
            "requires transition to a locally unfolded (LU) conformation. Despite extensive kinetic studies, no atomistic "
            "FF&rarr;LU transition simulations and no human PRDX2 sulfenic-acid (Cys51&ndash;SOH) crystal structures exist. "
            "Here we combine 54 targeted steered molecular dynamics trajectories across seven matched chemical/mutant conditions "
            "(38 primary His83=HIP curves + 16 His83=HID controls), 10 unbiased 1 ns release trajectories, and an experimental atlas "
            "of 1,009 homologous peroxiredoxin crystal chains (133 PDB entries). "
            "We uncover a striking mechanistic decoupling: when residues 48&ndash;55 are driven to the LU backbone geometry, "
            "<b>reduced His83=HIP thiolate (Cys51<super>&minus;</super>) remains electrostatically locked to Arg127 in 16/16 chains "
            "(0/8 pulls ever &gt;6 &Aring;; 3.98 &Aring; mean)</b> across two independent equilibration seeds, whereas <b>neutral "
            "sulfenic acid (Cys51&ndash;SOH) detaches from Arg127 in 5/5 pulls (9/10 chains crossing &gt;6 &Aring;; 7/10 final-frame, "
            "4/10 last-10-ps mean; 6.74 &Aring; end)</b>. "
            "Double causal ablation confirms both partners of the electrostatic latch: neutralizing Cys51 without adding oxygen "
            "(neutral thiol, CYS: 3/3 pulls, 6/6 ever, 5/6 final / 4/6 last-10-ps, work reduced by ~82&ndash;103 kJ/mol) or mutating "
            "Arg127&rarr;Ala in the thiolate (R127A: 3/3 pulls, 6/6 final / 5/6 last-10-ps) abolishes the lock (HIP pull-level "
            "Fisher <i>p</i> = 1.3&times;10<super>&minus;5</super>). Across 133 PDB homologs, negatively charged oxidized states "
            "(CSD/OCS) are 98.8% locked on ArgI (80/81 chains), while a 1.91 &Aring; human PRDX4 CSO crystal (3TJJ) matches our "
            "pulled PRDX2 SOH loop to 0.69&ndash;0.74 &Aring; and confirms that Arg150 remains unflipped (~5.9 &Aring;) in the "
            "sulfenic-acid LU state.",
            s_abs,
        )]],
        colWidths=[full_w],
    )
    abs_tbl.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor(ACCENT_BG)),
        ("LINEBEFORE", (0, 0), (0, -1), 3.0, colors.HexColor(BLUE)),
        ("BOX", (0, 0), (-1, -1), 0.4, colors.HexColor(BORDER)),
        ("LEFTPADDING", (0, 0), (-1, -1), 8),
        ("RIGHTPADDING", (0, 0), (-1, -1), 8),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
    ]))
    story.append(abs_tbl)
    story.append(FrameBreak())  # move into Page 1 two-column body!

    # Page 1 Left & Right columns: Introduction + Results 2.1
    story.append(P("1. Introduction", s_h1))
    story.append(P(
        "Typical 2-Cys peroxiredoxins (Prxs) are ubiquitous antioxidant enzymes that reduce hydrogen peroxide at rates "
        "approaching 10<super>8</super> M<super>&minus;1</super> s<super>&minus;1</super> [1,2]. In human PRDX2, catalysis "
        "proceeds through a conserved active-site cycle involving two cysteines on opposite subunits of an obligate homodimer: "
        "the peroxidatic cysteine (C<sub>p</sub>, Cys51) and the resolving cysteine (C<sub>r</sub>, Cys172&prime;). "
        "In the reduced enzyme (pK<sub>a</sub> = 4.8 [2]), Cys51 exists as a deprotonated thiolate (S<super>&minus;</super>) "
        "stabilized inside the first turn of helix &alpha;2 by a conserved catalytic triad comprising Pro44, Thr48, and Arg127 "
        "(plus second-shell Arg150). Reaction with H<sub>2</sub>O<sub>2</sub> oxidizes Cys51<super>&minus;</super> to a "
        "cysteine sulfenic acid (Cys51&ndash;SOH)."
    ))
    story.append(P(
        "To complete resolution and prevent irreversible hyperoxidation to sulfinic (Cys51&ndash;SO<sub>2</sub><super>&minus;</super>) "
        "or sulfonic (Cys51&ndash;SO<sub>3</sub><super>&minus;</super>) acid, Cys51&ndash;SOH must condense with Cys172&prime; "
        "to form an inter-subunit disulfide bond. However, in the reduced fully folded (FF) crystal structure (PDB 7KIZ [3]), "
        "Cys51 S&gamma; and Cys172&prime; S&gamma; are separated by 13.8 &Aring;. Disulfide formation therefore requires a major "
        "conformational transition to a locally unfolded (LU) state (observed in disulfide crystal 5IJT [4]), in which the "
        "N-terminal turn of helix &alpha;2 unwinds (O50&ndash;N54 increasing from 3.16 &Aring; to 8.26 &Aring;) and Cys51 swings "
        "out of the Arg127 pocket (SG51&ndash;CZ127 increasing from 3.86 &Aring; to 11.1 &Aring;)."
    ))
    story.append(P(
        "Resolution in human PRDX2 is unusually slow (k<sub>res</sub> &approx; 0.2&ndash;2 s<super>&minus;1</super>, "
        "50-fold slower than bacterial AhpC) and is limited by conformational access to LU rather than condensation chemistry [2]. "
        "Yet three fundamental gaps remain in the literature: (i) no enhanced-sampling MD study of FF&harr;LU exists for any "
        "typical 2-Cys Prx [5]; (ii) no experimental Cys51&ndash;SOH crystal structure exists for human PRDX2; and (iii) it has "
        "remained unclear whether sulfenylation actively triggers LU by breaking a specific electrostatic lock, or merely shifts "
        "a pre-existing FF&harr;LU equilibrium [6,7]. Under a one-day computational workshop budget, we addressed these questions "
        "through rapid, falsifiable atomistic perturbation experiments directly cross-validated against the full Protein Data Bank."
    ))

    story.append(P("2. Results", s_h1))
    story.append(P("2.1 Matched Active-Site Models and an Unstudied His83&ndash;Asp46 Bridge", s_h2))
    story.append(P(
        "All reduced and oxidized dimer models were constructed independently from the CC0 reduced human PRDX2 structure "
        "(7KIZ, chains A/B, residues 2&ndash;198) in TIP3P water with 0.15 M NaCl (AMBER ff14SB). For neutral Cys51&ndash;SOH, "
        "AM1-BCC side-chain charges and GAFF2 bonded parameters supplied by the scientific lead (C. Laughton) were integrated "
        "with ff14SB backbone charges (<i>soh_bbmatched</i>; net residue charge 0.000 e). Structural inspection of both 7KIZ "
        "and 5IJT uncovered a previously unstudied active-site hydrogen-bond bridge: <b>His83</b> donates simultaneously to "
        "<b>Asp46.OD2</b> (2.54&ndash;2.60 &Aring; in 7KIZ; 2.51&ndash;2.59 &Aring; in 5IJT) and <b>Leu104.O</b> "
        "(2.80&ndash;2.86 &Aring;), directly anchoring the C<sub>p</sub>-loop N-terminus (Fig. 4B). During 1.2 ns NPT "
        "equilibration, neutral His83 (HID) allowed asymmetric Chain B drift in the thiolate (O50&ndash;N54 = 4.02 &Aring;, "
        "local RMSD = 0.67 &Aring;), whereas doubly protonated His83 (HIP) eliminated drift completely (3.37/3.39 &Aring;, "
        "0.29/0.29 &Aring;). All primary models therefore use His83 = HIP."
    ))
    story.append(P(
        "Across 1.2 ns unbiased equilibrations (Table 1), all states remained FF, but active-site tightness followed "
        "<b>CYM &gt;&gt; SOH &approx; CYS</b>: SG51&ndash;CZ127 expanded symmetrically from 3.51/3.52 &Aring; in <i>cym_hip</i> "
        "to 4.21/4.14 &Aring; in <i>soh_bbmatched</i> and 4.36/4.03 &Aring; in <i>cys_hip</i>, while local 48&ndash;55 RMSD "
        "nearly doubled (0.29 &Aring; vs 0.55/0.53 &Aring;). In-vacuo (&epsilon;<sub>r</sub> = 1) side-chain interaction energies "
        "(a mechanism indicator, not solvated &Delta;G) reveal why: Cys51<super>&minus;</super> strongly attracts both Arg127 "
        "(&minus;403 kJ/mol) and Arg150 (&minus;155 kJ/mol), whereas neutralizing Cys51 cuts these attractions by ~85% in SOH "
        "(&minus;67 / &minus;12 kJ/mol) and ~91% in CYS (&minus;36 / &minus;12 kJ/mol; Fig. 2B inset)."
    ))

    # ======================= PAGE 2: FIG 1 (6x 3D SNAPSHOTS) + RESULTS 2.2 & 2.3 =======================
    story.append(NextPageTemplate("fig_tall"))
    story.append(PageBreak())
    story.append(scaled_img(FIG_DIR / "fig1_active_site_snapshots.png", 17.8, 10.6))
    story.append(P(
        "<b>Figure 1 | Atomistic 3D active-site snapshots across PRDX2 redox states, causal controls, and experimental validation.</b> "
        "All panels are superposed on the rigid core of 7KIZ chain A in an identical camera frame (grey ghost ribbon = 7KIZ FF backbone; "
        "residues 48&ndash;55 colored vividly; Cys51 sulfur in yellow, sulfenic oxygen O&delta; in bright orange). "
        "<b>A,</b> Reduced FF baseline (7KIZ). <b>B,</b> Pulled LU thiolate (<i>cym_hip</i>): helix &alpha;2 fully unwinds, yet "
        "Cys51<super>&minus;</super> remains locked on Arg127 (3.9 &Aring;, red dash). <b>C,</b> Pulled LU sulfenic acid "
        "(<i>soh_bbmatched</i>): Cys51&ndash;SOH detaches cleanly (7.0 &Aring;). <b>D,</b> Neutral thiol control (<i>cys_hip</i>): "
        "removing &minus;1 charge alone releases Cys51 (7.2 &Aring;). <b>E,</b> Arg127&rarr;Ala control (<i>cym_hip_r127a</i>): deleting "
        "Arg127 releases Cys51<super>&minus;</super> (SG51&ndash;CB127 = 10.2 &Aring;). <b>F,</b> Superposition of experimental human "
        "PRDX4 CSO LU crystal 3TJJ (gold, 1.91 &Aring;) onto pulled PRDX2 SOH (orange): 48&ndash;55 C&alpha; RMSD = 0.69 &Aring; "
        "and Arg150 remains unflipped (5.9 vs 6.1 &Aring;).",
        s_cap,
    ))
    story.append(FrameBreak())

    story.append(P("2.2 Backbone Unwinding and Side-Chain Release Decouple in the Thiolate", s_h2))
    story.append(P(
        "To compare FF&rarr;LU transition pathways within a compact budget, we applied core-frame targeted steered MD (TMD) "
        "driving C&alpha; atoms of residues 48&ndash;55 in both chains toward 5IJT LU positions over 150 ps "
        "(k = 10<super>5</super> kJ mol<super>&minus;1</super> nm<super>&minus;2</super>; R<sub>0</sub> = 2.7&ndash;2.8 &rarr; 0.3 &Aring;; "
        "core C&alpha; restrained at 500 kJ mol<super>&minus;1</super> nm<super>&minus;2</super>). Both <i>cym_hip</i> and "
        "<i>soh_bbmatched</i> reached full LU backbone geometry (end local RMSD 0.55 &Aring; vs 0.57 &Aring;; O50&ndash;N54 = 7.8&ndash;8.0 &Aring;) "
        "with comparable non-equilibrium pulling work (&Delta;W = 420.5 &plusmn; 11.3 vs 441.8 &plusmn; 6.8 kJ/mol, Fig. 2B)."
    ))
    story.append(P(
        "Strikingly, however, <b>side-chain release decoupled completely between redox states</b> (Figs. 1B&ndash;C, 2A). "
        "In <i>cym_hip</i>, Cys51<super>&minus;</super> remained electrostatically bound to Arg127 throughout every single pull "
        "(<b>0/10 chains released &gt;6 &Aring;, 0/5 pulls</b>; end SG51&ndash;CZ127 = 3.98 &Aring;), dragging the flexible Arg127 "
        "guanidinium along as the &alpha;2 helix unwound. An independent second equilibration seed (<i>cym_hip_s2</i>, 3 pulls / 6 chains) "
        "gave the exact same result: <b>0/16 His83=HIP thiolate chains (0/8 pulls) ever crossed 6 &Aring;</b> (mean end 3.98 &Aring;; "
        "His83=HID check <i>cym</i>: 1/10 chains). In sharp contrast, neutral <i>soh_bbmatched</i> detached from Arg127 in <b>5/5 pulls</b> "
        "(9/10 chains crossing &gt;6 &Aring;; 7/10 final-frame, 4/10 last-10-ps mean; mean 6.74 &Aring;, up to 10.5 &Aring;). In every state "
        "where release occurred, contacts broke in a strict sequence: "
        "O50&ndash;N54 first (R<sub>0</sub> &approx; 2.1&ndash;2.3 &Aring;) &rarr; O51&ndash;N55 second (1.25&ndash;1.34 &Aring;) "
        "&rarr; SG51&ndash;Arg127 last (0.44 &Aring;)."
    ))

    story.append(P("2.3 Double Causal Ablation: Neutral Thiol (CYS) and Arg127&rarr;Ala", s_h2))
    story.append(P(
        "Two orthogonal causal controls directly tested whether the Cys51<super>&minus;</super>&ndash;Arg127<super>+</super> "
        "salt bridge causes this lock (Figs. 1D&ndash;E, 2A; Table 1). First, protonating Cys51 to a neutral thiol without adding "
        "an oxygen atom (<i>cys_hip</i>, 3 pulls / 6 chains) completely broke the lock: <b>6/6 chains crossed &gt;6 &Aring; "
        "(5/6 ending detached, 3/3 pulls; mean 6.82 &Aring;)</b>, while reducing non-equilibrium unfolding work by ~82&ndash;103 kJ/mol "
        "(&Delta;W = 338.9 &plusmn; 10.4 kJ/mol, end LU RMSD = 0.40 &Aring;). Thus, losing the &minus;1 charge alone suffices to "
        "release the side chain; the slightly higher work in SOH vs CYS reflects the stronger polar H-bond of &ndash;SOH to Arg127/Thr48 "
        "(&minus;67/&minus;27 vs &minus;36/&minus;11 kJ/mol in vacuo)."
    ))
    story.append(P(
        "Second, deleting the Arg127 guanidinium while preserving the &minus;1 thiolate charge (<i>cym_hip_r127a</i>, 3 pulls / 6 chains) "
        "likewise abolished the lock: using a CB127 release threshold calibrated between locked <i>cym_hip</i> (8.3&ndash;8.7 &Aring;) "
        "and released <i>soh_bbmatched</i> (10.6&ndash;11.5 &Aring;; 7KIZ FF = 7.3 &Aring;, 5IJT LU = 14.1 &Aring;), "
        "<b>6/6 R127A chains (3/3 pulls) released &gt;9.5 &Aring;</b> (5/6 on last-10-ps mean; mean SG51&ndash;CB127 = 10.67 &Aring;). "
        "Across all 19 primary His83=HIP dimer pulls (0/8 locked thiolate pulls vs 11/11 lock-broken pulls), the exact two-sided "
        "pull-level Fisher <i>p</i> = 1.3&times;10<super>&minus;5</super>."
    ))

    # ======================= PAGE 3: FIG 2 (CAUSAL EVIDENCE) + TABLE 1 + RESULTS 2.4 =======================
    story.append(NextPageTemplate("fig_med"))
    story.append(PageBreak())
    story.append(scaled_img(FIG_DIR / "fig2_causal_evidence.png", 17.8, 6.4))
    story.append(P(
        "<b>Figure 2 | Quantitative proof of the electrostatic Arg127 lock across 48 TMD curves and 10 unbiased 1 ns release trajectories.</b> "
        "<b>A,</b> Final SG51&ndash;Res127 distance (CZ127 for Arg127 states; CB127 triangles with 9.5 &Aring; calibrated threshold for R127A). "
        "Both His83=HIP thiolate seeds remain 100% locked (0/16 chains, 0/8 pulls; HID check 1/10); all three lock-broken ensembles release cleanly "
        "(11/11 pulls, HIP Fisher <i>p</i> = 1.3&times;10<super>&minus;5</super>). <b>B,</b> Aligned non-equilibrium TMD work "
        "&Delta;W(2.2&rarr;0.3 &Aring;) (mean &plusmn; bootstrap SE); inset shows in-vacuo (&epsilon;<sub>r</sub> = 1) Cys51 side-chain "
        "attraction to Arg127 and Arg150. <b>C,</b> Unbiased 1 ns NPT release from LU endpoints (10 ps rolling mean): 0/10 chains refold to FF; "
        "<i>cym_hip</i> stays locked in Q3 (3.85 &Aring;) while <i>soh_bbmatched</i> and <i>cys_hip</i> wander on/off Arg127.",
        s_cap,
    ))
    story.append(FrameBreak())

    story.append(P("2.4 Unbiased 1 ns Release: Metastability of Q3 and Open SOH", s_h2))
    story.append(P(
        "Removing all steering forces from LU endpoints for 1 ns of unbiased NPT MD tested whether the unfolded loop snaps back "
        "to FF (Fig. 2C). None refolded within 1 ns (0/4 <i>soh_bbmatched</i>, 0/4 <i>cys_hip</i>, 0/2 <i>cym_hip</i> chains). "
        "In <i>soh_bbmatched</i>, run 00 relaxed within 10 ps into a semi-open state (O50&ndash;N54 = 4.7/5.1 &Aring;, "
        "O51&ndash;N55 = 8.0 &Aring;), whereas run 01 stayed wide open (7.77/8.83 &Aring;) with partner Cys172&prime; closing halfway "
        "to <b>7.28/7.34 &Aring;</b>. Neutral thiol <i>cys_hip</i> behaved like SOH (O50&ndash;N54 = 7.44 &Aring; mean, SG51&ndash;CZ127 = 5.80 &Aring; "
        "mean, wandering 3.2&ndash;8.9 &Aring;)."
    ))
    story.append(P(
        "Remarkably, <i>cym_hip</i> release also stayed open in backbone (O50&ndash;N54 = 7.08/8.47 &Aring;, local vs FF = 1.41/1.85 &Aring;) "
        "while keeping Cys51<super>&minus;</super> tightly bound to Arg127 at <b>3.96/3.74 &Aring;</b> for the entire 1 ns. "
        "Thus, the decoupled &ldquo;loop-open, Cys51-on-Arg127&rdquo; state (quadrant Q3 below) is genuinely metastable on the "
        "nanosecond timescale: holding Arg127 does not instantaneously re-zip helix &alpha;2, but prevents Cys51<super>&minus;</super> "
        "from escaping toward Cys172&prime;."
    ))

    # Compact Table 1 right in the second column of Page 3!
    story.append(P("<b>Table 1 | Summary of PRDX2 TMD &amp; Equilibration Results (His83 = HIP unless noted)</b>", s_cap))
    t1_rows = [
        ["<b>State</b>", "<b>Equil SG–R127</b>", "<b>TMD n (pulls)</b>", "<b>ΔW (kJ/mol)</b>", "<b>End SG–127</b>", "<b>Released (end/ever)</b>"],
        ["cym_hip (s1)", "3.51 Å", "10 (5)", "420±11", "3.98 Å", "<b>0/10 (0/10)</b>"],
        ["cym_hip (s2)", "3.50 Å", "6 (3)", "417±14", "3.98 Å", "<b>0/6 (0/6)</b>"],
        ["cym (HID)", "3.54 Å", "10 (5)", "420±12", "4.28 Å", "<b>1/10 (1/10)</b>"],
        ["soh_bbm", "4.17 Å", "10 (5)", "442±7", "6.74 Å", "<b>7/10† (9/10)</b>"],
        ["cys_hip", "4.19 Å", "6 (3)", "339±10", "6.82 Å", "<b>5/6† (6/6)</b>"],
        ["r127a (CB)", "6.68* Å", "6 (3)", "424±9", "10.67* Å", "<b>6/6† (6/6)</b>"],
    ]
    t1 = Table(
        [[Paragraph(c, s_cell) for c in r] for r in t1_rows],
        colWidths=[1.75 * cm, 1.3 * cm, 1.2 * cm, 1.35 * cm, 1.3 * cm, 1.65 * cm],
    )
    t1.setStyle(TableStyle([
        ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor(BORDER)),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor(SOFT_BG)),
        ("BACKGROUND", (0, 1), (-1, 3), colors.HexColor("#eff6ff")),
        ("BACKGROUND", (0, 4), (-1, 6), colors.HexColor("#fff7ed")),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LEFTPADDING", (0, 0), (-1, -1), 2.5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 2.5),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
    ]))
    story.append(t1)
    story.append(P("*R127A reports SG51–CB127 (>9.5 Å; equil 6.64/6.72 Å). †Last-10-ps mean counts: 0/16 CYM, 4/10 SOH, 4/6 CYS, 5/6 R127A. All TMD pulls are non-equilibrium (~1.6 nm/ns), not ΔG.", s_cap))

    story.append(P("2.5 Experimental Validation Across 1,009 PDB Chains &amp; 3TJJ", s_h2))
    story.append(P(
        "To test whether our charge-lock mechanism holds across experimental structures, we aligned every PDB homolog "
        "(&ge;30% identity, E &le; 10<super>&minus;20</super>) to human PRDX2, mapping <b>1,009 chains across 133 PDB entries</b> "
        "onto (O50&ndash;N54, Cp&ndash;ArgI) (Fig. 3). Four independent experimental signatures confirm our simulation findings:"
    ))
    story += B([
        "<b>Negatively charged oxidized states stay 98.8% locked on ArgI:</b> Sulfinic (CSD, &minus;1: 0/32 chains released) "
        "and sulfonic (OCS, &minus;1: 1/49 released; sole outlier 4XS4 ch B) crystals cluster almost exclusively in Q1 (FF locked), "
        "mirroring the thiolate electrostatic lock.",
        "<b>Human PRDX4 CSO crystal (3TJJ) validates our LU SOH model:</b> Our PDB sweep surfaced 3TJJ (human PRDX4 C245A "
        "trapped as CSO124, 1.91 &Aring;, 60% identity), with 5/5 chains in full LU and CSO detached from ArgI (10.9&ndash;12.3 &Aring;), "
        "while full-length human PRDX4 CSO (3TKS) sits in FF (4.1&ndash;4.3 &Aring;). Superposing 3TJJ onto our pulled PRDX2 SOH "
        "endpoint matches the 48&ndash;55 C&alpha; backbone to <b>0.69&ndash;0.74 &Aring;</b> (Fig. 1F) and reveals that "
        "<b>Arg150/Arg223 stays unflipped (5.84&ndash;6.02 &Aring;)</b> in human CSO LU, matching our simulations (6.1&ndash;6.5 &Aring;).",
    ])

    # ======================= PAGE 4: FIG 3 (ATLAS OVERLAY) + RESULTS 2.5 cont & 2.6 =======================
    story.append(NextPageTemplate("fig_med"))
    story.append(PageBreak())
    story.append(scaled_img(ATLAS_FIG, 17.8, 6.9))
    story.append(P(
        "<b>Figure 3 | Experimental Prx Family Atlas (1,009 crystal chains across 133 PDB entries) overlaid with PRDX2 TMD paths and 1 ns release endpoints.</b> "
        "<b>A,</b> Helix opening (O50&ndash;N54) vs active-site Cp&ndash;ArgI release colored by Cp chemistry, overlaid with CYM (blue), "
        "SOH (orange), and CYS (green) TMD paths and unbiased 1 ns release endpoints (&times;). Landmarks: 7KIZ (PRDX2 FF), "
        "1QMV (PRDX2 CSD FF), 3TKS (hPRDX4 CSO FF), 3TJJ (hPRDX4 CSO LU), 5IJT (PRDX2 disulfide LU), and Q3 crystals (1E2Y/3ZVJ/5JLY). "
        "<b>B,</b> Fraction of chains released (&gt;6 &Aring;) by Cp chemistry (CSD 0%, OCS 2%, CSO 28%, disulfide 96%).",
        s_cap,
    ))
    story.append(FrameBreak())

    story += B([
        "<b>Unwinding order confirmed across nature:</b> Quadrant Q2 (FF helix, Cp released) contains <b>zero wild-type crystals</b> "
        "(only mutants 3ZLP C48P and borderline 5UKA E49Q, 0.4% of 1,009 chains), proving helix &alpha;2 must open before Cp leaves ArgI.",
        "<b>The decoupled Q3 intermediate exists in real crystals:</b> 11 PDB entries (46 chains) fall in Q3 (loop open, Cp on ArgI), "
        "including bovine PRDX3 (1ZYE, 4MH2; 2.20 &Aring;; 12/12 chains each at O50&ndash;N54 = 5.0&ndash;5.7 &Aring;, Cp&ndash;ArgI = 3.6&ndash;5.2 &Aring;), "
        "inhibitor-bound human PRDX1 (9DEX, 2.30 &Aring;), and lower-resolution 1E2Y/3ZVJ/5JLY (3.0&ndash;3.2 &Aring;). "
        "<i>Caveat:</i> 75/252 non-disulfide CYS chains in Q4 lack a resolved partner C<sub>r</sub> (disordered tail in oxidized crystals) "
        "and 56 carry oxidized/disulfide titles, so Q4 CYS is not purely reduced thiolate.",
    ])

    story.append(P("2.6 Two-Stage Opening: The C-Terminal Cr-Arm Must Also Move", s_h2))
    story.append(P(
        "Opening the C<sub>p</sub> loop (48&ndash;55) to full LU (0.57 &Aring; vs 5IJT) leaves Cys51 S&gamma; and partner "
        "Cys172&prime; S&gamma; still 12.5&ndash;14.0 &Aring; apart (Fig. 4A), because the partner C-terminal arm (residues 165&ndash;175) "
        "remains folded in its FF position. Two exploratory second-stage pulls driving residues 165&ndash;175 toward 5IJT from "
        "loop-LU <i>soh_bbmatched</i> endpoints closed SG51&ndash;SG172&prime; down to 12.6/10.5 &Aring; (pull 0) and <b>10.9/6.5 &Aring;</b> "
        "(pull 1, R<sub>end</sub> = 0.67&ndash;0.87 &Aring;), showing that C<sub>r</sub>-arm mobilization is required alongside "
        "C<sub>p</sub>-loop unwinding and side-chain reorientation to achieve disulfide-competent encounter (2.06 &Aring;)."
    ))

    story.append(P("3. Methodological Lessons &amp; Inconclusive Protocols", s_h1))
    story.append(P(
        "Consistent with open reporting of method limitations, three attempted protocols failed or proved inconclusive and "
        "provided concrete sampling lessons for PRDX2:"
    ))
    story += B([
        "<b>1D distance CV &ldquo;cheating&rdquo; (d[CA51&ndash;CA44]):</b> Pulling CA51&ndash;CA44 to the LU target (12 &Aring;) "
        "deformed the mobile Pro44 loop backward while leaving Cys51 buried on Arg127 (3.6&ndash;4.5 &Aring;; local vs LU &approx; 2 &Aring;). "
        "Switching to core-frame multi-atom RMSD (48&ndash;55 C&alpha;) eliminated anchor slip.",
        "<b>Soft-spring lag on multi-atom RMSD:</b> TMD at k = 2&times;10<super>4</super> kJ mol<super>&minus;1</super> nm<super>&minus;2</super> "
        "(2,500 per C&alpha;) stalled at R<sub>actual</sub> = 1.53 &Aring; (1.23 &Aring; lag, &gt;50% work stored in spring); raising k to "
        "10<super>5</super> reduced lag to 0.29&ndash;0.34 &Aring; and achieved full LU.",
        "<b>Rigid-backbone umbrella sampling (inconclusive):</b> Attempting 18-window umbrella sampling on SG51&ndash;CZ127 "
        "(3.5&ndash;12 &Aring;, k = 4,000 kJ mol<super>&minus;1</super> nm<super>&minus;2</super>, 35 ps/window) with residues 48&ndash;55 C&alpha; "
        "restrained at k = 2,000 yielded unphysical free energies (+79 to +197 kJ/mol), a 2.3-fold chain A/B discrepancy in CYM "
        "(independent log-sum-exp WHAM: +197.4 vs +85.4 kJ/mol; min overlap 0.025), and 0.5&ndash;1.8 &Aring; window lag in both states. "
        "Rigid backbone restraints caused side-chain stretching strain rather than isolating unstrained lock release; this run is "
        "reported as attempted and inconclusive, not quantitative evidence.",
    ])

    # ======================= PAGE 5: FIG 4 (CR-ARM & HIS83) + DISCUSSION + METHODS + REFS =======================
    story.append(NextPageTemplate("fig_med"))
    story.append(PageBreak())
    story.append(scaled_img(FIG_DIR / "fig4_cr_arm_and_his83.png", 17.8, 6.8))
    story.append(P(
        "<b>Figure 4 | Structural determinants beyond the C<sub>p</sub> loop.</b> "
        "<b>A,</b> Dimer interface comparison aligned on chain A core: even after full C<sub>p</sub>-loop LU opening in pulled SOH "
        "(orange ribbon), partner C<sub>r</sub>-arm B:165&ndash;180 (blue) stays folded in its FF position, leaving a 13.8 &Aring; "
        "SG51&ndash;SG172&prime; gap (vs 2.06 &Aring; disulfide in 5IJT, dashed teal). <b>B,</b> Close-up of the unstudied "
        "His83&ndash;Asp46&ndash;Leu104 bridge in 7KIZ: dual H-bond donor geometry (ND1&ndash;OD2 2.6 &Aring;, NE2&ndash;O 2.9 &Aring;) "
        "requires His83 = HIP (+1) to prevent asymmetric C<sub>p</sub>-loop drift.",
        s_cap,
    ))
    story.append(FrameBreak())

    story.append(P("4. Discussion &amp; Limitations", s_h1))
    story.append(P(
        "Together, our 54 steered trajectories, double causal ablations, 10 unbiased 1 ns releases, and 1,009-chain crystal atlas "
        "converge on a unified picture of the PRDX2 redox switch: <b>oxidizing Cys51<super>&minus;</super> to neutral Cys51&ndash;SOH "
        "releases an electrostatic Arg127 latch that otherwise survives helix &alpha;2 unwinding.</b> In the reduced thiolate, "
        "thermal excursions of helix &alpha;2 stay trapped in the Q3 basin with Cys51<super>&minus;</super> tethered to Arg127; "
        "neutralization upon sulfenylation breaks that tether so Cys51&ndash;SOH can swing outward (as captured in human PRDX4 3TJJ) "
        "without requiring Arg150 flip-out, awaiting mobilization of the partner Cys172&prime; C-terminal arm."
    ))
    story.append(P(
        "<b>Key limitations:</b> (1) TMD pulls are fast and non-equilibrium (~1.6 nm/ns), yielding qualitative mechanistic "
        "comparisons and causal contrasts rather than converged equilibrium &Delta;G<sub>FF&rarr;LU</sub> or physical rates; "
        "(2) all simulations use the isolated homodimer rather than the physiological decamer (missing 354 inter-dimer contacts "
        "in 7KIZ, including adjacent-dimer Phe81 packing against Leu45&ndash;Phe49, expected to bias toward LU [8]); "
        "(3) only neutral Cys51&ndash;SOH was modeled for the oxidized intermediate per the scientific lead&rsquo;s judgement "
        "(experimental apparent pK<sub>a</sub> = 7.0 from kinetic fits [2] is recorded as an assumption/caveat); and "
        "(4) cleaved disulfide crystal models (5IJT E/F, residues 4&ndash;180) were built and CPU-validated but deferred from GPU "
        "execution for time and represent the top unbiased LU&rarr;FF follow-up."
    ))

    story.append(P("5. Methods &amp; Provenance", s_h1))
    story.append(P(
        "Models were built from CC0 PDB 7KIZ (SHA-256 aea41b04...) with OpenMM 8.2 (Python 3.13.9), AMBER ff14SB + TIP3P, "
        "rhombic dodecahedron box (1.0 nm padding, 0.15 M NaCl), PME (1.0 nm cutoff), HBonds constraints, 2 fs LangevinMiddle "
        "(300 K, 1 ps<super>&minus;1</super>) and MonteCarloBarostat (1 bar) on an NVIDIA RTX 5070 Laptop GPU (OpenCL mixed). "
        "Staged equilibration ran 1.2 ns (NVT/NPT restraints 1000/1000/250/50 &rarr; 500 ps free; seeds 20261208/9). "
        "TMD ran 150 ps pulls after 10 ps decorrelation (seed 20261212; <i>soh</i> release ends seed 20261222; release seed 20261213). "
        "All scripts, CSV/JSON summaries, and interactive 3D viewers are tracked in challenges/prdx2/."
    ))

    story.append(P("References", s_h1))
    refs = [
        "1. Peskin, A. V. et al. <i>J. Biol. Chem.</i> 282, 11885&ndash;11892 (2007). PMID 17329258.",
        "2. Portillo-Ledesma, S. et al. <i>Biochemistry</i> 57, 3416&ndash;3424 (2018). PMID 29553725.",
        "3. Peskin, A. V. et al. <i>J. Biol. Chem.</i> 296, 100494 (2021). [PDB 7KIZ] PMID 33667550.",
        "4. Bolduc, J. A. et al. <i>J. Biol. Chem.</i> 293, 11901&ndash;11912 (2018). [PDB 5IJT] PMID 29884768.",
        "5. Vazquez, D. S. et al. <i>Phys. Chem. Chem. Phys.</i> 22, 9518&ndash;9528 (2020). PMID 32319475.",
        "6. Perkins, A. et al. <i>Biochemistry</i> 52, 8708&ndash;8721 (2013). PMID 24175952.",
        "7. Perkins, A. et al. <i>Structure</i> 24, 1668&ndash;1678 (2016). PMID 27594682.",
        "8. Parsonage, D. et al. <i>Biochemistry</i> 44, 10583&ndash;10592 (2005). PMID 16060667.",
    ]
    for r in refs:
        story.append(P(r, s_ref))

    doc.build(story)
    print(f"Wrote {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    build_mini_paper()

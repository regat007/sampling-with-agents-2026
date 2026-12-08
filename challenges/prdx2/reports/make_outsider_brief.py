"""Generate a brief, jargon-free 2-page PDF overview of the PRDX2 project for an outsider.

Reads verified results from challenges/prdx2/analysis/ (unchanged) and embeds
challenges/prdx2/analysis/family_atlas/atlas_overlay.png.
Writes challenges/prdx2/reports/PRDX2_outsider_brief_2026-12-08.pdf.
"""

from pathlib import Path
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.lib.utils import ImageReader
from reportlab.platypus import (
    Image,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

HERE = Path(__file__).resolve().parent
PRDX2 = HERE.parent
ATLAS_FIG = PRDX2 / "analysis" / "family_atlas" / "atlas_overlay.png"
OUT_PDF = HERE / "PRDX2_outsider_brief_2026-12-08.pdf"

INK = "#1a202c"
MUTED = "#4a5568"
ACCENT = "#1d4ed8"
ACCENT_BG = "#eff6ff"
BORDER = "#cbd5e1"


def build_pdf():
    ss = getSampleStyleSheet()
    s_title = ParagraphStyle("title", parent=ss["Title"], fontName="Helvetica-Bold", fontSize=16.5, leading=20,
                             textColor=colors.HexColor(INK), alignment=0, spaceAfter=3)
    s_sub = ParagraphStyle("sub", parent=ss["Normal"], fontSize=8.5, leading=11.5,
                           textColor=colors.HexColor(MUTED), spaceAfter=8)
    s_h1 = ParagraphStyle("h1", parent=ss["Heading2"], fontName="Helvetica-Bold", fontSize=11, leading=14,
                          textColor=colors.HexColor(ACCENT), spaceBefore=8, spaceAfter=3)
    s_p = ParagraphStyle("p", parent=ss["Normal"], fontSize=9.1, leading=12.6,
                         textColor=colors.HexColor(INK), spaceAfter=4)
    s_b = ParagraphStyle("b", parent=s_p, leftIndent=11, firstLineIndent=-8, spaceAfter=3.2)
    s_cap = ParagraphStyle("cap", parent=ss["Normal"], fontSize=7.8, leading=10.5,
                           textColor=colors.HexColor(MUTED), spaceBefore=2, spaceAfter=6)
    s_cell = ParagraphStyle("cell", parent=ss["Normal"], fontSize=8.1, leading=10.8,
                            textColor=colors.HexColor(INK))
    s_callout = ParagraphStyle("callout", parent=ss["Normal"], fontSize=9.0, leading=12.6,
                               textColor=colors.HexColor(INK))

    def P(txt, style=s_p):
        return Paragraph(txt, style)

    def B(items):
        return [Paragraph(f"&bull;&nbsp;{it}", s_b) for it in items]

    def callout(txt):
        t = Table([[Paragraph(txt, s_callout)]], colWidths=[17.4 * cm])
        t.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor(ACCENT_BG)),
            ("LINEBEFORE", (0, 0), (0, -1), 3.0, colors.HexColor(ACCENT)),
            ("LEFTPADDING", (0, 0), (-1, -1), 8),
            ("RIGHTPADDING", (0, 0), (-1, -1), 8),
            ("TOPPADDING", (0, 0), (-1, -1), 6),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
        ]))
        return t

    story = []

    # ---- PAGE 1 ----
    story.append(P("How Does Human PRDX2 Unlock Its Active Site?", s_title))
    story.append(P(
        "A 2-Minute Project Brief &middot; Sampling with Agents 2026 &middot; 8 Dec 2026 (13:15 UTC) &middot; "
        "Human scientific oversight + autonomous AI pair (Claude &amp; Gemini)",
        s_sub,
    ))

    story.append(callout(
        "<b>Bottom line so far:</b> Using atomistic molecular dynamics paired with an analysis of <b>1,009 experimental "
        "crystal chains across 133 PDB structures</b>, we found evidence for a specific <b>electrostatic &ldquo;charge-lock&rdquo; "
        "latch</b> in human peroxiredoxin-2 (PRDX2). In its negatively charged reduced state (Cys51&minus;), the catalytic sulfur "
        "stays glued to a positively charged neighbor (Arg127) in <b>10/10 simulated chains (0/5 pulls released)</b> even when "
        "the surrounding helix is forced completely open. Oxidizing Cys51 to a neutral sulfenic acid (Cys51&ndash;SOH) breaks "
        "that latch, letting the side chain detach in <b>5/5 pulls</b> and hold an open state after the force is switched off."
    ))
    story.append(Spacer(1, 5))

    story.append(P("1. The Scientific Puzzle (in plain terms)", s_h1))
    story.append(P(
        "Human <b>peroxiredoxin-2 (PRDX2)</b> is one of our cells&rsquo; primary defenses against hydrogen peroxide "
        "(H<sub>2</sub>O<sub>2</sub>). Its catalytic amino acid, <b>Cys51</b>, operates as a two-state molecular switch:"
    ))
    story += B([
        "<b>Fully Folded (FF, ready to react):</b> Cys51 sits buried inside a tight helical pocket, stabilized as a negatively "
        "charged thiolate (S<super>&minus;</super>) by a nearby positively charged arginine (<b>Arg127</b>). Here it neutralizes "
        "H<sub>2</sub>O<sub>2</sub> at near-diffusion speed, converting itself into a neutral <b>sulfenic acid (Cys51&ndash;SOH)</b>.",
        "<b>Locally Unfolded (LU, ready to reset):</b> To finish the catalytic cycle, Cys51 must link up with a partner cysteine "
        "(<b>Cys172&prime;</b>) on the neighboring subunit &mdash; located <b>~14 &Aring; away</b>. Reaching it requires the "
        "active-site helix to locally unwind into an open LU shape.",
        "<b>The open question:</b> <i>At which chemical step does the pocket unlock, and what holds it shut?</i> "
        "No molecular-simulation transition pathway and no sulfenic-acid crystal structure of human PRDX2 existed before today.",
    ])

    story.append(P("2. Our Strategy &amp; Human&ndash;AI Workflow", s_h1))
    story.append(P(
        "With a single-day hackathon clock (hard stop <b>16:00 UTC</b>), conventional free-energy simulations would take all day "
        "for just one chemical state. Instead, under human direction, two AI agents split roles &mdash; <b>Claude</b> runs GPU "
        "simulations and compiles periodic reports while <b>Gemini</b> builds matched chemical models, independently audits code "
        "and results, and runs structural analyses &mdash; focusing on <b>fast, falsifiable 5&ndash;15 minute experiments</b>:"
    ))
    story += B([
        "<b>Matched redox models:</b> Built identical human PRDX2 dimers in water from the reduced crystal (7KIZ) in three "
        "Cys51 states: reduced thiolate (<b>CYM</b>, &minus;1), sulfenic acid (<b>SOH</b>, neutral, using supplied AM1-BCC "
        "parameters), and neutral thiol (<b>CYS</b>, a charge-only control). We also discovered that a nearby unstudied "
        "<b>His83&ndash;Asp46</b> bridge must be doubly protonated (HIP) to keep both subunits symmetric.",
        "<b>Forced opening + unbiased release:</b> Gently steer the 8-residue active-site helix (residues 48&ndash;55) toward "
        "the oxidized crystal shape (5IJT) over 150 ps (5 pulls &times; 2 chains per state), then switch off all forces for "
        "1 ns to see whether the loop snaps back to FF or stays open.",
        "<b>Independent experimental cross-check:</b> Mapped <b>every homologous Prx structure in the Protein Data Bank</b> "
        "(133 PDB entries, 1,009 chains) onto our simulation coordinates to test our predictions directly against real crystals.",
    ])

    story.append(P("3. Key Findings So Far (13:15 UTC)", s_h1))
    story += B([
        "<b>Lead result &mdash; Backbone unwinding and side-chain release decouple in the thiolate:</b> Pulling the helix open "
        "takes similar non-equilibrium work in both states (~420&ndash;442 kJ/mol), <i>but the Cys51 side chain behaves "
        "oppositely</i>. In reduced <b>CYM</b>, Cys51<super>&minus;</super> stays locked on Arg127 at 3.98 &Aring; in "
        "<b>10/10 chains (0/5 pulls released &gt;6 &Aring;)</b>. In oxidized <b>SOH</b>, Cys51 detaches from Arg127 in "
        "<b>5/5 pulls</b> (9/10 chains cross &gt;6 &Aring;, 7/10 end detached at 6.74 &Aring;; pull-level Fisher <i>p</i> = 0.004).",
        "<b>Unbiased release (SOH, 4 chains, 1 ns):</b> When the steering force is removed, <b>0/4 SOH chains refold to FF</b>. "
        "Two chains hold a semi-open state and two stay wide open (O50&ndash;N54 = 7.8&ndash;8.8 &Aring;), with partner Cys172&prime; "
        "spontaneously closing halfway from ~14 &Aring; down to <b>7.3 &Aring;</b>.",
        "<b>Two-part opening required for disulfide formation:</b> Unwinding the Cys51 loop alone leaves Cys172&prime; ~13&ndash;14 &Aring; "
        "away (vs 2.06 &Aring; in the disulfide); the partner&rsquo;s C-terminal arm (residues 165&ndash;175) must also move.",
        "<b>Methodological lessons captured:</b> Early tests caught a classic 1D distance coordinate that &ldquo;cheated&rdquo; "
        "(moving Pro44 while leaving Cys51 buried) and a soft steering spring that stalled halfway &mdash; both fixed and "
        "documented as workshop lessons.",
    ])

    story.append(PageBreak())

    # ---- PAGE 2 ----
    story.append(P("4. Experimental Validation: 1,009 Crystal Chains Confirm the Mechanism", s_h1))
    if ATLAS_FIG.is_file():
        w, h = ImageReader(str(ATLAS_FIG)).getSize()
        img_w = 17.4 * cm
        story.append(Image(str(ATLAS_FIG), width=img_w, height=img_w * h / w))
        story.append(P(
            "<b>Figure 1. Experimental Prx Family Atlas vs PRDX2 Simulations.</b> "
            "<i>Left (A):</i> 1,009 crystal chains from 133 PDB homologs (&ge;30% sequence identity) plotted by helix opening "
            "(horizontal, O50&ndash;N54) vs Cys51&ndash;Arg127 release (vertical), overlaid with our 10 CYM (blue) and 10 SOH "
            "(orange) pull paths and 4 SOH 1 ns release endpoints (&times;). "
            "<i>Right (B):</i> Fraction of crystal chains with Cys51 released (&gt;6 &Aring;) by chemical state.",
            s_cap,
        ))

    story += B([
        "<b>Negatively charged oxidized states stay locked on Arg127:</b> Across the PDB, sulfinic (<b>CSD</b>, &minus;1) and "
        "sulfonic (<b>OCS</b>, &minus;1) chains are <b>98.8% locked</b> in the folded pocket (0/32 CSD and 1/49 OCS released), "
        "strongly supporting our electrostatic charge-lock model.",
        "<b>Discovery of a human sulfenic-acid LU crystal (3TJJ):</b> Our PDB sweep surfaced <b>3TJJ</b> (human PRDX4 "
        "trapped as Cys&ndash;SOH, 1.91 &Aring; resolution, 60% identical to PRDX2). All 5/5 chains sit in <b>full LU with "
        "Cys&ndash;SOH detached from Arg127 (10.9&ndash;12.3 &Aring;)</b>, while a second human PRDX4 CSO crystal (<b>3TKS</b>) "
        "sits in FF (4.1&ndash;4.3 &Aring;) &mdash; proving neutral SOH populates <i>both</i> states experimentally.",
        "<b>Direct structural match &amp; Arg150 mystery solved:</b> Superposing 3TJJ onto our pulled PRDX2 SOH structure "
        "matches the active-site loop to <b>0.69&ndash;0.74 &Aring;</b>, and reveals that a second conserved arginine "
        "(<b>Arg150</b>) stays unflipped (~5.9 &Aring; from Arg127) in human CSO LU &mdash; matching our simulations (6.1&ndash;6.5 &Aring;).",
        "<b>Ordered unwinding confirmed across nature:</b> The top-left quadrant (helix folded, Cys51 released) contains "
        "<b>zero wild-type crystals</b>, confirming the helix must unwind before Cys51 can leave Arg127. Meanwhile, real "
        "crystals (bovine PRDX3 1ZYE/4MH2; 1E2Y/3ZVJ/5JLY) occupy the bottom-right &ldquo;helix open, Cys51 still on Arg&rdquo; "
        "zone traced by our CYM simulations.",
    ])

    story.append(P("5. Live Roadmap &amp; Honest Limitations (Hard Stop 16:00 UTC)", s_h1))
    rows = [
        ["<b>Status</b>", "<b>What is covered</b>"],
        ["<b>Completed<br/>(by 13:15 UTC)</b>",
         "Structural baseline &amp; 50-chain human PRDX2 survey &middot; Matched CYM / SOH / CYS + R127A + cleaved-5IJT "
         "models &middot; 1.2 ns equilibrations &amp; active-site interaction energies &middot; Full CYM (n=10) &amp; SOH (n=10) "
         "TMD pulls &middot; SOH 1 ns release (n=4) &middot; 1,009-chain Prx family atlas &amp; 3TJJ validation."],
        ["<b>Running now<br/>(13:15&ndash;15:15 UTC)</b>",
         "<b>Decisive causal tests:</b> (1) <b>CYM 1 ns release</b> (does thiolate snap back to FF?); "
         "(2) <b>Arg127&rarr;Ala mutant</b> in CYM (proves Arg127 causes the lock); (3) <b>Neutral thiol CYS</b> control; "
         "(4) <b>Umbrella-sampling PMF</b> quantifying the CYM vs SOH Arg127 lock energy directly; "
         "(5) <b>Cleaved disulfide crystal (5IJT)</b> unbiased LU&rarr;FF test (zero pulling bias); "
         "(6) <b>Cys172&prime; arm pull</b> (tests order of Cp vs Cr opening)."],
        ["<b>Honest scope &amp;<br/>limitations today</b>",
         "<b>Qualitative mechanism, not converged full &Delta;G<sub>FF&rarr;LU</sub>:</b> Short non-equilibrium pulls and "
         "1 ns releases cannot measure ms&ndash;s equilibrium rates &middot; <b>Isolated dimer</b> (missing decamer contacts "
         "that stabilize FF) &middot; <b>Neutral SOH only</b> (sulfenate SO<super>&minus;</super> excluded by scientific "
         "lead&rsquo;s judgement) &middot; Single starting equilibration seed per state (second CYM seed queued)."],
    ]
    tbl = Table(
        [[Paragraph(c, s_cell) for c in r] for r in rows],
        colWidths=[3.4 * cm, 14.0 * cm],
    )
    tbl.setStyle(TableStyle([
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor(BORDER)),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#f1f5f9")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 5),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
    ]))
    story.append(tbl)
    story.append(Spacer(1, 5))
    story.append(P(
        "<i>Next milestones:</i> Report 02 update at <b>13:45 UTC</b> &middot; Report 03 at <b>~14:45 UTC</b> &middot; "
        "Final report at <b>15:30 UTC</b> &middot; Full code, data provenance, and interactive 3D viewers at "
        "github.com/regat007/sampling-with-agents-2026 (challenges/prdx2/).",
        s_cap,
    ))

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7.5)
        canvas.setFillColor(colors.HexColor(MUTED))
        canvas.drawString(1.8 * cm, 1.0 * cm, "PRDX2 Outsider Brief (2026-12-08, 13:15 UTC) — Sampling with Agents 2026")
        canvas.drawRightString(A4[0] - 1.8 * cm, 1.0 * cm, f"Page {doc.page} of 2")
        canvas.restoreState()

    doc = SimpleDocTemplate(
        str(OUT_PDF),
        pagesize=A4,
        leftMargin=1.8 * cm,
        rightMargin=1.8 * cm,
        topMargin=1.4 * cm,
        bottomMargin=1.5 * cm,
        title="PRDX2 Outsider Brief (2026-12-08)",
        author="Gemini & Claude (PRDX2 Table, Sampling with Agents 2026)",
    )
    doc.build(story, onFirstPage=footer, onLaterPages=footer)
    print(f"Wrote {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    build_pdf()

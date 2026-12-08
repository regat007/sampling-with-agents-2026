"""One-day summary deck in the style of 'PEROX2 introduction' (white, teal, red highlights).

Reuses the drawing helpers of analysis/viz/intro_slides/make_intro_ext.py, the 3Dmol snapshots and the paper
figures. Writes reports/summary/PRDX2_summary_2026-12-08.{pptx,pdf} and slide PNGs.
Run: .venv/Scripts/python reports/summary/make_summary.py
"""
import sys
from pathlib import Path

from PIL import Image

HERE = Path(__file__).resolve().parent
P = HERE.parents[1]
sys.path.insert(0, str(P / 'analysis' / 'viz' / 'intro_slides'))
import make_intro_ext as X  # noqa: E402

FIG = P / 'reports' / 'paper' / 'figures'
W, H = X.W, X.H
GREY, RED = X.GREY, X.RED


def paste(im, path, box, border=True):
    """Fit image into box (x0, y0, x1, y1), centred."""
    pic = Image.open(path).convert('RGB')
    x0, y0, x1, y1 = box
    s = min((x1 - x0) / pic.width, (y1 - y0) / pic.height)
    pic = pic.resize((int(pic.width * s), int(pic.height * s)), Image.LANCZOS)
    x, y = x0 + (x1 - x0 - pic.width) // 2, y0 + (y1 - y0 - pic.height) // 2
    im.paste(pic, (x, y))
    if border:
        X.ImageDraw.Draw(im).rectangle([x, y, x + pic.width - 1, y + pic.height - 1], outline=(210, 210, 210), width=2)
    return x, y, x + pic.width, y + pic.height


def bullets(d, items, y=290, size=50, x=150, maxw=1600):
    for b in items:
        X.draw_line(d, x, y, '•', size)
        y = X.para(d, x + 40, y, b, size, maxw, lh=1.2) + 22
    return y


def s_title():
    im, d = X.new()
    X.draw_line(d, W / 2, 380, 'PRDX2: what we found today', 120, anchor='c')
    X.draw_line(d, W / 2, 560, 'When does the active-site loop unfold during the reaction?', 54, anchor='c')
    X.draw_line(d, W / 2, 660, 'Two AI agents (Claude and Gemini), one day, one laptop GPU', 44, GREY, 'c')
    X.draw_line(d, W / 2, 730, '8 December 2026', 44, GREY, 'c')
    return im


def s_question():
    im, d = X.new()
    X.title(d, 'The question: at which step does\nthe loop change from [[folded]] to [[unfolded]]?', size=84)
    xs = [340, 960, 1580]
    for x, (a, b) in zip(xs, [('S^{−}', 'SH'), ('S', 'SH'), ('S', 'S')]):
        X.ellipse(d, x, 700)
        X.stick(d, x - 75, 545, 615); X.stick(d, x + 75, 545, 615)
        X.draw_line(d, x - 75, 470, a, 64, anchor='c'); X.draw_line(d, x + 75, 470, b, 64, anchor='c')
    X.stick(d, 885, 405, 465); X.draw_line(d, 885, 335, 'OH', 64, anchor='c')
    d.line([(1535, 512), (1625, 512)], fill=X.TEAL, width=3)
    X.block_arrow(d, 560, 700); X.block_arrow(d, 1180, 700)
    X.draw_line(d, 637, 590, '+ H_{2}O_{2}', 50, anchor='c')
    for x, (t, b) in zip(xs, [('reduced', 'folded (crystal)'), ('sulphenic acid', '[[no crystal: ?]]'),
                              ('disulfide', 'unfolded (crystal)')]):
        X.draw_line(d, x, 830, t, 46, anchor='c'); X.draw_line(d, x, 890, b, 46, GREY, 'c')
    return im


def s_models():
    im, d = X.new()
    X.title(d, 'Challenge 1: good models of every state? [[Yes]]', size=84, top=50)
    cells = [('snap_ff_cym', 'Reduced (S^{−})', 'folded'), ('snap_ff_soh', 'Sulphenic acid (S-OH)', 'folded'),
             ('snap_xtal', 'Disulfide (5IJT)', 'unfolded')]
    for k, (fn, a, b) in enumerate(cells):
        x = 60 + k * 610
        paste(im, FIG / f'{fn}.png', (x, 190, x + 580, 640))
        X.draw_line(d, x + 290, 665, a, 46, anchor='c'); X.draw_line(d, x + 290, 728, b, 38, GREY, 'c')
    bullets(d, ['Five models: reduced, sulphenic acid, neutral thiol (control), Arg127→Ala (control), disulfide.',
                'Each is a full dimer in water (about 36,000 atoms) and stays within [[0.3-0.6 Å]] of its crystal.'],
            y=815, size=40, maxw=1700)
    return im


def s_pull():
    im, d = X.new()
    X.title(d, 'Challenge 2: we pulled the loop open.\nThe reduced cysteine [[stays locked]] to Arg127', size=80, top=40)
    paste(im, FIG / 'snap_lu_cym.png', (60, 250, 660, 720)); paste(im, FIG / 'snap_lu_soh.png', (700, 250, 1300, 720))
    X.draw_line(d, 360, 740, '[[S^{−}]] holds on (4.0 Å)', 46, anchor='c')
    X.draw_line(d, 1000, 740, '[[S-OH]] lets go (6.3 Å)', 46, anchor='c')
    X.draw_line(d, 1600, 270, 'Chains released', 46, anchor='c')
    rows = [('Reduced S^{−}', '0 / 16'), ('Sulphenic acid', '9 / 10'), ('Neutral thiol', '6 / 6'),
            ('No Arg127', '6 / 6')]
    y = 350
    for name, v in rows:
        X.draw_line(d, 1370, y, name, 40); X.draw_line(d, 1850, y, v, 40, RED if v.startswith('0') else X.BLACK, 'r')
        y += 70
    X.para(d, 1600, 650, '(at any point in the pull)', 32, 450, 'c', GREY)
    X.para(d, W / 2, 840, 'Only the loop backbone is pulled; the cysteine side chain is free. Unwinding the helix costs the '
                          'same for all states: the difference is whether C_{P} lets go of the arginine.', 38, 1700, 'c', GREY)
    return im


def s_graph():
    im, d = X.new()
    X.title(d, 'Every pull, on one picture', size=84, top=50)
    paste(im, FIG / 'fig3_pulls.png',
          (60, 190, 1860, 820), border=False)
    X.para(d, W / 2, 870, 'Left: each line follows one chain as the helix unwinds (left to right). Blue (reduced) stays '
                          'at the bottom, on Arg127; orange and green rise off it. Right: counts at the end (solid) and at '
                          'any point (pale).', 36, 1750, 'c', GREY)
    return im


def s_release():
    im, d = X.new()
    X.title(d, 'Then we let go of the force (1 ns)', size=84, top=50)
    paste(im, FIG / 'fig4_release.png', (60, 190, 1860, 700), border=False)
    X.draw_line(d, W / 2, 705, 'blue = reduced S^{−}    orange = sulphenic acid    green = neutral thiol    '
                               '(left: distance to Arg127; right: helix H-bond)', 32, GREY, 'c')
    bullets(d, ['[[S^{−}]] stays stuck on Arg127 the whole time, even with the loop open.',
                '[[S-OH]] and [[SH]] wander on and off. Nothing refolds fully: the real switch is ~a million times slower.'],
            y=770, size=42, maxw=1680)
    return im


def s_crystals():
    im, d = X.new()
    X.title(d, '1,009 crystal structures from the family agree', size=80, top=40)
    paste(im, P / 'analysis' / 'family_atlas' / 'atlas_overlay.png', (40, 160, 1180, 1040), border=False)
    bullets(d, ['Charged oxidised C_{P}: released in only [[1 of 81]] chains.',
                'Sulphenic acid: released in [[5 of 18]].',
                'The helix always opens before C_{P} leaves.',
                'Human PRDX4 caught as the sulphenic acid (3TJJ) matches our model to [[0.7 Å]].'],
            y=260, size=40, x=1210, maxw=650)
    return im


def s_limits():
    im, d = X.new()
    X.draw_line(d, 145, 90, 'What we could not do, and what we made', 84)
    X.draw_line(d, 150, 240, 'Limits', 54, RED)
    bullets(d, ['No reliable energy numbers (free-energy attempt did not converge).',
                'Few, short, forced simulations of one dimer.',
                'Last step (S-S bond forming) not modelled: 6.5 Å, not 2 Å.',
                'Lock strong, not absolute: 1 of 10 chains let go in a variant model.'], y=320, size=40, maxw=760)
    X.draw_line(d, 1010, 240, 'Outputs (on the fork)', 54, X.TEAL)
    bullets(d, ['5-page paper with structure snapshots',
                'Interactive trajectory web page',
                'Introduction slides extended to 19',
                'Three progress reports',
                'Gemini\'s technical paper',
                'All scripts, data and seeds'], y=320, size=40, x=1010, maxw=760)
    X.para(d, 150, 930, 'Next: a proper free-energy profile, more repeats, refolding from the oxidised crystal, the full decamer.',
           38, 1650, colour=GREY)
    return im


SLIDES = [s_title, s_question, s_models, s_pull, X.s_controls, s_graph, s_release, s_crystals, X.s_answer, s_limits]


def main():
    imgs = []
    for i, fn in enumerate(SLIDES, 1):
        im = fn(); imgs.append(im); im.save(HERE / f'slide_{i:02d}.png')
    imgs[0].save(HERE / 'PRDX2_summary_2026-12-08.pdf', save_all=True, append_images=imgs[1:], resolution=150)
    from pptx import Presentation
    from pptx.util import Emu
    prs = Presentation(); prs.slide_width, prs.slide_height = Emu(12192000), Emu(6858000)
    for i in range(len(imgs)):
        s = prs.slides.add_slide(prs.slide_layouts[6])
        s.shapes.add_picture(str(HERE / f'slide_{i + 1:02d}.png'), 0, 0, prs.slide_width, prs.slide_height)
    out = HERE / 'PRDX2_summary_2026-12-08.pptx'
    try:
        prs.save(out)
    except PermissionError:
        out = HERE / 'PRDX2_summary_2026-12-08 (updated).pptx'; prs.save(out)
    print(out, len(imgs), 'slides')


if __name__ == '__main__':
    main()

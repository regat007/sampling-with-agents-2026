"""Extend 'PEROX2 introduction.gif' with slides on what we did, drawn in the same style.

The original GIF is left untouched. Writes, next to it:
  PEROX2 introduction extended.gif   (original 9 slides + new slides)
  PEROX2 introduction extended.pptx  (same slides, one full-bleed image each)
  analysis/viz/intro_slides/slide_NN.png  (new slides only)
Run: .venv/Scripts/python analysis/viz/intro_slides/make_intro_ext.py
"""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont, ImageSequence

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]                     # challenges/prdx2
SRC = ROOT / 'PEROX2 introduction.gif'
W, H = 1920, 1080
TEAL, TEAL_D, PALE = (26, 94, 128), (14, 52, 72), (194, 228, 244)
RED, BLACK, GREY, WHITE = (238, 0, 0), (0, 0, 0), (110, 110, 110), (255, 255, 255)
FONT = 'C:/Windows/Fonts/segoeui.ttf'
_fc = {}


def F(size):
    if size not in _fc:
        _fc[size] = ImageFont.truetype(FONT, size)
    return _fc[size]


# ---------- rich text: segments are (text, colour, mode) with mode '', 'sub' or 'sup' ----------
def seg_parse(s, colour=BLACK):
    """Mini-markup: _{x} subscript, ^{x} superscript, [[x]] red."""
    out, i, col = [], 0, colour
    buf = ''
    while i < len(s):
        if s.startswith('[[', i):
            if buf: out.append((buf, col, '')); buf = ''
            col = RED; i += 2; continue
        if s.startswith(']]', i):
            if buf: out.append((buf, col, '')); buf = ''
            col = colour; i += 2; continue
        if s[i] in '_^' and i + 1 < len(s) and s[i + 1] == '{':
            if buf: out.append((buf, col, '')); buf = ''
            j = s.index('}', i)
            out.append((s[i + 2:j], col, 'sub' if s[i] == '_' else 'sup'))
            i = j + 1; continue
        buf += s[i]; i += 1
    if buf: out.append((buf, col, ''))
    return out


def seg_width(segs, size):
    return sum(F(int(size * (0.62 if m else 1))).getlength(t) for t, _, m in segs)


def draw_line(d, x, y, line, size, colour=BLACK, anchor='l'):
    segs = seg_parse(line, colour)
    w = seg_width(segs, size)
    if anchor == 'c': x -= w / 2
    elif anchor == 'r': x -= w
    for t, col, m in segs:
        if m:
            f = F(int(size * 0.62))
            t = t.replace('-', '−')
            dy = size * 0.42 if m == 'sub' else -size * 0.08
            d.text((x, y + dy), t, font=f, fill=col)
        else:
            f = F(size)
            d.text((x, y), t, font=f, fill=col)
        x += f.getlength(t)
    return w


def wrap(line, size, maxw):
    words, out, cur = line.split(' '), [], ''
    for w in words:
        trial = (cur + ' ' + w).strip()
        if seg_width(seg_parse(trial), size) > maxw and cur:
            out.append(cur); cur = w
        else:
            cur = trial
    out.append(cur)
    # carry an open red span across wrapped lines
    fixed, open_red = [], False
    for l in out:
        if open_red: l = '[[' + l
        open_red = l.count('[[') > l.count(']]')
        if open_red: l += ']]'
        fixed.append(l)
    return fixed


def title(d, text, size=84, top=60, maxw=1700):
    lines = []
    for para in text.split('\n'):
        lines += wrap(para, size, maxw)
    y = top
    for l in lines:
        draw_line(d, W / 2, y, l, size, anchor='c')
        y += size * 1.13
    return y


def para(d, x, y, text, size=46, maxw=600, anchor='l', colour=BLACK, lh=1.25):
    for p in text.split('\n'):
        for l in wrap(p, size, maxw):
            draw_line(d, x, y, l, size, colour, anchor)
            y += size * lh
    return y


# ---------- shapes in the style of the original deck ----------
def ellipse(d, cx, cy, label='PRDX2', rx=182, ry=90):
    d.ellipse([cx - rx, cy - ry, cx + rx, cy + ry], fill=TEAL, outline=TEAL_D, width=3)
    draw_line(d, cx, cy - 42, label, 68, WHITE, 'c')


def stick(d, x, y0, y1):
    d.line([(x, y0), (x, y1)], fill=TEAL, width=3)


def block_arrow(d, x, y, length=155, h=100):
    body = h * 0.46
    d.polygon([(x, y - body / 2), (x + length - h * 0.5, y - body / 2), (x + length - h * 0.5, y - h / 2),
               (x + length, y), (x + length - h * 0.5, y + h / 2), (x + length - h * 0.5, y + body / 2),
               (x, y + body / 2)], fill=TEAL, outline=TEAL_D)


def pill(d, x, y, w=130, h=420):
    d.rounded_rectangle([x, y, x + w, y + h], radius=w // 2, fill=PALE)


def notch(d, cx, cy, r=62):
    d.ellipse([cx - r, cy - r, cx + r, cy + r], fill=WHITE)


def dashed(d, p, q, colour=RED, width=5, dash=16, gap=11):
    import math
    (x0, y0), (x1, y1) = p, q
    L = math.hypot(x1 - x0, y1 - y0); ux, uy = (x1 - x0) / L, (y1 - y0) / L
    s = 0
    while s < L:
        e = min(L, s + dash)
        d.line([(x0 + ux * s, y0 + uy * s), (x0 + ux * e, y0 + uy * e)], fill=colour, width=width)
        s += dash + gap


def plus(d, cx, cy, r=34, label='Arg127'):
    d.ellipse([cx - r, cy - r, cx + r, cy + r], fill=WHITE, outline=TEAL, width=4)
    d.line([(cx - r * 0.5, cy), (cx + r * 0.5, cy)], fill=TEAL, width=6)
    d.line([(cx, cy - r * 0.5), (cx, cy + r * 0.5)], fill=TEAL, width=6)
    if label:
        draw_line(d, cx, cy + r + 4, label, 30, TEAL, 'c')


def new():
    im = Image.new('RGB', (W, H), WHITE)
    return im, ImageDraw.Draw(im)


# ---------- the new slides ----------
def s_divider():
    im, d = new()
    draw_line(d, W / 2, 410, 'What we did', 150, anchor='c')
    draw_line(d, W / 2, 610, 'Two AI agents, one day, one laptop GPU', 54, anchor='c')
    return im


def s_states():
    im, d = new()
    title(d, 'We built computer models with the\n[[peroxidatic cysteine]] in each chemical state:')
    xs = [370, 960, 1550]
    tops = [('[[S^{-}]]', 'thiolate', 'the reduced enzyme\n(at pH 7.4)'),
            ('[[S-OH]]', 'sulphenic acid', 'the intermediate\n(no crystal structure)'),
            ('[[SH]]', 'neutral thiol', 'a control:\nis it the charge?')]
    for x, (lab, name, note) in zip(xs, tops):
        ellipse(d, x, 680)
        stick(d, x - 80, 520, 595); stick(d, x + 95, 520, 595)
        draw_line(d, x - 80, 450, lab, 64, anchor='c')
        draw_line(d, x + 95, 450, 'SH', 64, anchor='c')
        draw_line(d, x, 800, name, 50, anchor='c')
        para(d, x, 870, note, 38, 520, 'c', GREY)
    para(d, W / 2, 990, 'Each one is a full dimer in water (about 36,000 atoms). After equilibration every model '
                        'stays within 0.3-0.6 \u00c5 of its crystal structure.', 34, 1700, 'c', GREY)
    return im


def s_lock():
    im, d = new()
    title(d, 'In the reduced enzyme, C_{P} sits in a pocket\nnext to a positive arginine (Arg127)', size=84)
    # folded monomer: notch = folded active-site loop, as in the earlier slides
    pill(d, 330, 420, 150, 520); notch(d, 330, 560, 72)
    d.line([(395, 500), (395, 600)], fill=TEAL, width=9); d.line([(395, 600), (345, 600)], fill=TEAL, width=9)
    draw_line(d, 300, 575, '[[S^{-}]]', 52, anchor='r')
    draw_line(d, 410, 610, 'C_{P}', 46)
    plus(d, 300, 760, 34, '')
    draw_line(d, 245, 735, 'Arg127', 34, TEAL, 'r')
    dashed(d, (275, 625), (295, 722))
    para(d, 620, 470, 'The negative S^{-} and the positive arginine attract each other, like a [[lock]].', 50, 1150)
    para(d, 620, 640, 'To make the disulfide, C_{P} must leave this pocket: the short helix it sits on has to unwind '
                      '(the "conformational change").', 50, 1150)
    para(d, 620, 850, 'Question: which chemical state lets C_{P} go?', 50, 1150, colour=RED)
    return im


def _pulled(d, x0, released, label=None, arg=True):
    # monomer after forcing the loop open: notch gone, C_P bracket sticks out of the top
    pill(d, x0, 450, 150, 470)
    d.line([(x0 + 40, 470), (x0 + 40, 380)], fill=TEAL, width=9)
    d.line([(x0 + 40, 380), (x0 - 25, 380)], fill=TEAL, width=9)
    draw_line(d, x0 + 55, 395, 'C_{P}', 44)
    if released:
        draw_line(d, x0 - 35, 345, label or '[[S-OH]]', 50, anchor='r')
        if arg:
            plus(d, x0 - 45, 640, 34, '')
            draw_line(d, x0 - 95, 618, 'Arg127', 32, TEAL, 'r')
        else:
            d.ellipse([x0 - 79, 606, x0 - 11, 674], outline=GREY, width=4)
            draw_line(d, x0 - 95, 618, 'Ala127', 32, GREY, 'r')
    else:
        draw_line(d, x0 - 35, 345, label or '[[S^{-}]]', 50, anchor='r')
        plus(d, x0 - 75, 520, 34, '')
        draw_line(d, x0 - 125, 498, 'Arg127', 32, TEAL, 'r')
        dashed(d, (x0 - 70, 415), (x0 - 75, 482))


def s_pull():
    im, d = new()
    title(d, 'We pulled the loop open in the computer.\nWho lets go of the arginine?', size=84)
    _pulled(d, 520, False); _pulled(d, 1380, True)
    draw_line(d, 520, 930, '[[S^{-}]] holds on', 54, anchor='c')
    draw_line(d, 520, 995, 'released in 0 of 16 chains (8 pulls, 2 starts)', 40, GREY, 'c')
    draw_line(d, 1380, 930, '[[S-OH]] lets go', 54, anchor='c')
    draw_line(d, 1380, 995, 'released in 9 of 10 chains (5 pulls)', 40, GREY, 'c')
    para(d, W / 2, 470, 'Only the loop backbone is pulled (150 ps); the C_{P} side chain is free.', 36, 480, 'c', GREY)
    para(d, W / 2, 680, 'Unwinding the helix costs the same work for both (about 450 kJ/mol).', 36, 480, 'c', GREY)
    return im


def s_snaps():
    im, d = new()
    title(d, 'What it looks like in the simulations', size=84, top=50)
    FIGS = ROOT / 'reports' / 'paper' / 'figures'
    cells = [('snap_lu_cym', '[[S^{-}]] after pulling', 'loop open, still on Arg127', '4.0 \u00c5 from Arg127'),
             ('snap_lu_soh', '[[S-OH]] after pulling', 'loop open, let go', '6.3 \u00c5 from Arg127'),
             ('snap_xtal', 'Disulfide crystal (5IJT)', 'the end point', 'S-S bond 2.1 \u00c5')]
    for k, (fn, a, b, c) in enumerate(cells):
        x = 60 + k * 610
        pic = Image.open(FIGS / f'{fn}.png').convert('RGB').resize((580, 451))
        im.paste(pic, (x, 230)); d.rectangle([x, 230, x + 579, 680], outline=(210, 210, 210), width=2)
        draw_line(d, x + 290, 710, a, 46, anchor='c')
        draw_line(d, x + 290, 775, b, 38, GREY, 'c')
        draw_line(d, x + 290, 830, c, 38, RED, 'c')
    para(d, W / 2, 925, 'Orange: the loop that unwinds. Yellow: C_{P} (Cys51). Cyan: Arg127. Green: C_{R} on the partner chain. '
                        'Red dashes: C_{P} to Arg127.', 34, 1750, 'c', GREY)
    return im


def s_controls():
    im, d = new()
    title(d, 'Is it really the charge and the arginine?\nRemove one half of the lock at a time:', size=80)
    _pulled(d, 520, True, '[[SH]]'); _pulled(d, 1380, True, '[[S^{-}]]', arg=False)
    draw_line(d, 520, 930, 'Neutral thiol: [[no charge]]', 50, anchor='c')
    draw_line(d, 520, 995, 'lets go in 6 of 6 chains (4 at the end)', 40, GREY, 'c')
    draw_line(d, 1380, 930, 'Arg127 \u2192 Ala: [[no arginine]]', 50, anchor='c')
    draw_line(d, 1380, 995, 'lets go in 6 of 6 chains (5 at the end)', 40, GREY, 'c')
    para(d, W / 2, 560, 'Either change frees C_{P}, just like oxidation does', 40, 500, 'c', RED)
    return im


def s_release():
    im, d = new()
    draw_line(d, 145, 105, 'Then we let go of the force (1 ns)', 90)
    y = 290
    for b in ['[[S^{-}]] stays stuck on Arg127 (3.7-4.0 \u00c5) the whole time, even with the loop open.',
              '[[S-OH]] and [[SH]] wander on and off Arg127 (up to 9 \u00c5); in some runs the helix starts to re-form.',
              'Nothing refolds completely: the real switch takes milliseconds to seconds, a million times longer.',
              'The "loop open but C_{P} still on Arg" state is also seen in real crystal structures.']:
        draw_line(d, 150, y, '\u2022', 54)
        y = para(d, 190, y, b, 54, 1560, lh=1.2) + 26
    return im


def s_answer():
    im, d = new()
    title(d, 'So the conformational change can happen\nonce the [[sulphenic acid]] has formed:', size=84)
    xs = [340, 960, 1580]
    labels = [('[[S^{-}]]', 'SH'), ('[[S]]', 'SH'), ('S', 'S')]
    for x, (a, b) in zip(xs, labels):
        ellipse(d, x, 700)
        stick(d, x - 75, 545, 615); stick(d, x + 75, 545, 615)
        draw_line(d, x - 75, 470, a, 64, anchor='c'); draw_line(d, x + 75, 470, b, 64, anchor='c')
    stick(d, 960 - 75, 405, 465); draw_line(d, 960 - 75, 335, '[[OH]]', 64, anchor='c')
    d.line([(1580 - 45, 512), (1580 + 45, 512)], fill=TEAL, width=3)
    block_arrow(d, 560, 700); block_arrow(d, 1180, 700)
    draw_line(d, 637, 590, '+ H_{2}O_{2}', 50, anchor='c')
    for x, (top, bot) in zip(xs, [('folded', 'locked'), ('folded or unfolded', '[[free to open]]'),
                                   ('unfolded', '(crystal)')]):
        draw_line(d, x, 830, top, 46, anchor='c'); draw_line(d, x, 890, bot, 46, GREY, 'c')
    return im


def s_family():
    im, d = new()
    draw_line(d, 145, 105, 'Crystal structures across the family agree', 90)
    y = 290
    for b in ['We measured the same two things in 1009 crystal chains from 133 peroxiredoxin structures.',
              'Charged oxidised C_{P} (SO_{2}^{-}, SO_{3}^{-}): released in only [[1 of 81]] chains.',
              'Neutral sulphenic acid (S-OH): seen both folded and unfolded, released in [[5 of 18]].',
              'No normal crystal has C_{P} released while the helix is still folded: the helix opens first, as in every pull.',
              'Human PRDX4 trapped as the sulphenic acid (3TJJ) is fully unfolded, and matches our '
              'computer model to [[0.7 \u00c5]].']:
        draw_line(d, 150, y, '\u2022', 54)
        y = para(d, 190, y, b, 50, 1560, lh=1.2) + 22
    return im


def s_next():
    im, d = new()
    draw_line(d, 145, 105, 'What we could not do (yet)', 90)
    y = 270
    for b in ['No free energies: our attempt to measure the strength of the lock did not converge.',
              'Small numbers: 3-5 pulls per state, short and forced; one thiolate variant (His83 HID) let go in 1 of 10 chains.',
              'Final step not modelled: C_{P} and C_{R} got to 6.5 \u00c5 apart, not the 2 \u00c5 of a disulfide.',
              'Next: a proper free-energy profile, more repeats, refolding from the oxidised crystal, the full decamer.']:
        draw_line(d, 150, y, '\u2022', 54)
        y = para(d, 190, y, b, 50, 1560, lh=1.2) + 22
    para(d, 150, 960, 'Full details: reports/paper/prdx2_paper_2026-12-08.pdf. Models, not experimental structures.',
         36, 1650, colour=GREY)
    return im


SLIDES = [s_divider, s_states, s_lock, s_pull, s_snaps, s_controls, s_release, s_answer, s_family, s_next]
HOLD = [4000, 9000, 9000, 9000, 9000, 9000, 9000, 8000, 10000, 10000]          # ms per new slide


def main():
    src = Image.open(SRC)
    frames, durs = [], []
    for f in ImageSequence.Iterator(src):
        frames.append(f.convert('RGB')); durs.append(f.info.get('duration', 5170))
    new_imgs = []
    for i, fn in enumerate(SLIDES):
        im = fn(); new_imgs.append(im)
        im.save(HERE / f'slide_{len(frames) + i + 1:02d}.png')
        im.save(HERE / f'slide_{fn.__name__[2:]}.png')
    allf = frames + new_imgs
    pal = [im.convert('P', palette=Image.ADAPTIVE, colors=128) for im in allf]
    out_gif = ROOT / 'PEROX2 introduction extended.gif'
    pal[0].save(out_gif, save_all=True, append_images=pal[1:], duration=durs + HOLD, loop=0, optimize=True)
    try:
        from pptx import Presentation
        from pptx.util import Emu
        prs = Presentation(); prs.slide_width, prs.slide_height = Emu(12192000), Emu(6858000)
        tmp = HERE / '_tmp'; tmp.mkdir(exist_ok=True)
        for k, im in enumerate(allf):
            p = tmp / f'{k:02d}.png'; im.save(p)
            s = prs.slides.add_slide(prs.slide_layouts[6])
            s.shapes.add_picture(str(p), 0, 0, prs.slide_width, prs.slide_height)
        try:
            prs.save(ROOT / 'PEROX2 introduction extended.pptx')
        except PermissionError:                      # file open in PowerPoint
            prs.save(ROOT / 'PEROX2 introduction extended (updated).pptx')
            print('pptx was open; wrote "PEROX2 introduction extended (updated).pptx"')
        for p in tmp.iterdir(): p.unlink()
        tmp.rmdir()
    except ImportError:
        print('python-pptx missing: GIF only')
    print(out_gif, len(allf), 'slides')


if __name__ == '__main__':
    main()

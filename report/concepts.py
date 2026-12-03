"""Conceptual schematics of the report: inline SVG, drawn from code.

They explain ideas, not data: no value in them comes from the run, except
where a function takes the run's numbers as arguments (rarefaction). Colours
come from the page's CSS variables, so they follow the light / dark switch;
text comes twice (class en / fr) and the page shows one.
"""

import random

FONT = 'font-family="IBM Plex Sans,system-ui,sans-serif"'


def _esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def T(x, y, en, fr=None, cls="", anchor="start", size=12, weight=None, italic=False):
    """Text in both languages at (x, y)."""
    fr = en if fr is None else fr
    w = ' font-weight="%s"' % weight if weight else ""
    if italic:
        w += ' font-style="italic"'
    a = ' text-anchor="%s"' % anchor
    if en == fr:
        return '<text x="%g" y="%g" class="%s" font-size="%g"%s%s>%s</text>' % (x, y, cls, size, a, w, _esc(en))
    return ('<text x="%g" y="%g" class="en %s" font-size="%g"%s%s>%s</text>'
            '<text x="%g" y="%g" class="fr %s" font-size="%g"%s%s>%s</text>'
            % (x, y, cls, size, a, w, _esc(en), x, y, cls, size, a, w, _esc(fr)))


def svg(w, h, body, label_en):
    return ('<svg class="cx" viewBox="0 0 %d %d" role="img" aria-label="%s" %s>%s</svg>'
            % (w, h, _esc(label_en), FONT, body))


def line(x1, y1, x2, y2, cls="ln", dash=False, w=None):
    d = ' stroke-dasharray="4 3"' if dash else ""
    sw = ' stroke-width="%g"' % w if w else ""
    return '<line x1="%g" y1="%g" x2="%g" y2="%g" class="%s"%s%s/>' % (x1, y1, x2, y2, cls, d, sw)


def rect(x, y, w, h, cls, r=3):
    return '<rect x="%g" y="%g" width="%g" height="%g" rx="%g" class="%s"/>' % (x, y, w, h, r, cls)


def mrna(x1, x2, y, ends=True):
    s = line(x1, y, x2, y, "rna", w=3)
    if ends:
        s += T(x1 - 8, y + 4, "5′", anchor="end", cls="mut") + T(x2 + 8, y + 4, "3′", cls="mut")
    return s


# ---------------------------------------------------------------- 1. footprints

def footprints():
    """30S and 70S on an mRNA; the nuclease trims what they do not cover."""
    b = []
    for row, (y, lab_en, lab_fr, kind) in enumerate([(70, "30S alone", "30S seule", "30S"),
                                                      (190, "70S at the start codon", "70S sur le codon d'initiation", "70S")]):
        if kind == "30S":
            b.append('<ellipse cx="245" cy="%g" rx="58" ry="22" class="s30"/>' % (y + 14))
            b.append(T(245, y + 31, "30S", anchor="middle", weight=600, cls="lbl"))
            x1, x2 = 190, 290
        else:
            b.append('<ellipse cx="300" cy="%g" rx="62" ry="22" class="s30"/>' % (y + 14))
            b.append('<ellipse cx="300" cy="%g" rx="80" ry="34" class="s50"/>' % (y - 26))
            b.append(T(300, y + 30, "30S", anchor="middle", weight=600, cls="lbl"))
            b.append(T(300, y - 26, "50S", anchor="middle", weight=600, cls="lbl"))
            x1, x2 = 220, 380
        # mRNA, SD and start codon drawn over the ribosome
        b.append(mrna(60, 470, y))
        b.append(rect(208, y - 7, 46, 14, "sd", 2) + T(231, y + 4, "SD", cls="on-sd", anchor="middle", size=10, weight=600))
        b.append(rect(290, y - 7, 34, 14, "aug", 2) + T(307, y + 4, "AUG", cls="on-aug", anchor="middle", size=10, weight=600))
        # nuclease cuts
        for x in (x1, x2):
            b.append(T(x, y - 14 if kind == "30S" else y + 52, "✂", anchor="middle", size=16, cls="ru"))
        b.append(T(60, y - 40 if kind == "30S" else y - 62, lab_en, lab_fr, weight=600, cls="lbl"))
        # protected fragment = read
        b.append(line(490, y, 520, y, "arr") + '<path d="M520 %g l-7 -4 v8z" class="arrh"/>' % y)
        b.append(rect(535, y - 6, (x2 - x1) * 0.9, 12, "read", 3))
        b.append(T(535, y - 14, "read: the piece the ribosome protected", "lecture : le morceau protégé par le ribosome", size=11, cls="mut"))
        b.append(T(535 + (x2 - x1) * 0.9 + 6, y + 4, "short" if kind == "30S" else "longer",
                   "courte" if kind == "30S" else "plus longue", size=11, cls="mut"))
    b.append(T(60, 268, "Micrococcal nuclease digests the mRNA that no ribosome covers (✂); the protected pieces are sequenced and mapped back.",
               "La nucléase micrococcique digère l'ARNm qu'aucun ribosome ne couvre (✂) ; les morceaux protégés sont séquencés.",
               size=11, cls="mut"))
    b.append(T(60, 285, "Read ends locate the ribosome: the 3′ end is the sharper edge in these data (A2).",
               "Les extrémités des lectures situent le ribosome : ici l'extrémité 3′ est le bord le plus net (A2).", size=11, cls="mut"))
    return svg(760, 295, "".join(b), "30S and 70S footprints")


# ---------------------------------------------------------------- 2. regions

def regions():
    """FarUTR / PreStart / Start / ORF by the ends of a read (30S-seq definitions)."""
    X = lambda p: 520 + p * 2.2
    b = []
    y = 70
    b.append(line(X(-215), y, X(75), y, "rna", w=3))
    b.append(T(X(-215) - 8, y + 4, "5′", anchor="end", cls="mut") + T(X(75) + 8, y + 4, "3′", cls="mut"))
    # TSS flag
    b.append(line(X(-200), y, X(-200), y - 26, "ln") + '<path d="M%g %g h16 l-4 4 4 4 h-16z" class="flag"/>' % (X(-200), y - 26))
    b.append(T(X(-200), y - 32, "TSS (RegulonDB)", size=11, cls="mut"))
    # 5' UTR and ORF
    b.append(T((X(-200) + X(0)) / 2, y + 22, "5′ UTR: the 5′ region tested (step 15, up to 400 nt)",
               "5′ UTR : la région 5′ testée (étape 15, jusqu'à 400 nt)", anchor="middle", size=11, cls="mut"))
    b.append(rect(X(0), y - 7, X(3) - X(0), 14, "aug", 2))
    b.append(rect(X(3), y - 5, X(75) - X(3), 10, "orf", 2))
    b.append(T(X(40), y + 22, "ORF", anchor="middle", size=11, cls="mut"))
    b.append(T(X(1.5), y - 14, "AUG", anchor="middle", size=10, weight=600, cls="lbl"))
    # boundaries
    for p, lab in ((-20, "−20"), (0, "0"), (2, "+2")):
        b.append(line(X(p), y + 30, X(p), 238, "grid", dash=True))
        b.append(T(X(p) + (6 if p == 2 else (-4 if p == 0 else 0)), 252, lab, anchor="middle", size=10, cls="mut"))
    # example reads, one per region
    reads = [("far", -95, -70, "FarUTR", "3′ end at −20 or upstream", "extrémité 3′ à −20 ou en amont"),
             ("pre", -38, -12, "PreStart", "3′ end from −19 to +1", "extrémité 3′ de −19 à +1"),
             ("sta", -12, 14, "Start", "covers the start codon (5′ ≤ 0, 3′ ≥ +2)", "couvre le codon d'initiation (5′ ≤ 0, 3′ ≥ +2)"),
             ("orf", 22, 48, "ORF", "5′ end inside the ORF", "extrémité 5′ dans l'ORF")]
    for i, (c, s, e, name, en, fr) in enumerate(reads):
        yy = 118 + i * 30
        b.append(rect(X(s), yy - 6, X(e) - X(s), 12, "rd-" + c, 3))
        b.append('<circle cx="%g" cy="%g" r="3.2" class="end3"/>' % (X(e), yy))
        b.append(T(X(-215), yy + 4, name, weight=600, cls="lbl"))
        b.append(T(X(-215) + 70, yy + 4, en, fr, size=11, cls="mut"))
    b.append('<circle cx="%g" cy="272" r="3.2" class="end3"/>' % X(-212))
    b.append(T(X(-212) + 9, 276, "3′ end of the read. 30S-seq definitions; the start region of step 17b is −20 to +14.",
               "extrémité 3′ de la lecture. Définitions de 30S-seq ; la région d'initiation de l'étape 17b va de −20 à +14.", size=11, cls="mut"))
    return svg(760, 285, "".join(b), "Regions of a 5′ UTR")


# ---------------------------------------------------------------- 3. calling a uRBS

def _track(xs, x0, y0, w, h, cls):
    """Area path of values xs (0..1) over width w, baseline y0."""
    n = len(xs)
    pts = " ".join("%.1f,%.1f" % (x0 + i * w / (n - 1), y0 - v * h) for i, v in enumerate(xs))
    return '<polygon points="%g,%g %s %g,%g" class="%s"/>' % (x0, y0, pts, x0 + w, y0, cls)


def calling():
    """A peak of 30S reads in the 5′ UTR, the 30S-seq rule, and the per-gene permutation null."""
    rnd = random.Random(7)
    n = 60
    peak = [0.04 + 0.03 * rnd.random() for _ in range(n)]
    for i in range(n):
        d = i - 22
        peak[i] += 0.85 * pow(2.718, -d * d / 10.0)
    b = []
    # left panel: observed
    x0, w = 40, 300
    b.append(T(x0, 22, "1 · The observed 5′ UTR", "1 · La 5′ UTR observée", weight=600, cls="lbl"))
    b.append(T(x0, 48, "30S", size=11, cls="mut"))
    b.append(_track(peak, x0, 120, w, 62, "a30"))
    b.append(line(x0, 120 - 0.2 * 62, x0 + w, 120 - 0.2 * 62, "grid", dash=True))
    b.append(T(x0 + w, 120 - 0.2 * 62 - 4, "10 % of the Start reads", "10 % des lectures Start", anchor="end", size=10, cls="mut"))
    sx1, sx2 = x0 + 17 * w / (n - 1), x0 + 27 * w / (n - 1)
    b.append(rect(sx1, 124, sx2 - sx1, 8, "site", 2))
    b.append(T((sx1 + sx2) / 2, 146, "site (15–45 nt)", "site (15–45 nt)", anchor="middle", size=10, cls="mut"))
    seventy = [0.03 + 0.05 * rnd.random() for _ in range(n)]
    b.append(T(x0, 166, "70S", size=11, cls="mut"))
    b.append(_track(seventy, x0, 196, w, 62, "a70"))
    b.append(line(x0, 196, x0 + w, 196, "ln"))
    b.append(rect(x0 + w + 6, 120 - 48, 14, 48, "start", 2))
    b.append(T(x0 + w + 13, 134, "Start", anchor="middle", size=10, cls="mut"))
    rule = [("30S on the site ≥ 30S on Start", "30S sur le site ≥ 30S sur Start"),
            ("30S / 70S ≥ 5 (RPM)", "30S / 70S ≥ 5 (RPM)"),
            ("≥ 10 30S reads", "≥ 10 lectures 30S")]
    b.append(T(x0, 224, "30S-seq rule: a uRBS if", "Règle de 30S-seq : un uRBS si", size=11, weight=600, cls="lbl"))
    for i, (en, fr) in enumerate(rule):
        b.append(T(x0 + 8, 242 + i * 16, "✓ " + en, "✓ " + fr, size=11, cls="mut"))
    # right panel: permutations
    x1 = 420
    b.append(T(x1, 22, "2 · The same reads, shuffled along the UTR", "2 · Les mêmes lectures, mélangées le long de la UTR",
               weight=600, cls="lbl"))
    for k in range(3):
        yb = 62 + k * 34
        sh = [0.05 + 0.25 * rnd.random() ** 3 for _ in range(n)]
        j = rnd.randrange(8, n - 8)
        sh[j] += 0.3
        b.append(_track(sh, x1, yb, 170, 30, "anull"))
        b.append(line(x1, yb, x1 + 170, yb, "ln"))
        jx = x1 + j * 170 / (n - 1)
        b.append('<circle cx="%.1f" cy="%.1f" r="3" class="best"/>' % (jx, yb - sh[j] * 30))
    b.append(T(x1 + 85, 176, "… 200 times, per gene", "… 200 fois, par gène", anchor="middle", size=10, cls="mut"))
    b.append(T(x1, 196, "best null site of each shuffle", "meilleur site nul de chaque mélange", size=10, cls="mut"))
    b.append('<circle cx="%g" cy="192" r="3" class="best"/>' % (x1 - 8))
    # null distribution
    hx, hy = 610, 150
    bars = [2, 5, 9, 12, 10, 7, 4, 2, 1]
    for i, v in enumerate(bars):
        b.append(rect(hx + i * 12, hy - v * 7, 10, v * 7, "hist", 1))
    b.append(line(hx - 4, hy, hx + 130, hy, "ln"))
    ox = hx + 122
    b.append(line(ox, hy, ox, hy - 92, "obs", w=2.5))
    b.append(T(ox, hy - 96, "observed", "observé", anchor="middle", size=10, cls="ol", weight=600))
    b.append(T(hx + 54, hy + 16, "null scores", "scores nuls", anchor="middle", size=10, cls="mut"))
    b.append(T(x1, 236, "p = share of shuffles whose best site beats the observed one;",
               "p = part des mélanges dont le meilleur site bat le site observé ;", size=11, cls="mut"))
    b.append(T(x1, 254, "Benjamini–Hochberg q ≤ 0.05 → uRBS_fdr.",
               "Benjamini–Hochberg q ≤ 0,05 → uRBS_fdr.", size=11, cls="mut"))
    b.append(T(x1, 272, "Same gene, same depth, same reads: only the position changes.",
               "Même gène, mêmes lectures : seule la position change.", size=11, cls="mut"))
    return svg(760, 290, "".join(b), "Calling a uRBS")


# ---------------------------------------------------------------- 4. equal depth

def rarefaction(wt_median, wt_range, mut, mut_label="ΔrbfA"):
    """WT subsampled to the depth of a mutant before counting uRBS."""
    rnd = random.Random(3)
    b = []

    def pool(cx, cy, r, n, cls):
        s = []
        k = 0
        while k < n:
            x, y = rnd.uniform(-r, r), rnd.uniform(-r, r)
            if x * x + y * y <= r * r:
                s.append('<circle cx="%.1f" cy="%.1f" r="2.6" class="%s"/>' % (cx + x, cy + y, cls))
                k += 1
        return "".join(s)

    b.append(pool(90, 110, 62, 150, "dot-wt"))
    b.append(T(90, 196, "Wild type: all reads", "Type sauvage : toutes les lectures", anchor="middle", size=11, cls="mut"))
    b.append(line(165, 110, 225, 110, "arr") + '<path d="M225 110 l-7 -4 v8z" class="arrh"/>')
    b.append(T(195, 98, "draw", "tirage", anchor="middle", size=10, cls="mut"))
    b.append(pool(270, 110, 24, 16, "dot-wt"))
    b.append(T(270, 160, "WT at %s depth" % mut_label, "WT à la profondeur de %s" % mut_label, anchor="middle", size=11, cls="mut"))
    b.append(T(270, 176, "× 10 draws", "× 10 tirages", anchor="middle", size=10, cls="mut"))
    b.append(pool(390, 110, 24, 16, "dot-mut"))
    b.append(T(390, 160, mut_label, anchor="middle", size=11, cls="mut"))
    b.append(T(330, 114, "vs", anchor="middle", size=12, cls="lbl", weight=600))
    # counts
    bx, by, sc = 470, 160, 5.5
    if wt_median is not None and mut is not None:
        lo, hi = wt_range or (wt_median, wt_median)
        b.append(T(bx, 36, "uRBS_fdr called", "uRBS_fdr appelés", weight=600, cls="lbl"))
        b.append(rect(bx, by - wt_median * sc, 46, wt_median * sc, "bar-wt", 2))
        b.append(line(bx + 23, by - lo * sc, bx + 23, by - hi * sc, "rng", w=2))
        b.append(T(bx + 23, by - hi * sc - 6, "%g (%g–%g)" % (wt_median, lo, hi), anchor="middle", size=11, cls="lbl"))
        b.append(rect(bx + 70, by - mut * sc, 46, max(mut * sc, 1), "bar-mut", 2))
        b.append(T(bx + 93, by - mut * sc - 6, "%g" % mut, anchor="middle", size=11, cls="lbl"))
        b.append(line(bx - 6, by, bx + 130, by, "ln"))
        b.append(T(bx + 23, by + 16, "WT, draws", "WT, tirages", anchor="middle", size=10, cls="mut"))
        b.append(T(bx + 93, by + 16, mut_label, anchor="middle", size=10, cls="mut"))
    b.append(T(20, 226, "A smaller library finds fewer sites by itself. Drawing the wild type down to the same depth",
               "Une banque plus petite trouve moins de sites par elle-même. Réduire le type sauvage à la même profondeur",
               size=11, cls="mut"))
    b.append(T(20, 243, "separates the effect of the mutation from the effect of depth (C2; median and range of the 10 draws).",
               "sépare l'effet de la mutation de celui de la profondeur (C2 ; médiane et étendue des 10 tirages).",
               size=11, cls="mut"))
    return svg(640, 255, "".join(b), "Comparing genotypes at equal depth")


# ---------------------------------------------------------------- 5. anti-SD pairing

def pairing():
    """An SD-like site pairing with the 3′ end of the 16S rRNA, and the shuffle control."""
    top = "UAAGGAGGUAAUC"
    bot = "AUUCCUCCACUAG"   # 3' -> 5' of GAUCACCUCCUUA
    pairs = range(1, 9)
    x0, dx, yt, yb = 120, 22, 78, 128
    b = []
    b.append(T(20, 24, "1 · Pairing (step 16)", "1 · Appariement (étape 16)", weight=600, cls="lbl"))
    b.append(T(x0 - 14, yt + 4, "site  5′", "site  5′", anchor="end", size=11, cls="mut"))
    b.append(T(x0 + dx * len(top) + 2, yt + 4, "3′", size=11, cls="mut"))
    b.append(T(x0 - 14, yb + 4, "16S rRNA  3′", "ARNr 16S  3′", anchor="end", size=11, cls="mut"))
    b.append(T(x0 + dx * len(bot) + 2, yb + 4, "5′", size=11, cls="mut"))
    for i, ch in enumerate(top):
        c = "nt-sd" if 2 <= i <= 7 else "nt"
        b.append(T(x0 + i * dx + 6, yt + 4, ch, anchor="middle", size=15, cls=c, weight=600 if c == "nt-sd" else None))
    for i, ch in enumerate(bot):
        c = "nt-asd" if i in pairs else "nt"
        b.append(T(x0 + i * dx + 6, yb + 4, ch, anchor="middle", size=15, cls=c, weight=600 if i in pairs else None))
    for i in pairs:
        b.append(line(x0 + i * dx + 6, yt + 10, x0 + i * dx + 6, yb - 14, "pair", w=2))
    b.append(T(x0 + dx * 5.5, yt - 18, "SD-like motif", "motif de type SD", anchor="middle", size=11, cls="ru", weight=600))
    b.append(T(x0 + dx * 4.5, yb + 26, "anti-SD", anchor="middle", size=11, cls="ol", weight=600))
    b.append(T(20, 186, "dG of the duplex (RNAduplex): the more negative, the stronger the pairing.",
               "dG du duplex (RNAduplex) : plus il est négatif, plus l'appariement est fort.", size=11, cls="mut"))
    # shuffle control
    x1 = 470
    b.append(T(x1, 24, "2 · Beyond composition", "2 · Au-delà de la composition", weight=600, cls="lbl"))
    b.append(T(x1, 50, "the same letters, shuffled 20 times:", "les mêmes lettres, mélangées 20 fois :", size=11, cls="mut"))
    for k, s in enumerate(("AGUAGGCUAAGUG", "GAUAUGCGAGAUA", "UGAAGCAUGAUGA")):
        b.append(T(x1 + 4, 72 + k * 17, s, size=12, cls="mono"))
    b.append(T(x1 + 4, 72 + 3 * 17, "…", size=12, cls="mut"))
    ax, ay = x1, 172
    b.append(line(ax, ay, ax + 250, ay, "ln"))
    b.append(T(ax, ay + 16, "more negative dG", "dG plus négatif", size=10, cls="mut"))
    b.append(T(ax + 250, ay + 16, "weaker", "plus faible", anchor="end", size=10, cls="mut"))
    rnd = random.Random(5)
    for _ in range(20):
        x = ax + 130 + rnd.gauss(0, 22)
        b.append(line(x, ay - 4, x, ay - 18, "tick"))
    med = ax + 130
    b.append(line(med, ay - 2, med, ay - 26, "ln", w=2))
    b.append(T(med, ay - 30, "median of the copies", "médiane des copies", anchor="middle", size=10, cls="mut"))
    sx = ax + 40
    b.append(line(sx, ay - 2, sx, ay - 26, "obs", w=3))
    b.append(T(sx, ay - 30, "site", anchor="middle", size=10, cls="ol", weight=600))
    b.append(line(sx, ay + 24, med, ay + 24, "rng", w=1.5))
    b.append(line(sx, ay + 20, sx, ay + 28, "rng") + line(med, ay + 20, med, ay + 28, "rng"))
    b.append(T((sx + med) / 2, ay + 40, "dG_excess = dG − median", anchor="middle", size=11, cls="lbl", weight=600))
    b.append(T(x1, 234, "dG_excess < 0: the site pairs better than its own letters", "dG_excess < 0 : le site s'apparie mieux que ses lettres",
               size=11, cls="mut"))
    b.append(T(x1, 250, "would by chance; G+C alone does not explain it.", "ne le feraient au hasard ; le G+C seul ne l'explique pas.",
               size=11, cls="mut"))
    b.append(T(20, 250, "Illustrative sequence; anti-SD: 3′ end of the 16S rRNA, GAUCACCUCCUUA.",
               "Séquence d'exemple ; anti-SD : extrémité 3′ de l'ARNr 16S, GAUCACCUCCUUA.", size=10, cls="mut"))
    return svg(760, 262, "".join(b), "Anti-SD pairing and the shuffle control")


# ---------------------------------------------------------------- 6. graphical abstract

def _arrowhead(x, y, dx, dy, cls="arrh", s=7):
    """Filled arrowhead at (x, y) pointing along (dx, dy)."""
    n = (dx * dx + dy * dy) ** 0.5 or 1
    ux, uy = dx / n, dy / n
    px, py = -uy, ux
    return '<path d="M%.1f %.1f L%.1f %.1f L%.1f %.1f z" class="%s"/>' % (
        x, y, x - s * ux + s * .55 * px, y - s * uy + s * .55 * py, x - s * ux - s * .55 * px, y - s * uy - s * .55 * py, cls)


def _hairpin(xl, xr, y0, ytop, r):
    """Stem from the baseline y0 up to ytop, closed by a loop of radius r; base pairs as rungs."""
    cx = (xl + xr) / 2
    s = ['<path d="M%g %g V%g A%g %g 0 1 1 %g %g V%g" class="rna2" fill="none"/>' % (xl, y0, ytop, r, r, xr, ytop, y0)]
    yy = y0 - 8
    while yy > ytop + 4:
        s.append(line(xl + 2, yy, xr - 2, yy, "bp", w=1.5))
        yy -= 9
    return "".join(s), cx


def abstract():
    """The hypothesis of the proposal in one picture, and the step that tests each part of it."""
    b = []
    y = 160
    # mRNA with a hairpin over the start region
    b.append(line(644, y, 860, y, "rna", w=3))
    hp, cx = _hairpin(596, 644, y, 92, 24)
    b.append(hp)
    b.append(T(32, y + 4, "5′", anchor="end", cls="mut") + T(868, y + 4, "3′", cls="mut"))
    b.append(rect(589, 112, 14, 30, "aug", 2))
    b.append(T(584, 131, "AUG", anchor="end", size=11, weight=600, cls="ol"))
    b.append(T(cx, 50, "main door: the start region, folded", "porte principale : la région d'initiation, repliée",
               anchor="middle", size=11, weight=600, cls="lbl"))
    # blocked 30S
    b.append('<ellipse cx="%g" cy="%g" rx="44" ry="17" class="s30-off"/>' % (cx, y + 36))
    b.append(T(cx, y + 41, "30S", anchor="middle", size=11, weight=600, cls="mut"))
    b.append(T(cx + 52, y + 42, "✕", size=16, cls="ru", weight=600))
    b.append(T(cx, y + 72, "cannot land on the AUG", "ne peut pas se poser sur l'AUG", anchor="middle", size=11, cls="mut"))
    # uRBS with its uSD and a 30S on it
    b.append('<ellipse cx="300" cy="%g" rx="56" ry="20" class="s30"/>' % (y + 16))
    b.append(line(40, y, 596, y, "rna", w=3))
    b.append(rect(262, y - 8, 76, 16, "urbs", 3))
    b.append(rect(282, y - 6, 34, 12, "sd", 2))
    b.append(T(299, y + 3.5, "uSD", anchor="middle", size=9.5, weight=600, cls="on-sd"))
    b.append(T(300, y + 31, "30S", anchor="middle", size=11, weight=600, cls="lbl"))
    b.append(T(300, 104, "side entrance: an upstream site (uRBS)", "entrée latérale : un site en amont (uRBS)",
               anchor="middle", size=11, weight=600, cls="lbl"))
    b.append(T(300, 120, "open, with an SD-like motif that pairs with the anti-SD", "ouvert, avec un motif SD qui s'apparie à l'anti-SD",
               anchor="middle", size=10.5, cls="mut"))
    # path from the uRBS to the start codon
    b.append('<path d="M360 %g C 430 %g, 520 %g, 572 %g" class="harr" fill="none"/>' % (y + 26, y + 80, y + 70, y + 30))
    b.append(_arrowhead(574, y + 27, 1, -0.9, "harrh"))
    b.append(T(470, y + 92, "then reaches the start codon? (the hypothesis)", "puis atteint le codon d'initiation ? (l'hypothèse)",
               anchor="middle", size=11, cls="ru", weight=600))
    # what each step asks
    chips = [("15", ["Are there sites?"], ["Y a-t-il des sites ?"]),
             ("16", ["Do they pair with", "the anti-SD?"], ["S'apparient-ils", "à l'anti-SD ?"]),
             ("17", ["Are they open?"], ["Sont-ils ouverts ?"]),
             ("17b", ["Is the main door", "jammed?"], ["La porte principale", "est-elle coincée ?"]),
             ("19", ["Are they kept in", "related bacteria?"], ["Sont-ils gardés chez", "des bactéries proches ?"]),
             ("15b", ["Do the ΔrbfA and ΔksgA", "mutants lose them?"], ["Les mutants ΔrbfA et", "ΔksgA les perdent-ils ?"])]
    cw, gap, x0, yc = 136, 8, 40, 276
    for i, (n, en, fr) in enumerate(chips):
        x = x0 + i * (cw + gap)
        b.append(rect(x, yc, cw, 56, "chip", 8))
        b.append(T(x + 10, yc + 17, n, size=11, weight=600, cls="ru"))
        for k in range(max(len(en), len(fr))):
            b.append(T(x + 10, yc + 33 + k * 14, en[k] if k < len(en) else "", fr[k] if k < len(fr) else "", size=10.5, cls="lbl"))
    b.append(T(40, 264, "What each step asks", "Ce que demande chaque étape", size=11, weight=600, cls="mut"))
    return svg(900, 342, "".join(b), "Graphical abstract: the hypothesis")


# ---------------------------------------------------------------- 6b. hero illustration

def hero():
    """Decorative drawing beside the title: a 30S on an upstream site, its footprint reads, a folded start."""
    b = []
    y = 150
    # folded start region with its AUG
    hp, cx = _hairpin(318, 346, y, 92, 14)
    b.append(rect(311, y - 30, 12, 24, "aug", 2))
    b.append(T(306, y - 14, "AUG", anchor="end", size=11, weight=600, cls="ol"))
    # the 30S: body and head
    b.append('<g class="h30"><ellipse cx="150" cy="%g" rx="66" ry="34" class="s30"/>' % (y - 6))
    b.append('<ellipse cx="124" cy="%g" rx="36" ry="22" class="s30"/>' % (y - 40))
    b.append(T(170, y - 12, "30S", anchor="middle", size=13, weight=600, cls="lbl") + '</g>')
    # mRNA over the 30S, with the uSD under it
    b.append(line(30, y, 318, y, "rna", w=3) + hp + line(346, y, 400, y, "rna", w=3))
    b.append(T(22, y + 4, "5′", anchor="end", cls="mut") + T(408, y + 4, "3′", cls="mut"))
    b.append(rect(124, y - 7, 40, 14, "sd", 2))
    b.append(T(144, y + 3.5, "uSD", anchor="middle", size=9.5, weight=600, cls="on-sd"))
    # where it may go next
    b.append('<g class="harrow"><path d="M220 %g C 250 %g, 280 %g, 300 %g" class="harr" fill="none"/>' % (y - 30, y - 62, y - 58, y - 34))
    b.append(_arrowhead(302, y - 31, 0.6, 1, "harrh") + '</g>')
    # the footprint: reads piled under the protected stretch
    reads = [(96, 58), (104, 50), (92, 64), (110, 44), (100, 56), (98, 60), (106, 48)]
    b.append('<g class="hreads">')
    for i, (x, w) in enumerate(reads):
        b.append(rect(x, y + 24 + i * 9, w, 5, "read hr%d" % i, 2))
    b.append(line(90, y + 16, 90, y + 92, "ln", dash=True) + line(170, y + 16, 170, y + 92, "ln", dash=True))
    b.append(T(180, y + 60, "footprint reads", "lectures d'empreinte", size=10.5, cls="mut") + '</g>')
    return ('<svg class="cx hero-art" viewBox="0 0 420 260" aria-hidden="true" %s>%s</svg>' % (FONT, "".join(b)))


# ---------------------------------------------------------------- 7. structure (steps 17 / 17b)

def structure():
    """Accessibility of a window, the opening cost beyond G+C, and the net balance dG_total."""
    b = []
    # panel 1: how open
    b.append(T(20, 24, "1 · How open (acc)", "1 · À quel point c'est ouvert (acc)", weight=600, cls="lbl"))
    y = 196
    b.append(line(30, y, 150, y, "rna", w=3) + line(186, y, 318, y, "rna", w=3))
    hp, _ = _hairpin(150, 186, y, 104, 18)
    b.append(hp)
    b.append(rect(52, y - 11, 60, 22, "win-open", 4))
    b.append(T(82, y + 30, "open window:", "fenêtre ouverte :", anchor="middle", size=10.5, cls="mut"))
    b.append(T(82, y + 44, "acc high", "acc élevée", anchor="middle", size=10.5, cls="ol", weight=600))
    b.append(rect(142, 120, 16, 66, "win-closed", 4))
    b.append(T(136, 88, "paired window: acc low", "fenêtre appariée : acc faible", anchor="end", size=10.5, cls="ru", weight=600))
    b.append(line(137, 92, 146, 118, "ln"))
    b.append(rect(262, y - 7, 18, 14, "aug", 2))
    b.append(line(246, y + 16, 300, y + 16, "rng") + line(246, y + 12, 246, y + 20, "rng") + line(300, y + 12, 300, y + 20, "rng"))
    b.append(T(273, y + 30, "start region", "région d'initiation", anchor="middle", size=10.5, cls="mut"))
    b.append(T(273, y + 44, "−20 … +14 (17b)", anchor="middle", size=10.5, cls="mut"))
    b.append(T(20, 44, "RNAplfold: the chance that each base", "RNAplfold : la probabilité que chaque base", size=10.5, cls="mut"))
    b.append(T(20, 58, "is unpaired, averaged over the window", "soit non appariée, moyennée sur la fenêtre", size=10.5, cls="mut"))
    # panel 2: cost beyond G+C
    x0, x1, yb, yt = 380, 540, 210, 86
    b.append(T(360, 24, "2 · Cost beyond G+C", "2 · Coût au-delà du G+C", weight=600, cls="lbl"))
    b.append(line(x0, yb, x1, yb, "ln") + line(x0, yb, x0, yt, "ln"))
    rnd = random.Random(11)
    for _ in range(34):
        gx = rnd.uniform(0.05, 0.95)
        gy = 0.15 + 0.7 * gx + rnd.gauss(0, 0.07)
        b.append('<circle cx="%.1f" cy="%.1f" r="2.6" class="dot-bg"/>' % (x0 + gx * (x1 - x0), yb - gy * (yb - yt)))
    b.append(line(x0 + 4, yb - 0.17 * (yb - yt), x1 - 4, yb - 0.85 * (yb - yt), "fit", w=1.5))
    sx, sy_fit, sy = x0 + 0.5 * (x1 - x0), yb - 0.5 * (yb - yt), yb - 0.82 * (yb - yt)
    b.append(line(sx, sy_fit - 2, sx, sy + 6, "obs", w=2) + _arrowhead(sx, sy + 5, 0, -1, "arrh-ol"))
    b.append('<circle cx="%.1f" cy="%.1f" r="4.5" class="dot-site"/>' % (sx, sy))
    b.append(T(sx + 8, sy + 2, "site", size=10.5, cls="ol", weight=600))
    b.append(T(sx - 8, (sy + sy_fit) / 2 + 4, "dG_open_gc", anchor="end", size=10.5, cls="lbl", weight=600))
    b.append(T((x0 + x1) / 2, yb + 16, "G+C of the window", "G+C de la fenêtre", anchor="middle", size=10.5, cls="mut"))
    b.append(T(x0 - 8, yt - 8, "dG_open: cost to open", "dG_open : coût d'ouverture", size=10.5, cls="mut"))
    b.append(T(360, 244, "line: what G+C and length predict,", "droite : ce que prédisent G+C et longueur,", size=10.5, cls="mut"))
    b.append(T(360, 258, "fitted on the background windows", "ajustée sur les fenêtres de fond", size=10.5, cls="mut"))
    # panel 3: net balance
    z = 150
    b.append(T(590, 24, "3 · Net balance (dG_total)", "3 · Bilan net (dG_total)", weight=600, cls="lbl"))
    b.append(line(596, z, 750, z, "ln"))
    b.append(rect(606, z, 34, 70, "bar-wt", 2))
    b.append(rect(656, z - 42, 34, 42, "bar-mut", 2))
    b.append(rect(706, z, 34, 28, "bar-net", 2))
    b.append(T(623, z + 90, "pairing", "appariement", anchor="middle", size=10.5, cls="mut"))
    b.append(T(673, z - 50, "opening", "ouverture", anchor="middle", size=10.5, cls="mut"))
    b.append(T(723, z + 44, "dG_total", anchor="middle", size=10.5, cls="lbl", weight=600))
    b.append(T(642, z + 3, "+", size=14, cls="mut") + T(692, z + 3, "=", size=14, cls="mut"))
    b.append(T(590, 254, "anti-SD duplex + cost of opening", "duplex anti-SD + coût d'ouverture", size=10.5, cls="mut"))
    b.append(T(590, 268, "its paired bases (as in IntaRNA)", "de ses bases appariées (IntaRNA)", size=10.5, cls="mut"))
    return svg(760, 282, "".join(b), "Accessibility, opening cost and dG_total")


# ---------------------------------------------------------------- 8. conservation (step 19)

def conservation():
    """Orthologs aligned on their start codon: is the uSD at the same distance?"""
    b = []
    rows = [("Escherichia coli", "ref", 330, True), ("Citrobacter", "yes", 337, True), ("Salmonella", "yes", 322, True),
            ("Klebsiella", "yes", 341, True), ("Serratia", "no", 258, True), ("Yersinia", "no", None, True)]
    xs, xa, y0, dy = 180, 640, 58, 30
    yN = y0 + dy * (len(rows) - 1)
    b.append(rect(330 - 22, y0 - 16, 44, yN - y0 + 32, "shade", 4))
    b.append(T(330, y0 - 24, "same distance ± 10 nt", "même distance ± 10 nt", anchor="middle", size=10.5, cls="mut"))
    b.append(T(xa + 70, y0 - 24, "uSD", anchor="middle", size=10.5, weight=600, cls="lbl"))
    b.append(T(xa + 106, y0 - 24, "SD", anchor="middle", size=10.5, weight=600, cls="lbl"))
    for i, (name, kind, pos, canon) in enumerate(rows):
        y = y0 + i * dy
        b.append(T(20, y + 4, name, size=11.5, cls="lbl", italic=True))
        b.append(line(xs, y, xa, y, "rna", w=2.2))
        b.append(rect(xa, y - 6, 18, 12, "aug", 2))
        if canon:
            b.append(rect(xa - 34, y - 5, 22, 10, "sd", 2))
        if pos is not None:
            b.append(rect(pos - 13, y - 5, 26, 10, "sd" if kind != "no" else "sd-off", 2))
        mark = {"ref": "·", "yes": "✓", "no": "–"}[kind]
        b.append(T(xa + 70, y + 4, mark, anchor="middle", size=13, cls="ol" if kind == "yes" else "mut", weight=600))
        b.append(T(xa + 106, y + 4, "✓", anchor="middle", size=13, cls="ol", weight=600))
        if i == 0:
            b.append(T(xa + 9, y - 10, "AUG", anchor="middle", size=9.5, weight=600, cls="ol"))
    yt = yN + 34
    b.append(T(20, yt, "Each gene's ortholog (reciprocal best hits) aligned on its start codon, with 420 nt upstream. The uSD is kept when the ortholog",
               "L'orthologue de chaque gène (meilleurs hits réciproques) aligné sur son codon d'initiation, avec 420 nt en amont. L'uSD est gardé quand l'orthologue",
               size=10.5, cls="mut"))
    b.append(T(20, yt + 15, "has a motif at least as strong within 10 nt of the same distance. Expected: the share of positions of its 5′ region with such a motif.",
               "a un motif au moins aussi fort à moins de 10 nt de la même distance. Attendu : la part des positions de sa région 5′ avec un tel motif.",
               size=10.5, cls="mut"))
    b.append(T(20, yt + 30, "Here 3 of 5 keep it; observed / expected compares that with chance. The canonical SD next to the AUG is the positive control.",
               "Ici 3 sur 5 le gardent ; observé / attendu compare cela au hasard. Le SD canonique près de l'AUG est le contrôle positif.",
               size=10.5, cls="mut"))
    return svg(760, yt + 42, "".join(b), "Conservation of the uSD position")


# ---------------------------------------------------------------- 9. candidate score (step 20)

def score(example=None):
    """Four evidences become percentiles among the uRBS of the same genotype and region; their mean is the score."""
    ex = example or {}
    gene = ex.get("gene", "")
    vals = [ex.get(k) for k in ("pct_strength", "pct_usd", "pct_access", "pct_conservation")]
    vals = [v if v is not None else d for v, d in zip(vals, (0.8, 0.9, 0.85, 1.0))]
    sc = ex.get("score")
    if sc is None:
        sc = sum(vals) / len(vals)
    rows = [("strength", "force", "30S/70S and −q", "30S/70S et −q"),
            ("anti-SD pairing", "appariement anti-SD", "−dG_excess", "−dG_excess"),
            ("access", "accès", "−dG_total", "−dG_total"),
            ("conservation", "conservation", "uSD excess (FarUTR only)", "excès d'uSD (FarUTR seulement)")]
    b = []
    t_en = "Example: %s, among the WT FarUTR uRBS" % gene if gene else "Example: one uRBS among those of its genotype and region"
    t_fr = "Exemple : %s, parmi les uRBS FarUTR du WT" % gene if gene else "Exemple : un uRBS parmi ceux de son génotype et de sa région"
    b.append(T(20, 24, t_en, t_fr, weight=600, cls="lbl", italic=False))
    x0, x1 = 250, 500
    rnd = random.Random(13)
    for i, ((en, fr, men, mfr), v) in enumerate(zip(rows, vals)):
        y = 60 + i * 40
        b.append(T(20, y, en, fr, size=11.5, weight=600, cls="lbl"))
        b.append(T(20, y + 14, men, mfr, size=10.5, cls="mut"))
        b.append(line(x0, y + 3, x1, y + 3, "grid", w=1))
        for _ in range(16):
            b.append('<circle cx="%.1f" cy="%.1f" r="3" class="dot-bg"/>' % (x0 + rnd.random() * (x1 - x0), y + 3))
        b.append('<circle cx="%.1f" cy="%.1f" r="5.5" class="dot-site"/>' % (x0 + v * (x1 - x0), y + 3))
        b.append(T(x1 + 16, y + 7, "%.2f" % v, size=11.5, weight=600, cls="ol"))
    b.append(T(x0, 222, "0", anchor="middle", size=10, cls="mut") + T(x1, 222, "1", anchor="middle", size=10, cls="mut"))
    b.append(T((x0 + x1) / 2, 222, "percentile", anchor="middle", size=10, cls="mut"))
    # score and rank
    sx = 600
    b.append(T(sx, 60, "score = mean", "score = moyenne", size=11.5, weight=600, cls="lbl"))
    b.append(rect(sx, 72, 140, 14, "track", 7) + rect(sx, 72, 140 * sc, 14, "bar-wt", 7))
    b.append(T(sx + 140, 104, "%.2f" % sc, anchor="end", size=11.5, weight=600, cls="ol"))
    b.append(T(sx, 136, "rank, within genotype", "rang, par génotype", size=11.5, weight=600, cls="lbl"))
    b.append(T(sx, 150, "and region:", "et région :", size=11.5, weight=600, cls="lbl"))
    b.append(rect(sx, 160, 140, 24, "chip", 6) + T(sx + 8, 176, "1 · uRBS_fdr, by score", "1 · uRBS_fdr, par score", size=10.5, cls="lbl"))
    b.append(rect(sx, 190, 140, 24, "chip", 6) + T(sx + 8, 206, "2 · rule only, by score", "2 · règle seule, par score", size=10.5, cls="lbl"))
    b.append(T(20, 250, "Equal weights, by choice: the table keeps every column so that the team can weigh them otherwise.",
               "Poids égaux, par choix : le tableau garde chaque colonne pour que l'équipe les pondère autrement.", size=10.5, cls="mut"))
    return svg(760, 262, "".join(b), "How the candidate score is built")


CSS = r"""
.concepts{display:grid;grid-template-columns:1fr;gap:1rem;margin-bottom:2rem}
.concept{margin:0 auto;width:100%;max-width:800px;box-sizing:border-box;background:var(--surface);border:1px solid var(--line);border-radius:14px;padding:1rem 1rem .8rem}
.concept svg{width:100%;max-width:760px;height:auto;display:block;margin:0 auto}
.concept figcaption{margin-top:.5rem;font-weight:600}
.concept figcaption .k{font-family:Literata,serif;color:var(--accent);margin-right:.35rem}
.cx text{fill:var(--fg)}
.cx .mut{fill:var(--muted)}.cx .lbl{fill:var(--fg)}.cx .ol{fill:var(--accent)}.cx .ru{fill:var(--rust)}
.cx .ln{stroke:var(--muted);stroke-width:1}.cx .grid{stroke:var(--line);stroke-width:1}
.cx .rna{stroke:var(--fg);stroke-linecap:round}
.cx .arr{stroke:var(--muted);stroke-width:1.5}.cx .arrh{fill:var(--muted)}
.cx .sd{fill:var(--rust)}.cx .on-sd,.cx .on-aug{fill:var(--surface)}.cx .aug{fill:var(--accent)}
.cx .orf{fill:var(--line)}
.cx .s30{fill:var(--accent-soft);stroke:var(--accent);stroke-width:1.5;opacity:.92}
.cx .s50{fill:var(--lab-soft);stroke:var(--lab);stroke-width:1.5;opacity:.92}
.cx .read{fill:var(--accent)}
.cx .flag{fill:var(--rust)}
.cx .rd-far{fill:#e3a27f}.cx .rd-pre{fill:var(--rust)}.cx .rd-sta{fill:var(--accent)}.cx .rd-orf{fill:var(--lab)}
.cx .end3{fill:var(--fg)}
.cx .a30{fill:var(--accent);opacity:.85}.cx .a70{fill:var(--lab);opacity:.6}.cx .anull{fill:var(--lab);opacity:.45}
.cx .site{fill:var(--rust)}.cx .start{fill:var(--accent);opacity:.5}
.cx .best{fill:var(--rust)}.cx .hist{fill:var(--lab);opacity:.55}.cx .obs{stroke:var(--accent)}
.cx .dot-wt{fill:var(--accent);opacity:.8}.cx .dot-mut{fill:var(--rust);opacity:.85}
.cx .bar-wt{fill:var(--accent)}.cx .bar-mut{fill:var(--rust)}.cx .rng{stroke:var(--fg)}
.cx .nt{fill:var(--muted)}.cx .nt-sd{fill:var(--rust)}.cx .nt-asd{fill:var(--accent)}.cx .pair{stroke:var(--line)}
.cx .mono{fill:var(--muted);font-family:ui-monospace,Consolas,monospace;letter-spacing:.12em}
.cx .tick{stroke:var(--lab);opacity:.7}
.cx .rna2{stroke:var(--fg);stroke-width:3;stroke-linejoin:round}.cx .bp{stroke:var(--muted)}
.cx .s30-off{fill:none;stroke:var(--lab);stroke-width:1.5;stroke-dasharray:5 4}
.cx .urbs{fill:var(--accent-soft);stroke:var(--accent);stroke-width:1}
.cx .harr{stroke:var(--rust);stroke-width:2;stroke-dasharray:6 4}.cx .harrh{fill:var(--rust)}
.cx .chip{fill:var(--bg);stroke:var(--line)}
.cx .win-open{fill:var(--accent);opacity:.22;stroke:var(--accent)}.cx .win-closed{fill:var(--rust);opacity:.22;stroke:var(--rust)}
.cx .dot-bg{fill:var(--lab);opacity:.5}.cx .dot-site{fill:var(--accent);stroke:var(--surface);stroke-width:1.5}
.cx .fit{stroke:var(--fg);stroke-dasharray:5 3}.cx .arrh-ol{fill:var(--accent)}
.cx .bar-net{fill:none;stroke:var(--fg);stroke-width:1.5;stroke-dasharray:4 3}
.cx .shade{fill:var(--accent-soft);opacity:.8}.cx .sd-off{fill:var(--rust);opacity:.35}.cx .track{fill:var(--line)}
.abstract{margin:1.5rem auto 0}
.hero-art{width:100%;max-width:420px;height:auto;display:block;margin-left:auto}
.hero-art .h30{animation:h30 9s ease-in-out infinite}
.hero-art .hreads{animation:hfade 9s linear infinite}
.hero-art .hreads rect{animation:hread 9s ease-out infinite both}
.hero-art .harrow{animation:harrow 9s ease-in-out infinite}
.hero-art .hr0{animation-delay:0.00s}
.hero-art .hr1{animation-delay:0.15s}
.hero-art .hr2{animation-delay:0.30s}
.hero-art .hr3{animation-delay:0.45s}
.hero-art .hr4{animation-delay:0.60s}
.hero-art .hr5{animation-delay:0.75s}
.hero-art .hr6{animation-delay:0.90s}
@keyframes h30{0%{transform:translateX(-140px);opacity:0}18%,88%{transform:none;opacity:1}100%{transform:none;opacity:0}}
@keyframes hread{0%,22%{opacity:0;transform:translateY(-8px)}30%,100%{opacity:1;transform:none}}
@keyframes hfade{0%,86%{opacity:1}100%{opacity:0}}
@keyframes harrow{0%,50%{opacity:0}62%,86%{opacity:1}100%{opacity:0}}
@media (prefers-reduced-motion:reduce){.hero-art *{animation:none!important}}
"""


def figure(key, svg_html, title_en, title_fr, text_en, text_fr, t):
    return ('<figure class="concept" id="sch-%s">%s<figcaption><span class="k">%s</span>%s'
            '<p class="cap">%s</p></figcaption></figure>'
            % (key, svg_html, t("Schematic", "Schéma"), t(title_en, title_fr), t(text_en, text_fr)))

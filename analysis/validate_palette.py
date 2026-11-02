#!/usr/bin/env python3
"""Python twin of the dataviz skill's validate_palette.js (checks 2, 3, 4, 4b, 5).

Thresholds and the Machado-Oliveira-Fernandes (2009) severity-1.0 matrices are
copied from that script so results are comparable. node is unavailable on this
cluster, so the colour checks are computed here instead of being eyeballed.
"""
import itertools, math, sys

BAND = {"light": (0.43, 0.77), "dark": (0.48, 0.67)}
CHROMA_FLOOR = 0.10
CVD_TARGET, CVD_FLOOR = 8.0, 6.0
NORMAL_FLOOR = 15.0
CONTRAST_MIN = 3.0
DEFAULT_SURFACE = {"light": "#fcfcfb", "dark": "#1a1a19"}
MACHADO = {
    "protan": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
    "deutan": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]],
    "tritan": [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.303900]],
}

def _s2lin(c): return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
def lin(h):
    h = h.strip().lstrip("#")
    return [_s2lin(int(h[i:i+2], 16) / 255) for i in (0, 2, 4)]
def rel_lum(h):
    r, g, b = lin(h); return 0.2126*r + 0.7152*g + 0.0722*b
def contrast(a, b):
    hi, lo = sorted((rel_lum(a), rel_lum(b)), reverse=True)
    return (hi + 0.05) / (lo + 0.05)
def oklab_from_lin(rgb):
    r, g, b = rgb
    l = (0.4122214708*r + 0.5363325363*g + 0.0514459929*b) ** (1/3)
    m = (0.2119034982*r + 0.6806995451*g + 0.1073969566*b) ** (1/3)
    s = (0.0883024619*r + 0.2817188376*g + 0.6299787005*b) ** (1/3)
    return (0.2104542553*l + 0.7936177850*m - 0.0040720468*s,
            1.9779984951*l - 2.4285922050*m + 0.4505937099*s,
            0.0259040371*l + 0.7827717662*m - 0.8086757660*s)
def oklch(h):
    L, a, b = oklab_from_lin(lin(h)); return L, math.hypot(a, b)
def simulate(h, kind):
    r, g, b = lin(h); M = MACHADO[kind]
    return [min(1.0, max(0.0, M[i][0]*r + M[i][1]*g + M[i][2]*b)) for i in range(3)]
def delta_e(h1, h2, kind=None):
    a = oklab_from_lin(simulate(h1, kind) if kind else lin(h1))
    b = oklab_from_lin(simulate(h2, kind) if kind else lin(h2))
    return 100 * math.dist(a, b)

def validate(palette, mode="light", surface=None, pairs="all", label=""):
    surface = surface or DEFAULT_SURFACE[mode]
    lo, hi = BAND[mode]
    rows, ok = [], True
    off = [(c, round(oklch(c)[0], 3)) for c in palette if not (lo <= oklch(c)[0] <= hi)]
    ok &= not off
    rows.append(("Lightness band", not off, f"outside L {lo}-{hi}: {off}" if off else f"all {len(palette)} inside L {lo}-{hi}"))
    lowc = [(c, round(oklch(c)[1], 3)) for c in palette if oklch(c)[1] < CHROMA_FLOOR]
    ok &= not lowc
    rows.append(("Chroma floor", not lowc, f"below {CHROMA_FLOOR} (reads gray): {lowc}" if lowc else f"all {len(palette)} >= {CHROMA_FLOOR}"))
    n = len(palette)
    pl = list(itertools.combinations(range(n), 2)) if pairs == "all" else [(i, i+1) for i in range(n-1)]
    worst_cvd, worst_pair, fails, warns = 1e9, None, [], []
    for i, j in pl:
        d = min(delta_e(palette[i], palette[j], "protan"), delta_e(palette[i], palette[j], "deutan"))
        if d < worst_cvd: worst_cvd, worst_pair = d, (palette[i], palette[j])
        if d < CVD_FLOOR: fails.append((palette[i], palette[j], round(d, 1)))
        elif d < CVD_TARGET: warns.append((palette[i], palette[j], round(d, 1)))
    ok &= not fails
    msg = f"worst min(protan,deutan) dE={worst_cvd:.1f} on {worst_pair}"
    if fails: msg += f" | FAIL<{CVD_FLOOR}: {fails}"
    if warns: msg += f" | WARN {CVD_FLOOR}-{CVD_TARGET}: {warns}"
    rows.append((f"CVD separation ({pairs} pairs)", not fails, msg))
    tri = min(delta_e(palette[i], palette[j], "tritan") for i, j in pl)
    rows.append(("  tritan (reported)", True, f"worst dE={tri:.1f}"))
    wn, wnp = 1e9, None
    for i, j in pl:
        d = delta_e(palette[i], palette[j])
        if d < wn: wn, wnp = d, (palette[i], palette[j])
    nf = wn >= NORMAL_FLOOR; ok &= nf
    rows.append(("Normal-vision floor", nf, f"worst dE={wn:.1f} on {wnp} (hard gate >= {NORMAL_FLOOR})"))
    cw = [(c, round(contrast(c, surface), 2)) for c in palette if contrast(c, surface) < CONTRAST_MIN]
    rows.append(("Contrast vs surface", not cw, f"WARN <{CONTRAST_MIN}:1 (needs labels/table): {cw}" if cw else
                 f"all >= {CONTRAST_MIN}:1 vs {surface}"))
    print(f"\n=== {label or 'palette'}  mode={mode} surface={surface} ===")
    for name, good, detail in rows:
        print(f"  [{'PASS' if good else 'FAIL'}] {name:30s} {detail}")
    print(f"  --> {'OK' if ok else 'HARD FAIL'}")
    return ok

# --------------------------------------------------------------------------- #
# Figure-spec checks (greyscale separation + deuteranopia), run in addition to
# the dataviz checks above. These are the gate for the publication figures,
# whose palette is deliberately led by black and therefore fails the dataviz
# lightness-band and chroma-floor checks by design.
# --------------------------------------------------------------------------- #
GREY_GAP_MIN = 0.08       # min pairwise relative-luminance gap
DEUTAN_DE_MIN = 8.0       # min OKLab dE x100 under simulated deuteranopia


def validate_figure_spec(palette, label="", grey_gap_min=GREY_GAP_MIN,
                         deutan_min=DEUTAN_DE_MIN):
    """Greyscale separation and deuteranopia distinguishability.

    Greyscale uses WCAG relative luminance, the same quantity the spec's
    worked example cites (the full eight-colour Okabe-Ito set gaps at 0.011).
    """
    print(f"\n=== {label or 'palette'}  [figure spec] ===")
    ok = True
    lums = [(c, rel_lum(c)) for c in palette]
    worst, wp = 1e9, None
    for i in range(len(palette)):
        for j in range(i + 1, len(palette)):
            d = abs(lums[i][1] - lums[j][1])
            if d < worst:
                worst, wp = d, (palette[i], palette[j])
    g = worst >= grey_gap_min
    ok &= g
    print(f"  [{'PASS' if g else 'FAIL'}] Greyscale luminance gap       "
          f"worst = {worst:.3f} on {wp} (need >= {grey_gap_min})")
    print("          relative luminance: " +
          ", ".join(f"{c} {l:.3f}" for c, l in lums))
    worst, wp = 1e9, None
    for i in range(len(palette)):
        for j in range(i + 1, len(palette)):
            d = delta_e(palette[i], palette[j], "deutan")
            if d < worst:
                worst, wp = d, (palette[i], palette[j])
    d_ok = worst >= deutan_min
    ok &= d_ok
    print(f"  [{'PASS' if d_ok else 'FAIL'}] Deuteranopia separation       "
          f"worst dE = {worst:.1f} on {wp} (need >= {deutan_min})")
    worst = min(delta_e(palette[i], palette[j], "protan")
                for i in range(len(palette)) for j in range(i + 1, len(palette)))
    print(f"  [info] protanopia separation      worst dE = {worst:.1f}")
    print(f"  --> {'OK' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    args = sys.argv[1:]
    pal = [c.strip() for c in args[0].split(",")] if args else []
    mode = "light"; surface = None; pairs = "all"
    for i, a in enumerate(args):
        if a == "--mode": mode = args[i+1]
        if a == "--surface": surface = args[i+1]
        if a == "--pairs": pairs = args[i+1]
    if "--figure-spec" in args:
        sys.exit(0 if validate_figure_spec(pal) else 1)
    sys.exit(0 if validate(pal, mode, surface, pairs) else 1)

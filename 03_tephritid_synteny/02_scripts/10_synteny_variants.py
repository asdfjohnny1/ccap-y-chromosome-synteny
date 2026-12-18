#!/usr/bin/env python3
# Writes three recoloured and relabelled copies of a *_final.svg from
# 02_ccap_full_synteny_pipeline.slurm. All show the ceratotoxin chromosome in grey,
# the EGII-3.2.1 / Ccap_2.1 Y scaffold as an X/Y fusion (yellow), and the Deschepper_2024
# scaffolds that align to it split into Y (the Y scaffold) and X (the grey scaffold).
# The ceratotoxin markers are removed.
#   neutral:    chromosome identities replaced by numbered groups.
#   hypothesis: Proto Chr labels.
#   rallis:     Proto Chr labels, with X and Y from contigs called by the method of
#               Rallis et al. (2026): ScaffoldCc_5 is X and ScaffoldCc_7 is Y.
# Usage: python3 10_synteny_variants.py in_final.svg out_prefix [--no-legend]
#   writes out_prefix_<neutral|hypothesis|rallis>_final.svg
import argparse
import re

OLD = {"x": "#56B4E9", "chr3": "#CC79A7", "chr4": "#009E73", "chr5": "#0072B2",
       "chr6": "#D55E00", "y": "#E69F00"}
HYP2, XNEW, FUSION = "#666666", "#56B4E9", "#F0E442"
NEW_COLOUR = dict(OLD, hyp2=HYP2, xnew=XNEW, xy=FUSION)
# Deschepper_2024 sex chromosomes by class in the input: "y" is ScaffoldCc_5, "none" is ScaffoldCc_7
DESC_SEX = {"neutral": {"y": "y", "none": "xnew"}, "hypothesis": {"y": "y", "none": "xnew"},
            "rallis": {"y": "xnew", "none": "y"}}
NEUTRAL_FILL, NEUTRAL_STROKE = (200, 200, 200), (140, 140, 140)
LEGEND_ITEM_H = 26
CTX_MARKERS = {"CtxA2", "ctxA_orig", "CtxC1", "CtxC2_CtxD", "ctxC_orig"}
LABEL_TO_CLASS = {"Proto Chr 1 (X)": "x", "Proto Chr 3": "chr3", "Proto Chr 4": "chr4",
                  "Proto Chr 5": "chr5", "Proto Chr 6": "chr6", "Proto Chr Y": "y"}

def lighten(hex_colour, factor):
    h = hex_colour.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return tuple(int(c + (255 - c) * factor) for c in (r, g, b))

RIBBON_FILL_TO_CLASS = {lighten(c, 0.72): k for k, c in OLD.items()}
RIBBON_FILL_TO_CLASS[NEUTRAL_FILL] = "none"
HEX_TO_CLASS = {c: k for k, c in OLD.items()}
HEX_TO_CLASS["#CCCCCC"] = "none"

bar_re = re.compile(r'<path d="(M[^"]+)" style="fill: (#\w{6}); stroke: rgb\(\d+,\d+,\d+\); stroke-width: 1" />')
ribbon_re = re.compile(r'<path d="([^"]+)" style="fill: rgb\((\d+),(\d+),(\d+)\); fill-opacity: 0.4; '
                       r'stroke: rgb\(\d+,\d+,\d+\); stroke-opacity: 0.6; stroke-width: 1" />')

def numbers(d):
    return [float(n) for n in re.findall(r'-?\d+\.?\d*', d)]

def row_index(y, rows):
    best = min(range(len(rows)), key=lambda i: abs(y - rows[i]))
    return best if abs(y - rows[best]) <= 20 else None

def recolour(head, variant):
    desc_sex = DESC_SEX[variant]
    bars = [(m, numbers(m.group(1))) for m in bar_re.finditer(head)]
    rows = sorted({b[1][1] for b in bars})
    if len(rows) != 3:
        raise SystemExit(f"expected 3 genome rows, found {len(rows)}")
    egii_order, new_bar = [], {}
    for m, nums in bars:
        row = rows.index(nums[1])
        cls = HEX_TO_CLASS.get(m.group(2).upper(), "none")
        if row == 1 and cls not in egii_order and cls != "none":
            egii_order.append(cls)
        new_bar[m.start()] = (row, cls, nums)
    desc_none = [(s, v) for s, v in new_bar.items() if v[0] == 2 and v[1] == "none"]
    longest = max(desc_none, key=lambda sv: max(sv[1][2][0::2]) - min(sv[1][2][0::2]))[0] if desc_none else None

    def bar_sub(m):
        row, cls, _ = new_bar[m.start()]
        if cls == "x": new = "hyp2"
        elif cls == "y": new = desc_sex["y"] if row == 2 else "xy"
        elif cls == "none" and row == 2 and m.start() == longest: new = desc_sex["none"]
        else: return m.group(0)
        return m.group(0).replace(m.group(2), NEW_COLOUR[new], 1)
    head = bar_re.sub(bar_sub, head)

    def ribbon_sub(m):
        nums = numbers(m.group(1))
        hit = {row_index(y, rows) for y in nums[1::2]} - {None}
        if len(hit) != 2:
            return m.group(0)
        pair = tuple(sorted(hit))
        cls = RIBBON_FILL_TO_CLASS.get((int(m.group(2)), int(m.group(3)), int(m.group(4))))
        if cls is None: return m.group(0)
        new = None
        if pair == (1, 2):
            new = dict(desc_sex, x="hyp2").get(cls)
        elif pair == (0, 1):
            new = {"x": "hyp2", "y": "xy"}.get(cls)
        if new is None: return m.group(0)
        fill_f, stroke_f = (0.55, 0.1) if new == "hyp2" else (0.72, 0.25)
        fr, fg, fb = lighten(NEW_COLOUR[new], fill_f)
        sr, sg, sb = lighten(NEW_COLOUR[new], stroke_f)
        return (f'<path d="{m.group(1)}" style="fill: rgb({fr},{fg},{fb}); fill-opacity: 0.4; '
                f'stroke: rgb({sr},{sg},{sb}); stroke-opacity: 0.6; stroke-width: 1" />')
    return ribbon_re.sub(ribbon_sub, head), egii_order

def rebuild_legend(legend_part, egii_order, variant):
    box = re.search(r'<rect x="40" y="(\d+)" width="620" height="\d+" fill="white" stroke="#CCCCCC" stroke-width="1" rx="4"/>', legend_part)
    ly = int(box.group(1)) + 28
    title = re.search(r'font-weight="bold" fill="black">(.*?)</text>', legend_part).group(1)
    items = [(m.group(1), m.group(2), m.group(3)) for m in re.finditer(
        r'<rect x="50" y="\d+" width="16" height="12" fill="(#\w+)" stroke="#888" stroke-width="0.5"((?: stroke-dasharray="[^"]*")?)/>\s*'
        r'<text[^>]*>(.*?)</text>', legend_part, re.S)]
    proto = [i for i in items if i[2] in LABEL_TO_CLASS]
    other = [i for i in items if i[2] not in LABEL_TO_CLASS]
    if proto:
        if variant == "neutral":
            shade = {"x": HYP2, "y": FUSION}
            chrom_items = []
            for k, c in enumerate(egii_order):
                chrom_items.append((shade.get(c, OLD[c]), "", f"Group {k + 1}"))
                if c == "y":
                    chrom_items += [(OLD["y"], "", f"Group {k + 1}a"), (XNEW, "", f"Group {k + 1}b")]
        else:
            chrom_items = [(HYP2, "", "Proto Chr 2"),
                           (OLD["chr3"], "", "Proto Chr 3"), (OLD["chr4"], "", "Proto Chr 4"),
                           (OLD["chr5"], "", "Proto Chr 5"), (OLD["chr6"], "", "Proto Chr 6"),
                           (XNEW, "", "Proto Chr X"), (OLD["y"], "", "Proto Chr Y"),
                           (FUSION, "", "X/Y fused scaffold")]
        items = chrom_items + other
    if proto:
        title = "Scaffold groups" if variant == "neutral" else "Proto chromosomes"
    height = len(items) * LEGEND_ITEM_H + 40
    out = '\n\t<!-- Legend -->\n'
    out += (f'\t<rect x="40" y="{ly - 28}" width="620" height="{height}" fill="white" '
            f'stroke="#CCCCCC" stroke-width="1" rx="4"/>\n')
    out += (f'\t<text x="50" y="{ly - 10}" font-family="Arial" font-size="12" '
            f'font-weight="bold" fill="black">{title}</text>\n')
    for j, (col, dash, lbl) in enumerate(items):
        y = ly + 8 + j * LEGEND_ITEM_H
        out += f'\t<rect x="50" y="{y}" width="16" height="12" fill="{col}" stroke="#888" stroke-width="0.5"{dash}/>\n'
        out += f'\t<text x="74" y="{y + 10}" font-family="Arial" font-size="10" fill="black">{lbl}</text>\n'
    return out, len(items), len(re.findall(r'width="16" height="12"', legend_part))

tick_re = re.compile(r'<line x1="[\d.]+"[^>]*/>\s*<rect[^>]*/>\s*<text[^>]*>(.*?)</text>\n?', re.S)

def drop_ctx(ticks):
    return tick_re.sub(lambda m: "" if m.group(1) in CTX_MARKERS else m.group(0), ticks)

def make_variant(svg, variant, no_legend=False):
    head, tail = svg.split("<!-- Chromosome marker ticks -->")
    ticks, legend = tail.split("<!-- Legend -->")
    head, egii_order = recolour(head, variant)
    ticks = drop_ctx(ticks).replace(f'stroke="{OLD["x"]}"', f'stroke="{HYP2}"')
    legend_new, n_new, n_old = rebuild_legend(legend, egii_order, variant)
    if no_legend:
        legend_new, n_new = "", -(40 + 30) / LEGEND_ITEM_H - n_old
    hdr = re.search(r'<svg height="(\d+)" width="(\d+)" viewBox="(\S+) (\S+) (\S+) (\S+)"', head)
    if hdr:
        vb_h = float(hdr.group(6)) + (n_new - n_old) * LEGEND_ITEM_H
        h = int(int(hdr.group(1)) * vb_h / float(hdr.group(6)))
        head = head.replace(hdr.group(0), f'<svg height="{h}" width="{hdr.group(2)}" '
                            f'viewBox="{hdr.group(3)} {hdr.group(4)} {hdr.group(5)} {vb_h:g}"', 1)
    return head + "<!-- Chromosome marker ticks -->" + ticks + legend_new + "</svg>\n"

ap = argparse.ArgumentParser()
ap.add_argument("svg_in")
ap.add_argument("prefix")
ap.add_argument("--no-legend", action="store_true")
args = ap.parse_args()
svg = open(args.svg_in, encoding="utf-8").read()
for variant in ("neutral", "hypothesis", "rallis"):
    out = f"{args.prefix}_{variant}_final.svg"
    open(out, "w", encoding="utf-8").write(make_variant(svg, variant, args.no_legend))
    print(f"[OK] {out}")

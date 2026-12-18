#!/usr/bin/env python3
# Re-lays out the text of a *_final.svg from 02_ccap_full_synteny_pipeline.slurm
# (marker labels, genome names, legend) so the text prints at a set point
# size when the figure is placed at a given width. Ribbons and bars are kept.
# Usage: python3 09_synteny_figure_layout.py in.svg out.svg [--width-in 6.3] [--font-pt 7.5] [--marker-pt 6.5]
#        [--png out.png] [--pdf out.pdf] [--no-legend]
# PNG and PDF are rendered with the first of rsvg-convert, inkscape, cairosvg or Chrome that is found.
import argparse
import math
import os
import re
import shutil
import subprocess
import tempfile
import textwrap

TICK_H = 22
NCOL = 3

ap = argparse.ArgumentParser()
ap.add_argument("svg_in")
ap.add_argument("svg_out")
ap.add_argument("--width-in", type=float, default=6.3)
ap.add_argument("--font-pt", type=float, default=7.5)
ap.add_argument("--marker-pt", type=float, default=6.5)
ap.add_argument("--no-legend", action="store_true")
ap.add_argument("--png")
ap.add_argument("--pdf")
ap.add_argument("--dpi", type=int, default=320)
ap.add_argument("--max-level", type=int, default=6)
args = ap.parse_args()

svg = open(args.svg_in, encoding="utf-8").read()
head, tail = svg.split("<!-- Chromosome marker ticks -->")
ticks_part, _, legend_part = tail.partition("<!-- Legend -->")

hdr = re.search(r'<svg height="\d+" width="\d+" viewBox="(\S+) (\S+) (\S+) (\S+)"', head)
vb_w = float(hdr.group(3))

# Parse markers and legend
tick_re = re.compile(
    r'<line x1="([\d.]+)" y1="[-\d.]+" x2="[\d.]+" y2="([-\d.]+)" stroke="(#\w+)" '
    r'stroke-width="[\d.]+" stroke-opacity="0.95"((?: stroke-dasharray="[^"]*")?)/>\s*'
    r'<rect[^>]*/>\s*'
    r'<text[^>]*font-style="(\w+)"[^>]*>(.*?)</text>', re.S)
rows, order = {}, []

def short_label(text):
    """y_candidate_CAJHJT010000001_1_843_ -> Ycand 001.1-843"""
    m = re.fullmatch(r"y_candidate_CAJHJT0100000*(\d+)_(\d+)_(\d+)_?", text)
    return f"Ycand {int(m.group(1)):03d}.{m.group(2)}-{m.group(3)}" if m else text

chunks = re.split(r'<!-- (.+?) markers -->', ticks_part)
for genome, body in zip(chunks[1::2], chunks[2::2]):
    order.append(genome)
    rows[genome] = [dict(x=float(m.group(1)), y_bottom=float(m.group(2)), colour=m.group(3),
                         dash=m.group(4), style=m.group(5), label=short_label(m.group(6)))
                    for m in tick_re.finditer(body)]

leg_box = re.search(r'<rect x="\d+" y="(\d+)" width="\d+" height="\d+" fill="white" stroke="#CCCCCC"', legend_part)
orig_h = int(leg_box.group(1)) - 12 if leg_box else None
leg_title_m = re.search(r'font-weight="bold" fill="black">(.*?)</text>', legend_part)
leg_title = leg_title_m.group(1).replace(" — ", ", ") if leg_title_m else ""
leg_items = [(m.group(1), m.group(2), m.group(3)) for m in re.finditer(
    r'<rect x="\d+" y="\d+" width="16" height="12" fill="(#\w+)" stroke="#888" stroke-width="0.5"((?: stroke-dasharray="[^"]*")?)/>\s*'
    r'<text[^>]*>(.*?)</text>', legend_part, re.S)]

# Genome names and bar geometry
name_re = re.compile(r'<text fill="black" font-family="Arial" font-size="\d+" font-style="italic" '
                     r'stroke="black" text-anchor="middle" x="[\d.]+" y="([\d.]+)">(.*?)</text>')
names = [(float(m.group(1)), m.group(2)) for m in name_re.finditer(head)]
bar_xs = [float(re.match(r'M([\d.]+)', d).group(1)) for d, st in
          re.findall(r'<path d="([^"]+)" style="([^"]*)"', head) if "stroke: rgb(27,158,119)" in st]
bar_left = min(bar_xs) - 2
if orig_h is None:
    orig_h = int(max(y for y, _ in names) + 33)

# Sizes
width_px = args.width_in * 96
extra_left = 0.0
for _ in range(5):
    total_w = vb_w + extra_left
    unit = lambda pt: pt * 96 / 72 / (width_px / total_w)
    F = unit(args.font_pt)
    name_w = max(len(n) for _, n in names) * F * 0.6
    extra_left = max(0.0, name_w + 10 - bar_left + 6)
vb_x = -extra_left
total_w = vb_w + extra_left
FM = unit(args.marker_pt)
PAD = 0.3 * FM
LBL_H = FM + 2 * PAD
LEVEL_GAP = LBL_H + 0.25 * FM
TICK_W = 3.0

# Marker labels with stacked levels
ticks_svg = "\n\t<!-- Chromosome marker ticks -->\n"
min_y = 0.0
for genome in order:
    row_ticks = sorted(rows[genome], key=lambda t: t["x"])
    for t in row_ticks:
        t["w"] = len(t["label"]) * FM * 0.6 + PAD * 2
    last_right = []
    for t in row_ticks:
        left = t["x"] - t["w"] / 2
        lvl = 0
        while lvl < len(last_right) and left < last_right[lvl] + 0.3 * FM:
            lvl += 1
        lvl = min(lvl, args.max_level)
        if lvl == len(last_right):
            last_right.append(t["x"] + t["w"] / 2)
        else:
            last_right[lvl] = t["x"] + t["w"] / 2
        t["level"] = lvl
    ticks_svg += f"\t<!-- {genome} markers -->\n"
    for t in row_ticks:
        y_bottom = t["y_bottom"]
        y_top = (y_bottom - TICK_H) - t["level"] * LEVEL_GAP
        lbl_y = y_top - LBL_H - 2
        lbl_x = min(max(t["x"] - t["w"] / 2, vb_x + 4), vb_x + total_w - 4 - t["w"])
        min_y = min(min_y, lbl_y)
        ticks_svg += (f'\t<line x1="{t["x"]:.1f}" y1="{y_top:.1f}" x2="{t["x"]:.1f}" y2="{y_bottom:.1f}" '
                      f'stroke="{t["colour"]}" stroke-width="{TICK_W}" stroke-opacity="0.95"{t["dash"]}/>\n'
                      f'\t<rect x="{lbl_x:.1f}" y="{lbl_y:.1f}" width="{t["w"]:.1f}" height="{LBL_H:.1f}" '
                      f'fill="white" fill-opacity="0.9" rx="3" stroke="{t["colour"]}" stroke-width="0.8"{t["dash"]}/>\n'
                      f'\t<text x="{lbl_x + t["w"] / 2:.1f}" y="{lbl_y + PAD + FM * 0.8:.1f}" font-family="Arial" '
                      f'font-size="{FM:.1f}" fill="black" font-weight="bold" font-style="{t["style"]}" '
                      f'text-anchor="middle">{t["label"]}</text>\n')
vb_y = min_y - 8

# Legend
chrom_items = [i for i in leg_items if not i[2].startswith("Confidence")]
note_items = [i for i in leg_items if i[2].startswith("Confidence")]
x0 = vb_x + 12
box_w = total_w - 24
ROW_H = 1.7 * F
y = orig_h + 30
legend = "\n\t<!-- Legend -->\n"
body = f'\t<text x="{x0 + 10:.1f}" y="{y + F:.1f}" font-family="Arial" font-size="{F * 1.1:.1f}" font-weight="bold" fill="black">{leg_title}</text>\n'
cy = y + F * 1.1 + 14
col_w = (box_w - 20) / NCOL
for k, (col, dash, lbl) in enumerate(chrom_items):
    cx = x0 + 10 + (k % NCOL) * col_w
    ry = cy + (k // NCOL) * ROW_H
    body += (f'\t<rect x="{cx:.1f}" y="{ry:.1f}" width="{F * 1.4:.1f}" height="{F:.1f}" fill="{col}" '
             f'stroke="#888" stroke-width="0.8"{dash}/>\n'
             f'\t<text x="{cx + F * 1.4 + 8:.1f}" y="{ry + F * 0.85:.1f}" font-family="Arial" font-size="{F:.1f}" fill="black">{lbl}</text>\n')
cy += ((len(chrom_items) + NCOL - 1) // NCOL) * ROW_H
wrap_chars = max(20, int((box_w - 20 - F * 1.4 - 8) / (F * 0.5)))
for col, dash, lbl in note_items:
    lines = textwrap.wrap(lbl, wrap_chars)
    body += (f'\t<rect x="{x0 + 10:.1f}" y="{cy:.1f}" width="{F * 1.4:.1f}" height="{F:.1f}" fill="{col}" '
             f'stroke="#888" stroke-width="0.8"{dash}/>\n')
    for j, line in enumerate(lines):
        body += (f'\t<text x="{x0 + 10 + F * 1.4 + 8:.1f}" y="{cy + F * 0.85 + j * F * 1.2:.1f}" '
                 f'font-family="Arial" font-size="{F:.1f}" fill="black">{line}</text>\n')
    cy += max(ROW_H, len(lines) * F * 1.2 + 0.4 * F)
box_h = cy - y + 6
if args.no_legend:
    legend, box_h, y = "", 0, orig_h - 20
else:
    legend += (f'\t<rect x="{x0:.1f}" y="{y:.1f}" width="{box_w:.1f}" height="{box_h:.1f}" fill="white" '
               f'stroke="#CCCCCC" stroke-width="1" rx="4"/>\n') + body
vb_h = (y + box_h + 10) - vb_y

# Genome names, header, output
def name_svg(m):
    row_y = float(m.group(1))
    return (f'<text fill="black" font-family="Arial" font-size="{F:.1f}" font-style="italic" '
            f'font-weight="bold" text-anchor="end" x="{bar_left - 10:.1f}" y="{row_y + 7.5 + F * 0.35:.1f}">{m.group(2)}</text>')
head = name_re.sub(name_svg, head)
head = re.sub(r'<svg height="\d+" width="\d+" viewBox="[^"]*"',
              f'<svg height="{vb_h / total_w * args.width_in:.3f}in" width="{args.width_in}in" '
              f'viewBox="{vb_x:.1f} {vb_y:.1f} {total_w:.1f} {vb_h:.1f}"', head, count=1)
open(args.svg_out, "w", encoding="utf-8").write(head + ticks_svg + legend + "</svg>\n")
print(f"[OK] {args.svg_out}: {args.width_in} in wide, {vb_h / total_w * args.width_in:.2f} in tall, "
      f"text {args.font_pt} pt, markers {args.marker_pt} pt")


# Optional PNG / PDF rendering
CHROME = [shutil.which(c) for c in ("google-chrome", "chromium", "chromium-browser")] + \
         ["/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"]
CHROME = next((c for c in CHROME if c and os.path.exists(c)), None)

def render(kind, out):
    height_in = vb_h / total_w * args.width_in
    if shutil.which("rsvg-convert"):
        cmd = ["rsvg-convert", "-f", kind, "-d", str(args.dpi), "-p", str(args.dpi), "-o", out, args.svg_out]
        return subprocess.run(cmd).returncode == 0
    if shutil.which("inkscape"):
        cmd = ["inkscape", args.svg_out, f"--export-type={kind}", f"--export-dpi={args.dpi}", "-o", out]
        return subprocess.run(cmd, capture_output=True).returncode == 0
    try:
        import cairosvg
        (cairosvg.svg2png if kind == "png" else cairosvg.svg2pdf)(
            url=args.svg_out, write_to=out, dpi=args.dpi)
        return True
    except ImportError:
        pass
    if CHROME:
        svg_path = os.path.abspath(args.svg_out)
        with tempfile.TemporaryDirectory() as tmp:
            page = os.path.join(tmp, "page.html")
            open(page, "w").write(
                f'<html><head><style>@page{{size:{args.width_in}in {height_in}in;margin:0}}'
                f'body{{margin:0}}img{{width:{args.width_in}in;display:block}}</style></head>'
                f'<body><img src="file://{svg_path}"></body></html>')
            base = [CHROME, "--headless", "--disable-gpu", "--hide-scrollbars"]
            if kind == "png":
                cmd = base + [f"--force-device-scale-factor={args.dpi / 96:.3f}",
                              f"--window-size={math.ceil(args.width_in * 96) + 5},{math.ceil(height_in * 96) + 1}",
                              f"--screenshot={os.path.abspath(out)}", f"file://{page}"]
            else:
                cmd = base + ["--no-pdf-header-footer", f"--print-to-pdf={os.path.abspath(out)}", f"file://{page}"]
            return subprocess.run(cmd, capture_output=True).returncode == 0
    return False

for kind, out in (("png", args.png), ("pdf", args.pdf)):
    if out:
        print(f"[OK] {out}" if render(kind, out) else f"[WARNING] no SVG renderer found, {out} not written")

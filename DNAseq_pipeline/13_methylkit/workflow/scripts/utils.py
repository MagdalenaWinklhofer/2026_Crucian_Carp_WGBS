"""Shared helpers: GTF reader (01, 02a), file-name parsing, DMR-gene pairs (04, 05, 06, 09b, 10), DEG tables (09a, 09b),
Excel export (03a, 09a, 14a), awk scan of the per-sample CpG bedGraphs (08a) and the A4 overview pages (00)."""
import re
import subprocess
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd


def read_gtf(path, features=None, transcript_id=False):
    """GTF -> seqname, feature, start, end, strand, gene_id (+ transcript_id); `features` keeps only those types."""
    gtf = pd.read_csv(path, sep="\t", comment="#", header=None, usecols=[0, 2, 3, 4, 6, 8],
                      names=["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attr"],
                      dtype={"seqname": "category", "feature": "category", "strand": "category"})
    if features is not None:
        gtf = gtf[gtf.feature.isin(features)]
    gtf["gene_id"] = gtf.attr.str.extract(r'gene_id "([^"]+)"', expand=False)
    if transcript_id:
        gtf["transcript_id"] = gtf.attr.str.extract(r'transcript_id "([^"]+)"', expand=False)
    return gtf.drop(columns="attr")


def comp_of(name):
    """'.../AvsN_p20_q05_tiles300bp_...' -> 'AvsN'"""
    return Path(name).name.split("_")[0]


def tile_of(name):
    """'.../AvsN_p20_q05_tiles300bp_...' -> '300bp'"""
    return re.search(r"tiles(\d+bp)", str(name)).group(1)


def tile_sorted(tiles):
    return sorted(tiles, key=lambda t: int(t[:-2]))


def load_pairs(files, names):
    """Step 03a DMR-gene pair tables -> {comparison: pairs with a gene} (intergenic DMRs dropped)."""
    out = {}
    for f, n in zip(files, names):
        t = pd.read_csv(f, sep="\t")
        out[comp_of(n)] = t[t.gene_id.notna() & (t.gene_id != "")].copy()
    return out


def load_degs(cfg):
    """config 'deg' -> {comparison: DESeq2 table (NA rows dropped) with is_DEG and regulation (up / down)}."""
    out = {}
    for comp, fname in cfg["files"].items():
        d = pd.read_csv(Path(cfg["dir"]) / fname, index_col=0).dropna(subset=["padj", "log2FoldChange"])
        d.index.name = "gene_id"
        d["is_DEG"] = (d.padj <= cfg["padj_threshold"]) & (d.log2FoldChange.abs() >= np.log2(cfg["fold_threshold"]))
        d["regulation"] = np.where(d.log2FoldChange > 0, "up", "down")
        out[comp] = d
    return out


def write_xlsx(path, sheets, freeze="A2", max_width=60):
    """{sheet name: DataFrame} -> Excel with frozen header, filters and column widths fitted to the content."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)
        for ws in xw.book.worksheets:
            ws.freeze_panes = freeze
            ws.auto_filter.ref = ws.dimensions
            for col in ws.columns:
                w = max(len(str(c.value)) if c.value is not None else 0 for c in col[:300])
                ws.column_dimensions[col[0].column_letter].width = min(max(9, w + 2), max_width)


def scan_bedgraphs(bg_dir, awk_args, columns, threads):
    """Run awk on every per-sample <sample>_mergedCpG.bedGraph (MethylDackel mergeContext, step 08a of the cluster
    pipeline; in parallel) -> (one table with a sample column (24R2 -> R2), number of files). The ~12 GB of
    bedGraphs are only read here, in a separate rule (08a)."""
    def run(path):
        out = subprocess.run(["awk", *awk_args, str(path)], capture_output=True, text=True, check=True).stdout
        sample = path.name.removesuffix("_mergedCpG.bedGraph")
        rows = [line.split("\t") for line in out.splitlines() if line]
        return pd.DataFrame(rows, columns=columns).assign(sample=sample.replace("24R", "R"))

    files = sorted(Path(bg_dir).glob("*_mergedCpG.bedGraph"))
    with ThreadPoolExecutor(max_workers=threads) as ex:
        return pd.concat(list(ex.map(run, files)), ignore_index=True), len(files)


# ---------------------------------------------------------------- overview pages (00)
SVG, XLINK = "http://www.w3.org/2000/svg", "http://www.w3.org/1999/xlink"
PT_PER_CM = 72 / 2.54
PAGE_W_CM, PAGE_H_CM = 21.0 - 2 * 2.5, 29.7 - 2 * 2.5   # A4 minus 2.5 cm margin on every side
GAP_CM, LABEL_CM, LABEL_PT = 0.15, 0.4, 10               # space between panels, room for the letter, letter size
CORNER_PT = 5                                            # corner radius of the tinted panel backgrounds


def _pt(value):
    """'113.4pt' / '4cm' / '40mm' / '113.4' -> points"""
    num, unit = re.fullmatch(r"([\d.]+)\s*(pt|cm|mm|px|in)?", value.strip()).groups()
    return float(num) * {"pt": 1, None: 1, "px": 0.75, "cm": PT_PER_CM, "mm": PT_PER_CM / 10, "in": 72}[unit]


def _load_panel(path, prefix):
    """Parse a panel SVG and prefix all its ids, so that clip paths of different panels cannot clash."""
    root = ET.parse(path).getroot()
    for el in root.iter():
        if "id" in el.attrib:
            el.set("id", prefix + el.get("id"))
        for attr, val in list(el.attrib.items()):
            if "url(#" in val:
                el.set(attr, val.replace("url(#", f"url(#{prefix}"))
            elif attr in (f"{{{XLINK}}}href", "href") and val.startswith("#"):
                el.set(attr, "#" + prefix + val[1:])
        if el.tag == f"{{{SVG}}}style" and el.text:   # ids referenced inside CSS
            el.text = el.text.replace("url(#", f"url(#{prefix}")
    return root, _pt(root.get("width")), _pt(root.get("height"))


def _clear_background(root, prefix, colour="none"):
    """Set the figure background of a matplotlib SVG (patch_1, white by default) to colour ("none" = transparent)."""
    for g in root.iter(f"{{{SVG}}}g"):
        if g.get("id") == f"{prefix}patch_1":
            for path in g.iter(f"{{{SVG}}}path"):
                path.set("style", re.sub(r"fill:\s*#[0-9a-fA-F]+", f"fill: {colour}", path.get("style", "")))
            return


def overview_page(panels, layout, out, backgrounds=None):
    """Place panel SVGs ({name: path}) at their original size, as vector graphics, at the top of one A4 page.
    layout = rows from top to bottom, each a list of (letter, panel name) from left to right, optionally followed by
    the letter of a panel in an earlier row (start at that panel's x position) and / or a dict of options:
    {"valign": "center"} centres a lower panel vertically in its row (default: top).
    backgrounds = {panel name: colour} for the figure background of that panel (others stay white)."""
    ET.register_namespace("", SVG)
    ET.register_namespace("xlink", XLINK)
    page_w, page_h = PAGE_W_CM * PT_PER_CM, PAGE_H_CM * PT_PER_CM
    page = ET.Element(f"{{{SVG}}}svg", {"width": f"{PAGE_W_CM}cm", "height": f"{PAGE_H_CM}cm",
                                        "viewBox": f"0 0 {page_w:.3f} {page_h:.3f}", "version": "1.1"})
    ET.SubElement(page, f"{{{SVG}}}rect", {"width": "100%", "height": "100%", "fill": "white"})
    gap, label_h = GAP_CM * PT_PER_CM, LABEL_CM * PT_PER_CM
    y, x_of = 0.0, {}
    for row in layout:
        x, placed = 0.0, []   # first pass: load and position the panels of the row
        for letter, name, *extra in row:
            align = [e for e in extra if isinstance(e, str)]
            opts = next((e for e in extra if isinstance(e, dict)), {})
            if align:
                x = max(x, x_of[align[0]])
            x_of[letter] = x
            root, w, h = _load_panel(panels[name], prefix=f"{letter}_")
            if x + w > page_w + 0.5:
                print(f"warning: panel {letter} ends {(x + w - page_w) / PT_PER_CM:.2f} cm beyond the page width")
            placed.append((letter, name, root, x, w, h, opts))
            x += w + gap
        box_h = max(p[5] for p in placed)   # tinted boxes of one row share the height of the tallest panel
        for letter, name, root, x, w, h, opts in placed:
            dy = (box_h - h) / 2 if opts.get("valign") == "center" else 0.0
            if backgrounds and name in backgrounds:   # rounded tinted box behind a transparent panel background
                _clear_background(root, f"{letter}_")
                ET.SubElement(page, f"{{{SVG}}}rect", {
                    "x": f"{x:.3f}", "y": f"{y + label_h:.3f}", "width": f"{w:.3f}", "height": f"{box_h:.3f}",
                    "rx": f"{CORNER_PT}", "ry": f"{CORNER_PT}", "fill": backgrounds[name]})
            ET.SubElement(page, f"{{{SVG}}}text", {   # page units are pt -> font size without unit
                "x": f"{x:.3f}", "y": f"{y + LABEL_PT:.3f}", "font-size": f"{LABEL_PT}", "font-weight": "bold",
                "font-family": "Calibri, DejaVu Sans, sans-serif"}).text = letter
            root.attrib.update({"x": f"{x:.3f}", "y": f"{y + label_h + dy:.3f}", "width": f"{w:.3f}",
                                "height": f"{h:.3f}"})
            root.attrib.pop("version", None)
            page.append(root)
        y += label_h + box_h + gap
    if y > page_h:
        print(f"warning: panels end {(y - page_h) / PT_PER_CM:.2f} cm below the page")
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    ET.ElementTree(page).write(out, encoding="utf-8", xml_declaration=True)
    print(f"{out}: panels use {y / PT_PER_CM:.1f} of {PAGE_H_CM} cm page height")


def svg_to_png(svg, png, dpi, font_dirs):
    """Render an SVG (overview page) to PNG with cairosvg. Calibri is a Windows font that fontconfig does not
    know under WSL, so a temporary fontconfig file adds the font folders first (otherwise a fallback font is used)."""
    import os
    import tempfile

    tmp = Path(tempfile.mkdtemp())
    dirs = "".join(f"<dir>{d}</dir>" for d in font_dirs if Path(d).is_dir())
    (tmp / "fonts.conf").write_text('<?xml version="1.0"?><!DOCTYPE fontconfig SYSTEM "fonts.dtd"><fontconfig>'
                                    '<include ignore_missing="yes">/etc/fonts/fonts.conf</include>'
                                    f'{dirs}<cachedir>{tmp}/cache</cachedir></fontconfig>')
    os.environ["FONTCONFIG_FILE"] = str(tmp / "fonts.conf")
    import cairosvg

    cairosvg.svg2png(url=str(svg), write_to=str(png), dpi=dpi, background_color="white")

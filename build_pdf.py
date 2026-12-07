"""Typeset the local KLKB1 manuscript with headless Chrome, then render every page for inspection."""

import base64
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import markdown
import pymupdf

ROOT = Path(__file__).resolve().parent
STEM = "KLKB1_Translational_Pharmacology_Preprint"
CSS = """
@page {
  size: letter; margin: 0.60in 0.72in 0.63in;
  @bottom-left { content: "BAILEY   /   KLKB1 TRANSLATIONAL PHARMACOLOGY"; font: 7pt Arial; color: #586c73; }
  @bottom-right { content: counter(page); font: 8pt Arial; color: #586c73; }
}
* {box-sizing: border-box}
html {font: 10.4pt/1.39 Georgia, serif; color: #172c35}
body {margin: 0}
h1,h2,h3,.byline,.meta,th {font-family: Arial, sans-serif}
h1 {font-size: 22.5pt; line-height: 1.10; letter-spacing: -.6pt; color:#103a42; margin: 5pt 0 10pt}
h2 {font-size: 15.5pt; line-height:1.16; margin: 0 0 8pt; color: #154950}
h2,h3 {break-after: avoid}
h3 {font-size: 11.2pt; margin:12pt 0 3pt; color:#19565b}
p {margin:5pt 0 7pt; orphans: 2; widows: 2}
.byline {font-size: 11.4pt; font-weight: bold; margin:0}
.meta {font-size: 8.8pt; line-height:1.45; color:#52656e; margin:3pt 0 12pt}
a {color:#105c67; text-decoration:none; hyphens: none}
.ref-id {white-space: nowrap}
table {border-collapse:collapse; width:100%; margin:7pt 0; font: 8.6pt/1.28 Arial,sans-serif; break-inside:avoid}
thead {display:table-header-group}
th {text-align:left; color:#164c52; background:#e6efed; border-bottom:1px solid #70a098}
td, th {padding:3.5pt 4.5pt; vertical-align:top}
td {border-bottom:.5pt solid #dae2e4}
figure {margin:8pt 0 7pt; break-inside:avoid}
figure img {display:block;width:100%;height:auto}
figure.chemistry img {width:92%;margin:0 auto}
figcaption {font:9pt/1.32 Arial,sans-serif; color:#425b64; margin:4pt 0}
.pagebreak {break-before:page;height:0}
code {font-size:8pt;hyphens: none}
.nowrap,sup,sub {white-space: nowrap}
ol {padding-left: 18pt; margin:6pt 0}
li {margin:0 0 5pt}
.references {font-size:9.5pt}
"""


def embed(m):
    name = m[1]
    path = (ROOT / name).resolve()
    if ROOT not in path.parents or not path.is_file():
        raise ValueError(name)
    encoded = base64.b64encode(path.read_bytes()).decode()
    return f'src="data:image/png;base64,{encoded}"'


def main():
    md = (ROOT / (STEM + ".md")).read_text()
    rendered = markdown.markdown(md, extensions=["tables", "fenced_code", "sane_lists"])
    rendered = re.sub(r'src="(figures/[^"]+)"', embed, rendered)
    bits = re.split(r"(<[^>]*>)", rendered)
    for i in range(0, len(bits), 2):
        s = bits[i]
        s = s.replace("log₂", "log<sub>2</sub>").replace("IC₅₀", "IC<sub>50</sub>")
        s = re.sub(r"(\S+)\s+(\[\d+(?:[–,-]\d+)*\][.,;:]?)", r'\1&nbsp;<span class="nowrap">\2</span>', s)
        s = re.sub(
            r"(?<![\w.])(?:(?:95% CI )?[−-]?\d+(?:\.\d+)?(?:\s*[–]\s*| to )[−-]?\d+(?:\.\d+)?(?:\s*(?:Å²?|%|g/dL|pp))?|[−-]?\d+(?:\.\d+)?\s*(?:Å²?|g/dL|percentage points|log<sub>2</sub>\s+units)|\d+(?:\.\d+)?\s*×\s*10[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+|KLKB1-OPT-\d+(?:–\d+)?|(?:hsa-)?miR-[A-Za-z0-9-]+|(?:PMID|DOI|PDB)\s+[A-Za-z0-9._/()-]+|\b[pq]\s*(?:&lt;|&gt;|[=<>])\s*[0-9.]+|\b\d+\s+(?:weeks|years|days|months)\b|\d{1,2}\s+(?:January|February|March|April|May|June|July|August|September|October|November|December)(?:\s+\d{4})?|(?:January|February|March|April|May|June|July|August|September|October|November|December|Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)\s+\d{4})",
            r'<span class="nowrap">\g<0></span>',
            s,
        )
        bits[i] = s
    doc = (
        '<!doctype html><html><head><meta charset="utf-8"><meta name="author" content="Jacob M. Bailey"><title>Kallikrein and bradykinin B2 blockade in hereditary angioedema: exosome miRNA, safety reporting and ligand burial</title><style>'
        + CSS
        + "</style></head><body>"
        + "".join(bits)
        + "</body></html>"
    )
    chrome = (
        os.environ.get("CHROME_BIN")
        or shutil.which("google-chrome")
        or shutil.which("chromium")
        or "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    )
    dest = ROOT / (STEM + ".pdf")
    with tempfile.TemporaryDirectory(dir="/tmp", prefix="klkb1-print-") as tmp:
        page = Path(tmp) / "preprint.html"
        page.write_text(doc)
        pdf = Path(tmp) / "preprint.pdf"
        subprocess.run(
            [
                chrome,
                "--headless",
                "--disable-gpu",
                "--no-pdf-header-footer",
                "--disable-extensions",
                "--user-data-dir=" + tmp + "/profile",
                "--print-to-pdf=" + str(pdf),
                page.as_uri(),
            ],
            check=True,
            capture_output=True,
            timeout=90,
        )
        if not pdf.exists():
            raise RuntimeError("Chrome did not produce a PDF")
        shutil.copyfile(pdf, dest)
    audit = ROOT / ".cache" / "rendered"
    audit.mkdir(parents=True, exist_ok=True)
    for old in audit.glob("page-*.png"):
        old.unlink()
    with pymupdf.open(dest) as pdf:
        meta = dict(pdf.metadata)
        meta["author"] = "Jacob M. Bailey"
        meta["title"] = "Kallikrein and bradykinin B2 blockade in hereditary angioedema: exosome miRNA, safety reporting and ligand burial"
        pdf.set_metadata(meta)
        pdf.saveIncr()
        for i, page in enumerate(pdf, 1):
            txt = page.get_text().strip()
            if len(txt) < 60:
                raise ValueError(f"Empty page {i}")
            if "class=" in txt or "<span" in txt:
                raise ValueError(f"Raw HTML leaked onto page {i}")
            page.get_pixmap(dpi=150, alpha=False).save(audit / f"page-{i:02}.png")
        print(f"{len(pdf)} PDF pages rendered at 150 dpi.")


if __name__ == "__main__":
    main()

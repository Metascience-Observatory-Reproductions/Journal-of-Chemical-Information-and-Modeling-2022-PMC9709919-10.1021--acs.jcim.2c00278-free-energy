"""Transcribe Tables S4-S30 of the Supporting Information (ci2c00278_si_002.pdf) into CSV.

Reads sources/ci2c00278_si_002.pdf (the journal's Supporting Information file; not committed)
with PyMuPDF and writes
  moe_mt_tables_S4_S12.csv   Tables S4-S12 (MOE-MT-amber / MOE-MT-garf), every row
  md_tables_S13_S30.csv      Tables S13-S30 (cMD-MT and CHMC-cMD-MT), every row; used by checks.py

Cells are kept exactly as printed (text). Each data row is one line of the page holding at least
three numbers; the numbers are assigned to the eight columns by their horizontal position, so a
blank cell stays blank. Ligand names that wrap over several lines (or onto the next page) are
joined. The CSVs are committed; this script documents how they were made.
"""
import csv
import re

import fitz  # PyMuPDF
import numpy as np

PDF = "sources/ci2c00278_si_002.pdf"
NUM = re.compile(r"^-?\d+(\.\d+)?$")
CAPTION = re.compile(r"Table (S\d+)\. Free energy estimation results for the (\S+)")


def read_rows(first_page, last_page):
    doc = fitz.open(PDF)
    out, table, target = [], None, None
    for pno in range(first_page, last_page + 1):
        page = doc[pno - 1]
        caps = []
        for b in page.get_text("blocks"):
            text = b[4].replace("\n", " ").replace("- ", "-")
            m = CAPTION.search(text)
            if m:
                caps.append((b[1], m.group(1), m.group(2)))
        words = [w for w in page.get_text("words") if w[1] < 750]      # drop the page number
        words.sort(key=lambda w: (round(w[1]), w[0]))
        lines = []
        for w in words:
            yc = (w[1] + w[3]) / 2
            if lines and abs(lines[-1][0] - yc) < 2.5:
                lines[-1][1].append(w)
            else:
                lines.append([yc, [w]])
        data, names = [], []
        for yc, ws in lines:
            nums = [w for w in ws if NUM.match(w[4]) and w[0] > 116]
            if len(nums) >= 3 and any("." in w[4] for w in nums):
                data.append((yc, ws))
            else:
                names += [(yc, w) for w in ws if w[0] < 128]
        full = [sorted([w for w in ws if w[0] > 124], key=lambda w: w[0]) for yc, ws in data]
        full = [ws for ws in full if len(ws) == 7]
        if not full:                                                    # no table of this layout on the page
            if caps:
                table, target = caps[-1][1:]
            continue
        centres = np.array([[(w[0] + w[2]) / 2 for w in ws] for ws in full]).mean(0)
        rows = []
        for yc, ws in data:
            cells, lig = [""] * 7, []
            for w in sorted(ws, key=lambda w: w[0]):
                if w[0] < 124:
                    lig.append((yc, w[4]))
                    continue
                cells[int(np.argmin(abs(centres - (w[0] + w[2]) / 2)))] = w[4]
            rows.append({"page": pno, "y": yc, "cells": cells, "name": lig})
        if rows:
            top = min(r["y"] for r in rows)
            first_name_y = min((n[0] for n in names), default=1e9)
            prev = [r for r in out if r["page"] == pno - 1]
            for yc, w in names:
                # the first line of a page, above the first row: the end of a name wrapped from the previous page
                if yc < top - 4 and yc == first_name_y and prev and re.match(r"^\d", w[4]):
                    prev[-1]["ligand"] += w[4]
                    continue
                j = min(range(len(rows)), key=lambda j: abs(rows[j]["y"] - yc))
                if abs(rows[j]["y"] - yc) < 20:
                    rows[j]["name"].append((yc, w[4]))
        for r in rows:
            r["ligand"] = "".join(t for _, t in sorted(r["name"]))
            before = [c for c in caps if c[0] < r["y"]]
            if before:
                table, target = before[-1][1:]
            r["table"], r["target"] = table, target
            out.append(r)
        if caps:
            table, target = caps[-1][1:]
    return out


def write(path, rows, tables, header):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in rows:
            if r["table"] in tables:
                lead = [r["table"], r["target"], r["page"]]
                if header[3] == "Protocol":
                    lead.append("cMD-MT" if int(r["table"][1:]) <= 21 else "CHMC-cMD-MT")   # Tables S13-S21, S22-S30
                w.writerow(lead + [r["ligand"]] + r["cells"])


rows = read_rows(23, 58)
write("moe_mt_tables_S4_S12.csv", rows, {f"S{k}" for k in range(4, 13)},
      ["Table", "Target", "SI page", "Ligand", "Exp. ΔG", "MOE-MT-amber", "MOE-MT-garf",
       "Standard Deviation (MOE-MT-amber)", "Standard Deviation (MOE-MT-garf)",
       "MOE-MT-amber_rescaled", "MOE-MT-garf_rescaled"])
write("md_tables_S13_S30.csv", rows, {f"S{k}" for k in range(13, 31)},
      ["Table", "Target", "SI page", "Protocol", "Ligand", "Exp. ΔG", "amber", "garf",
       "Standard Deviation (amber)", "Standard Deviation (garf)", "amber_rescaled", "garf_rescaled"])
print("wrote moe_mt_tables_S4_S12.csv and md_tables_S13_S30.csv")

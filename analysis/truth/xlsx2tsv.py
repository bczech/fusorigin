"""Minimal stdlib xlsx reader: dump every sheet of an xlsx to <outdir>/<sheet>.tsv.
Usage: python3 -I xlsx2tsv.py file.xlsx outdir"""
import os
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
      "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
MAX_BYTES = 500 * 1024 * 1024


def read(z, name):
    info = z.getinfo(name)
    if info.file_size > MAX_BYTES:
        sys.exit(f"member too large: {name}")
    return z.read(name)


def col_index(ref):
    letters = re.match(r"[A-Z]+", ref).group(0)
    n = 0
    for ch in letters:
        n = n * 26 + ord(ch) - 64
    return n - 1


def main(path, outdir):
    os.makedirs(outdir, exist_ok=True)
    with zipfile.ZipFile(path) as z:
        names = set(z.namelist())
        shared = []
        if "xl/sharedStrings.xml" in names:
            root = ET.fromstring(read(z, "xl/sharedStrings.xml"))
            for si in root.findall("m:si", NS):
                shared.append("".join(t.text or "" for t in si.iter(f"{{{NS['m']}}}t")))
        wb = ET.fromstring(read(z, "xl/workbook.xml"))
        rels = ET.fromstring(read(z, "xl/_rels/workbook.xml.rels"))
        rid2target = {r.get("Id"): r.get("Target") for r in rels}
        for sh in wb.find("m:sheets", NS):
            sname = sh.get("name")
            target = rid2target[sh.get(f"{{{NS['r']}}}id")].lstrip("/")
            if not target.startswith("xl/"):
                target = "xl/" + target
            root = ET.fromstring(read(z, target))
            rows = []
            for row in root.iter(f"{{{NS['m']}}}row"):
                vals = {}
                for c in row.findall("m:c", NS):
                    t = c.get("t")
                    v = c.find("m:v", NS)
                    if t == "s" and v is not None:
                        val = shared[int(v.text)]
                    elif t == "inlineStr":
                        val = "".join(x.text or "" for x in c.iter(f"{{{NS['m']}}}t"))
                    else:
                        val = v.text if v is not None else ""
                    vals[col_index(c.get("r"))] = val
                if vals:
                    rows.append([vals.get(i, "") for i in range(max(vals) + 1)])
            safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", sname)
            with open(os.path.join(outdir, safe + ".tsv"), "w") as fh:
                for r in rows:
                    fh.write("\t".join(x.replace("\t", " ").replace("\n", " ") for x in r) + "\n")
            print(f"{sname}\t{len(rows)} rows")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

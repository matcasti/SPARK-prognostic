# UVA Holter `Info` table -> CSV, the first part of preparation step P1 (pipeline.R), before tools/data/prepare.R reads the CSV. Reads
# data-raw/uvaholter/UVA_Holter_Info.xlsx with the standard library only (an .xlsx is a zip of XML; nothing is executed), writes the same table as CSV next to it,
# and prints AGGREGATES only: columns, types, missingness, ranges, counts.
# Run:  python -I tools/data/uva_info.py
import zipfile, re, csv, sys, collections, statistics
import xml.etree.ElementTree as ET
SRC = "data-raw/uvaholter/UVA_Holter_Info.xlsx"; DST = "data-raw/uvaholter/UVA_Holter_Info.csv"
ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
z = zipfile.ZipFile(SRC)
shared = []
if "xl/sharedStrings.xml" in z.namelist():
    for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", ns): shared.append("".join(t.text or "" for t in si.iter("{%s}t" % ns["m"])))
sheet = sorted(n for n in z.namelist() if n.startswith("xl/worksheets/sheet"))[0]
col = lambda ref: sum((ord(c) - 64) * 26 ** i for i, c in enumerate(reversed(re.match(r"[A-Z]+", ref).group())))
rows = []
for r in ET.fromstring(z.read(sheet)).find("m:sheetData", ns).findall("m:row", ns):
    d = {}
    for c in r.findall("m:c", ns):
        v = c.find("m:v", ns); t = c.get("t")
        if v is None: is_ = c.find("m:is", ns); val = "".join(x.text or "" for x in is_.iter("{%s}t" % ns["m"])) if is_ is not None else ""
        else: val = shared[int(v.text)] if t == "s" else v.text
        d[col(c.get("r"))] = val
    rows.append(d)
width = max(max(d) for d in rows if d); table = [[d.get(i, "") for i in range(1, width + 1)] for d in rows]
header, body = table[0], table[1:]
with open(DST, "w", newline="") as f: csv.writer(f).writerows(table)
print(f"rows (recordings): {len(body)}; columns: {len(header)}")
for j, name in enumerate(header):
    vals = [r[j] for r in body]; filled = [v for v in vals if v != ""]
    num = []
    for v in filled:
        try: num.append(float(v))
        except ValueError: pass
    kind = "numeric" if filled and len(num) == len(filled) else "text"
    line = f"- {name!r}: {kind}, missing {len(vals) - len(filled)} ({100 * (len(vals) - len(filled)) / len(vals):.1f}%), distinct {len(set(filled))}"
    if kind == "numeric" and num: q = statistics.quantiles(num, n=4); line += f", min {min(num):g}, Q1 {q[0]:g}, median {q[1]:g}, Q3 {q[2]:g}, max {max(num):g}"
    elif filled and len(set(filled)) <= 8: line += ", values " + str(dict(collections.Counter(filled)))
    print(line)

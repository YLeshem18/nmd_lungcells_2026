"""Minimal stdlib xlsx reader: no openpyxl/pandas required."""
import zipfile, re, sys
from xml.etree import ElementTree as ET

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
RNS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def _shared(z):
    try:
        root = ET.fromstring(z.read("xl/sharedStrings.xml"))
    except KeyError:
        return []
    out = []
    for si in root.findall(f"{NS}si"):
        out.append("".join(t.text or "" for t in si.iter(f"{NS}t")))
    return out


def sheets(path):
    z = zipfile.ZipFile(path)
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    rmap = {r.get("Id"): r.get("Target") for r in rels}
    out = []
    for sh in wb.iter(f"{NS}sheet"):
        tgt = rmap.get(sh.get(f"{RNS}id"), "")
        if tgt.startswith("/xl/"):
            tgt = tgt[1:]
        elif not tgt.startswith("xl/"):
            tgt = "xl/" + tgt
        out.append((sh.get("name"), tgt))
    return out


def rows(path, sheet_name=None, max_rows=None):
    z = zipfile.ZipFile(path)
    ss = _shared(z)
    sh = sheets(path)
    tgt = sh[0][1]
    if sheet_name:
        for n, t in sh:
            if n == sheet_name:
                tgt = t
                break
        else:
            raise KeyError(f"no sheet {sheet_name!r}; have {[n for n,_ in sh]}")
    out = []
    for _, el in ET.iterparse(z.open(tgt), events=("end",)):
        if el.tag != f"{NS}row":
            continue
        cells = {}
        for c in el.findall(f"{NS}c"):
            ref = c.get("r") or ""
            col = re.match(r"[A-Z]+", ref)
            col = col.group(0) if col else ""
            t = c.get("t")
            if t == "inlineStr":
                v = "".join(x.text or "" for x in c.iter(f"{NS}t"))
            else:
                vn = c.find(f"{NS}v")
                v = vn.text if vn is not None else None
                if t == "s" and v is not None:
                    v = ss[int(v)]
            cells[col] = v
        if cells:
            width = max(_ci(k) for k in cells) + 1
            out.append([cells.get(_cn(i)) for i in range(width)])
        el.clear()
        if max_rows and len(out) >= max_rows:
            break
    return out


def _ci(name):
    n = 0
    for ch in name:
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def _cn(i):
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


if __name__ == "__main__":
    p = sys.argv[1]
    for n, t in sheets(p):
        print(f"SHEET {n!r} -> {t}")

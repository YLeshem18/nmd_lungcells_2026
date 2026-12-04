# -*- coding: utf-8 -*-
"""Extract paragraph text from a .docx, keeping tracked-change state visible.

w:ins  = inserted (revision)      -> shown inline
w:del  = deleted (revision)       -> shown as [[DEL: ...]]
Everything else is plain body text.
"""
import sys, zipfile, re
from xml.etree import ElementTree as ET

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

def paras(path):
    with zipfile.ZipFile(path) as z:
        xml = z.read("word/document.xml")
    root = ET.fromstring(xml)
    out = []
    for p in root.iter(W + "p"):
        buf = []
        for node in p.iter():
            tag = node.tag
            if tag == W + "t":
                buf.append(node.text or "")
            elif tag == W + "delText":
                buf.append("[[DEL:" + (node.text or "") + "]]")
            elif tag == W + "tab":
                buf.append("\t")
            elif tag == W + "br":
                buf.append(" ")
        t = "".join(buf).strip()
        if t:
            out.append(t)
    return out

if __name__ == "__main__":
    path = sys.argv[1]
    pat = re.compile(sys.argv[2], re.I) if len(sys.argv) > 2 else None
    ps = paras(path)
    print(f"# {len(ps)} non-empty paragraphs\n")
    for i, t in enumerate(ps, 1):
        if pat is None or pat.search(t):
            print(f"--- para {i} ---")
            print(t)
            print()

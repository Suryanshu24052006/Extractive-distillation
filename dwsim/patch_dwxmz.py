"""Make the NRTL parameters PERSIST in a saved DWSIM 10.2 .dwxmz file (pure Python; no DWSIM needed).

Root cause (DWSIM source, DWSIM.Thermodynamics/PropertyPackages/PropertyPackage.vb, SaveData/LoadData): the NRTL
interaction parameters are written to and read from <InteractionParameters_NRTL> only inside
`Select Case Me.ComponentName ... Case "NRTL"`. A property package created through the automation API has an EMPTY
ComponentName, so SaveData never wrote the parameters and, on reopening, DWSIM started from its own databank
(databank EtOH/EG set, no water/EG pair -> estimated). This script sets ComponentName = "NRTL" and writes the
<InteractionParameters_PR/> (empty; read first by LoadData) and <InteractionParameters_NRTL> blocks with the target
pairs, in exactly the attribute format LoadData parses. Everything else in the file is left byte-identical.

Usage:  python patch_dwxmz.py IN.dwxmz OUT.dwxmz [--design design_for_dwsim.json]
"""
import argparse
import json
import os
import re
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nrtl_params as NP  # noqa: E402


def nrtl_block(pairs):
    lines = ["<InteractionParameters_PR />", "<InteractionParameters_NRTL>"]
    for key, (a12, a21, al) in pairs.items():
        c1, c2 = key.split("/")
        lines.append(f'<InteractionParameter Compound1="{c1}" Compound2="{c2}" ID1="{c1}" ID2="{c2}" A12="{a12!r}" '
                     f'A21="{a21!r}" B12="0" B21="0" C12="0" C21="0" alpha12="{al!r}" />')
    lines.append("</InteractionParameters_NRTL>")
    return "\n      ".join(lines)


def patch_xml(xml, pairs):
    i = xml.index("<PropertyPackages>")
    a = xml.index("<PropertyPackage>", i)
    b = xml.index("</PropertyPackage>", a)
    blk = xml[a:b]
    if "NRTLPropertyPackage" not in blk:
        raise SystemExit("first property package is not NRTL")
    blk = re.sub(r"<ComponentName\s*/>|<ComponentName>.*?</ComponentName>", "<ComponentName>NRTL</ComponentName>", blk, count=1)
    blk = re.sub(r"\s*<InteractionParameters_PR\s*/>|\s*<InteractionParameters_PR>.*?</InteractionParameters_PR>", "", blk, flags=re.S)
    blk = re.sub(r"\s*<InteractionParameters_NRTL>.*?</InteractionParameters_NRTL>|\s*<InteractionParameters_NRTL\s*/>", "", blk, flags=re.S)
    blk = blk.rstrip() + "\n      " + nrtl_block(pairs) + "\n    "
    return xml[:a] + blk + xml[b:]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("src"); ap.add_argument("dst")
    ap.add_argument("--design", default=os.path.join(HERE, "design_for_dwsim.json"))
    a = ap.parse_args()
    pairs = NP.target_pairs(json.load(open(a.design))["nrtl_pairs"])
    with zipfile.ZipFile(a.src) as z:
        names = z.namelist()
        data = {n: z.read(n) for n in names}
        infos = {n: z.getinfo(n) for n in names}
    xmls = [n for n in names if n.lower().endswith(".xml")]
    if len(xmls) != 1:
        raise SystemExit(f"expected one XML in {a.src}, found {xmls}")
    raw = data[xmls[0]]
    bom = raw.startswith(b"\xef\xbb\xbf")
    xml = raw.decode("utf-8-sig")
    new = patch_xml(xml, pairs)
    data[xmls[0]] = (b"\xef\xbb\xbf" if bom else b"") + new.encode("utf-8")
    with zipfile.ZipFile(a.dst, "w", zipfile.ZIP_DEFLATED) as z:
        for n in names:
            zi = zipfile.ZipInfo(n, date_time=infos[n].date_time); zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, data[n])
    print(f"patched {a.src} -> {a.dst}: ComponentName=NRTL, {len(pairs)} NRTL pairs written")


if __name__ == "__main__":
    main()

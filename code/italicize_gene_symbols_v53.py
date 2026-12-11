from __future__ import annotations

import re
from pathlib import Path


GENES = {
    "ACTA2",
    "AQP2",
    "CCL2",
    "CD14",
    "CD3D",
    "CD3E",
    "CD68",
    "CDH5",
    "COL1A1",
    "COL3A1",
    "CUBN",
    "DCN",
    "EDN1",
    "EDNRA",
    "EGF",
    "EGFL7",
    "EMCN",
    "FGFR3",
    "FGF1",
    "FLT1",
    "GNLY",
    "GPX3",
    "ICAM1",
    "IL6",
    "ITGA8",
    "JCHAIN",
    "KDR",
    "KLRD1",
    "KRT7",
    "LRP2",
    "LUM",
    "LYZ",
    "MS4A1",
    "NKG7",
    "NOS3",
    "NPHS1",
    "NPHS2",
    "PDGFRA",
    "PDGFRB",
    "PECAM1",
    "PLA2R1",
    "PLXNA2",
    "PODXL",
    "PTPRC",
    "SCNN1G",
    "SEMA6A",
    "SERPINE1",
    "SLC12A1",
    "SLC12A3",
    "SLC34A1",
    "SYNPO",
    "TAGLN",
    "TGFB1",
    "TGFBR1",
    "UMOD",
    "VCAM1",
    "VEGFA",
    "VWF",
    "WT1",
}

PROTEIN_CONTEXTS = {
    "*KDR* (VEGFR2)": "KDR (VEGFR2)",
    "*KDR* kinase-domain": "KDR kinase-domain",
    "*KDR* structure": "KDR structure",
    "*KDR* docking": "KDR docking",
    "*KDR* ATP-site": "KDR ATP-site",
    "*KDR* pocket": "KDR pocket",
    "*KDR* engagement": "KDR engagement",
    "*KDR* CRISPRi": "KDR CRISPRi",
    "phosphorylated *KDR*": "phosphorylated KDR",
    "known *KDR* inhibitor": "known KDR inhibitor",
}


def italicize_line(line: str) -> str:
    if line.startswith("![](") or line.startswith("%% Title ") or line.startswith("%% Author "):
        return line
    pattern = re.compile(
        r"(?<![*\w])(" + "|".join(sorted(GENES, key=len, reverse=True)) + r")(?![*\w])"
    )
    updated = pattern.sub(lambda match: f"*{match.group(1)}*", line)
    for source, target in PROTEIN_CONTEXTS.items():
        updated = updated.replace(source, target)
    return updated


def main() -> None:
    path = Path(
        r"C:\Users\yunar\Documents\Codex\2026-12-07"
        r"\c-users-yunar-desktop-1204\outputs"
        r"\DKD_manuscript_paper_word_format_v5_3.md"
    )
    lines = path.read_text(encoding="utf-8").splitlines()
    path.write_text(
        "\n".join(italicize_line(line) for line in lines) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()

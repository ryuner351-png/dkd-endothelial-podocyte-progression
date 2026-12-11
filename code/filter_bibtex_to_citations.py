from __future__ import annotations

import argparse
import re
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("manuscript", type=Path)
    parser.add_argument("source_bib", type=Path)
    parser.add_argument("output_bib", type=Path)
    args = parser.parse_args()

    manuscript = args.manuscript.read_text(encoding="utf-8")
    cited = {
        key.strip().lstrip("@")
        for match in re.finditer(r"\[@([^\]]+)\]", manuscript)
        for key in match.group(1).split(";")
    }
    source = args.source_bib.read_text(encoding="utf-8")
    blocks = re.findall(r"(?ms)^@\w+\{[^,]+,.*?^\}\s*$", source)
    selected = []
    seen = set()
    for block in blocks:
        key = re.match(r"@\w+\{([^,]+),", block).group(1)
        if key in cited:
            selected.append(block.strip())
            seen.add(key)
    missing = sorted(cited - seen)
    if missing:
        raise RuntimeError(f"Citation keys missing from BibTeX: {missing}")
    args.output_bib.write_text("\n\n".join(selected) + "\n", encoding="utf-8")
    print(f"{len(selected)} entries written to {args.output_bib}")


if __name__ == "__main__":
    main()

from __future__ import annotations

import re
from pathlib import Path


PRESERVE = {
    "AutoDock",
    "Buyang",
    "CellChat",
    "Chinese",
    "Harmony",
    "Huanwu",
    "KEGG",
    "Leiden",
    "Louvain",
    "Mendelian",
    "NicheNet",
    "Python",
    "SCANPY",
    "Tongluo",
    "Vina",
}


def preserve_token(token: str) -> bool:
    if token in PRESERVE:
        return True
    letters = re.sub(r"[^A-Za-z]", "", token)
    if len(letters) >= 2 and letters.isupper():
        return True
    uppercase = sum(character.isupper() for character in letters)
    return len(letters) >= 3 and uppercase >= 2


def sentence_case_title(title: str) -> str:
    title = title.replace("{", "").replace("}", "")
    parts = re.split(r"(\s+)", title)
    converted = []
    for part in parts:
        if not part or part.isspace():
            converted.append(part)
            continue
        match = re.match(r"^([^A-Za-z0-9β]*)(.*?)([^A-Za-z0-9β]*)$", part)
        if not match:
            converted.append(part)
            continue
        prefix, token, suffix = match.groups()
        converted.append(
            prefix + (token if preserve_token(token) else token.lower()) + suffix
        )
    result = "".join(converted)
    for index, character in enumerate(result):
        if character.isalpha():
            result = result[:index] + character.upper() + result[index + 1 :]
            break
    return result


def main() -> None:
    path = Path(
        r"C:\Users\yunar\Documents\Codex\2026-12-07"
        r"\c-users-yunar-desktop-1204\outputs"
        r"\DKD_v5_3_references.bib"
    )
    lines = path.read_text(encoding="utf-8").splitlines()
    converted = []
    title_pattern = re.compile(r"^(\s*title\s*=\s*)\{(.*)\}(,?)\s*$")
    for line in lines:
        match = title_pattern.match(line)
        if not match:
            converted.append(line)
            continue
        prefix, title, suffix = match.groups()
        converted.append(
            prefix + "{" + sentence_case_title(title) + "}" + suffix
        )
    path.write_text("\n".join(converted) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

from __future__ import annotations

import json
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from difflib import SequenceMatcher
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


ROOT = Path(__file__).resolve().parents[1]
OUTPUTS = Path(
    r"C:\Users\yunar\Documents\Codex\2026-12-07"
    r"\c-users-yunar-desktop-1204\outputs"
)
BIB = Path(os.environ.get("DKD_BIB", OUTPUTS / "DKD_v5_references.bib"))
OUT_JSON = Path(
    os.environ.get(
        "DKD_REF_JSON",
        OUTPUTS / "DKD_v5_reference_verification.json",
    )
)
OUT_CSV = Path(
    os.environ.get(
        "DKD_REF_CSV",
        OUTPUTS / "DKD_v5_reference_verification.csv",
    )
)
OUT_MD = Path(
    os.environ.get(
        "DKD_REF_MD",
        OUTPUTS / "DKD_v5_reference_verification.md",
    )
)


def parse_fields(body: str) -> dict[str, str]:
    fields = {}
    position = 0
    pattern = re.compile(r"(\w+)\s*=\s*\{")
    while True:
        match = pattern.search(body, position)
        if not match:
            break
        name = match.group(1).lower()
        index = match.end()
        depth = 1
        start = index
        while index < len(body) and depth:
            if body[index] == "{":
                depth += 1
            elif body[index] == "}":
                depth -= 1
            index += 1
        fields[name] = body[start : index - 1].strip()
        position = index
    return fields


def parse_bib(text: str) -> list[dict[str, str]]:
    entries = []
    pattern = re.compile(r"@(\w+)\{([^,]+),(.*?)\n\}", re.DOTALL)
    for match in pattern.finditer(text):
        kind, key, body = match.groups()
        fields = parse_fields(body)
        entries.append({"kind": kind.lower(), "key": key.strip(), **fields})
    return entries


def normalize(value: str) -> str:
    value = value.replace("{", "").replace("}", "")
    value = re.sub(r"\bvolume\b", "", value, flags=re.IGNORECASE)
    value = re.sub(r"<[^>]+>", "", value)
    value = re.sub(r"[^A-Za-z0-9]+", " ", value).lower()
    return " ".join(value.split())


def decode_common_latex(value: str) -> str:
    replacements = {
        r'{\"u}': "ü",
        r'{\"o}': "ö",
        r'{\"a}': "ä",
        r"{\'e}": "é",
        r"{\'a}": "á",
        r"{\'o}": "ó",
        r"{\'i}": "í",
        r"{\'u}": "ú",
        r"{\`e}": "è",
        r"{\`a}": "à",
        r"{\~n}": "ñ",
    }
    for source, target in replacements.items():
        value = value.replace(source, target)
    return value


def similarity(left: str, right: str) -> float:
    return SequenceMatcher(None, normalize(left), normalize(right)).ratio()


def get_json(url: str) -> tuple[int, dict]:
    session = requests.Session()
    retries = Retry(
        total=4,
        backoff_factor=0.7,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"],
    )
    session.mount("https://", HTTPAdapter(max_retries=retries))
    response = session.get(
        url,
        timeout=30,
        headers={"User-Agent": "DKD-evidence-audit/1.0 (reference verification)"},
    )
    if response.status_code != 200:
        return response.status_code, {}
    return response.status_code, response.json()


def verify_entry(entry: dict[str, str]) -> dict[str, object]:
    doi = entry.get("doi", "").strip()
    if not doi:
        return {
            "key": entry["key"],
            "doi": "",
            "status": "UNVERIFIABLE_NO_DOI",
            "issues": ["No DOI"],
        }

    status_code, payload = get_json(
        f"https://api.crossref.org/works/{requests.utils.quote(doi, safe='')}"
    )
    source = "Crossref"
    if status_code != 200:
        status_code, payload = get_json(
            f"https://api.datacite.org/dois/{requests.utils.quote(doi, safe='')}"
        )
        source = "DataCite"
    if status_code != 200:
        return {
            "key": entry["key"],
            "doi": doi,
            "status": "UNVERIFIABLE_DOI",
            "http_status": status_code,
            "issues": ["DOI did not resolve in Crossref or DataCite"],
        }

    if source == "Crossref":
        message = payload["message"]
        title = " ".join(message.get("title", []))
        authors = message.get("author", [])
        year = (
            message.get("issued", {}).get("date-parts", [[None]])[0][0]
        )
        journal = " ".join(message.get("container-title", []))
        volume = message.get("volume", "")
        issue = message.get("issue", "")
        pages = message.get("page", "")
    else:
        attributes = payload["data"]["attributes"]
        title = attributes.get("titles", [{}])[0].get("title", "")
        creators = attributes.get("creators", [])
        authors = [
            {
                "family": creator.get("familyName", ""),
                "given": creator.get("givenName", ""),
            }
            for creator in creators
        ]
        year = attributes.get("publicationYear")
        journal = attributes.get("publisher", "")
        volume = ""
        issue = ""
        pages = ""

    issues = []
    severity = "VERIFIED"
    expected_title = entry.get("title", "")
    title_score = similarity(expected_title, title) if expected_title else 0.0
    if normalize(title) and normalize(title) in normalize(expected_title):
        title_score = max(title_score, 0.95)
    if title_score < 0.90:
        issues.append(f"Title similarity {title_score:.3f}")
        severity = "NEEDS_FIX"

    expected_year = re.search(r"\d{4}", entry.get("year", ""))
    if (
        expected_year
        and year
        and abs(int(expected_year.group()) - int(year)) > 1
    ):
        issues.append(f"Year mismatch: bib {expected_year.group()} vs source {year}")
        severity = "CHECK_SUGGESTED"

    expected_first = entry.get("author", "").split(" and ")[0]
    expected_family = decode_common_latex(
        expected_first.split(",")[0].strip()
    )
    actual_family = authors[0].get("family", "") if authors else ""
    if (
        entry.get("kind") != "misc"
        and not expected_family.startswith("{")
        and
        expected_family
        and actual_family
        and normalize(expected_family) not in normalize(actual_family)
        and normalize(actual_family) not in normalize(expected_family)
    ):
        issues.append(
            f"First author mismatch: bib {expected_family!r} vs source {actual_family!r}"
        )
        severity = "NEEDS_FIX"

    for field, actual in [("volume", volume), ("pages", pages)]:
        expected = entry.get(field, "").replace("--", "-")
        if (
            expected
            and actual
            and normalize(expected) != normalize(str(actual))
        ):
            issues.append(f"{field.title()} mismatch: bib {expected!r} vs source {actual!r}")
            if severity == "VERIFIED":
                severity = "CHECK_SUGGESTED"

    return {
        "key": entry["key"],
        "doi": doi,
        "source": source,
        "status": severity,
        "title_similarity": round(title_score, 4),
        "bib_title": expected_title,
        "source_title": title,
        "bib_year": entry.get("year", ""),
        "source_year": year,
        "bib_first_author": expected_family,
        "source_first_author": actual_family,
        "bib_volume": entry.get("volume", ""),
        "source_volume": volume,
        "bib_pages": entry.get("pages", ""),
        "source_pages": pages,
        "journal": journal,
        "issues": issues,
    }


def main() -> None:
    entries = parse_bib(BIB.read_text(encoding="utf-8"))
    results = []
    with ThreadPoolExecutor(max_workers=6) as executor:
        futures = {executor.submit(verify_entry, entry): entry for entry in entries}
        for future in as_completed(futures):
            try:
                results.append(future.result())
            except Exception as error:  # noqa: BLE001
                entry = futures[future]
                results.append(
                    {
                        "key": entry["key"],
                        "doi": entry.get("doi", ""),
                        "status": "UNVERIFIABLE_ERROR",
                        "issues": [repr(error)],
                    }
                )
            time.sleep(0.02)
    results.sort(key=lambda row: row["key"])
    counts = {}
    for row in results:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    summary = {
        "references": len(results),
        "counts": counts,
        "results": results,
    }
    OUT_JSON.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    import pandas as pd

    frame = pd.DataFrame(results)
    frame.to_csv(OUT_CSV, index=False, encoding="utf-8-sig")
    lines = [
        "# DKD v5 reference verification",
        "",
        f"- References: {len(results)}",
        *[f"- {status}: {count}" for status, count in sorted(counts.items())],
        "",
        "| Key | Status | DOI | Issues |",
        "|---|---|---|---|",
    ]
    for row in results:
        issues = "; ".join(row.get("issues", []))
        lines.append(
            f"| {row['key']} | {row['status']} | {row.get('doi', '')} | {issues} |"
        )
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"references": len(results), "counts": counts}))


if __name__ == "__main__":
    main()

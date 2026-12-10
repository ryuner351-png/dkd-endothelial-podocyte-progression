from __future__ import annotations

import os
import shutil
import sys

from md_to_word.template import generator


original_replace = os.replace


def safe_replace(source: str, destination: str) -> None:
    try:
        original_replace(source, destination)
    except PermissionError:
        if os.path.exists(destination):
            os.remove(destination)
        shutil.move(source, destination)


generator.os.replace = safe_replace

from md_to_word.cli import main  # noqa: E402


if __name__ == "__main__":
    raise SystemExit(main())

"""Turn the failures of a pytest JUnit XML report into GitHub Actions error annotations.

Run after a failed test step (``if: failure()``). The annotations appear on the run's
summary page, and anyone can read them through the public API, even without the rights
to download the job logs.

Usage: ``python .github/scripts/junit_annotations.py junit.xml``
"""

import sys
import xml.etree.ElementTree as ET  # nosec B405 - our own pytest report, not untrusted input
from pathlib import Path

# GitHub keeps at most 10 error annotations per step.
MAX_ANNOTATIONS = 10
MAX_MESSAGE = 1500


def _escape(text: str) -> str:
    return text.replace("%", "%25").replace("\r", "").replace("\n", "%0A")


def _escape_property(text: str) -> str:
    # Property values (title=...) must also escape the separators ':' and ','.
    return _escape(text).replace(":", "%3A").replace(",", "%2C")


def main(path: str) -> None:
    report = Path(path)
    if not report.is_file():
        print(f"::warning::No JUnit report at {path}: the tests did not get to run.")
        return
    shown = 0
    failed = 0
    for case in ET.parse(report).getroot().iter("testcase"):  # nosec B314
        for tag in ("failure", "error"):
            node = case.find(tag)
            if node is None:
                continue
            failed += 1
            if shown == MAX_ANNOTATIONS:
                continue
            shown += 1
            name = f"{case.get('classname', '')}::{case.get('name', '')}"
            message = node.get("message") or ""
            # The end of the traceback, where the assertion and its values are.
            tail = (node.text or "").strip()[-MAX_MESSAGE:]
            body = f"{message}\n\n{tail}" if tail else message
            title = _escape_property(name)[:250]
            print(f"::error title={title}::{_escape(body[:MAX_MESSAGE])}")
    if failed > shown:
        print(f"::error::{failed - shown} more failing tests are not shown.")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "junit.xml")

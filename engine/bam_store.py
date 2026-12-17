"""Immutable JSON and Markdown snapshots of completed RiceNova checks."""
from __future__ import annotations

import json
import os
import re
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

from .reporter import render_report_markdown

DEFAULT_STATE_DIR = Path(__file__).resolve().parents[1] / "private"
_CHECK_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,127}")


class BamCheckStore:
    def __init__(self, state_dir: Path = DEFAULT_STATE_DIR):
        self.path = Path(state_dir) / "bam_checks"

    @staticmethod
    def _check_id(value: str) -> str:
        if not isinstance(value, str) or not _CHECK_ID.fullmatch(value):
            raise ValueError("Invalid check ID")
        return value

    @staticmethod
    def _validate(report: dict) -> None:
        if report.get("is_synthetic") is not False:
            raise ValueError("Cannot save panel reports as BAM checks")
        BamCheckStore._check_id(report["check_id"])
        if report["source_mode"] not in ("bam", "calls_tsv"):
            raise ValueError("Unsupported check source mode")
        for key in ("sample_id", "name", "subpopulation"):
            if not isinstance(report["sample"][key], str):
                raise ValueError("Invalid check sample metadata")
        for key in ("bam_source", "summary"):
            if not isinstance(report[key], dict):
                raise ValueError("Invalid check metadata")
        if not isinstance(report["kb_sha256"], str):
            raise ValueError("Invalid KB checksum")
        stamp = datetime.fromisoformat(report["generated_at"].replace("Z", "+00:00"))
        if stamp.tzinfo is None:
            raise ValueError("Check timestamp must include a timezone")

    def save_check(self, report: dict) -> str:
        self._validate(report)
        check_id = report["check_id"]
        # Serialize before creating any artifacts, including rejection of NaN.
        payloads = (("md", render_report_markdown(report)),
                    ("json", json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2) + "\n"))
        self.path.mkdir(mode=0o700, parents=True, exist_ok=True)
        if any((self.path / (check_id + suffix)).exists() for suffix in (".md", ".json")):
            raise ValueError("Check ID already exists")
        published, pending = [], []
        try:
            for suffix, content in payloads:
                fd, filename = tempfile.mkstemp(prefix=".check-", suffix=".tmp", dir=self.path)
                temporary = Path(filename)
                pending.append(temporary)
                with os.fdopen(fd, "w", encoding="utf-8") as handle:
                    handle.write(content)
                    handle.flush()
                    os.fsync(handle.fileno())
                destination = self.path / (check_id + "." + suffix)
                # An atomic, exclusive publication never replaces an existing snapshot.
                # JSON is published last and serves as the completed-check marker.
                try:
                    os.link(temporary, destination)
                except FileExistsError as exc:
                    raise ValueError("Check ID already exists") from exc
                published.append(destination)
            return check_id
        except BaseException:
            for destination in reversed(published):
                destination.unlink(missing_ok=True)
            raise
        finally:
            for temporary in pending:
                temporary.unlink(missing_ok=True)

    def _reports(self, check_id=None):
        # Iterate instead of retaining every full report for a history listing.
        paths = [self.path / (check_id + ".json")] if check_id else self.path.glob("*.json")
        for path in paths:
            try:
                if path.is_symlink():
                    continue
                report = json.loads(path.read_text(encoding="utf-8"))
                self._validate(report)
                if report["check_id"] != path.stem or not path.with_suffix(".md").is_file():
                    continue
                stamp = datetime.fromisoformat(report["generated_at"].replace("Z", "+00:00"))
                yield (stamp.astimezone(timezone.utc), path.stat().st_mtime_ns, path.stem), report
            except (OSError, ValueError, KeyError, TypeError, AttributeError):
                # Interrupted or malformed artifacts cannot become completed checks.
                continue

    def count(self) -> int:
        return sum(1 for _ in self._reports())

    def list_checks(self) -> list[dict]:
        items = []
        for order, r in self._reports():
            items.append((order, dict(check_id=r["check_id"], sample_id=r["sample"]["sample_id"],
                         name=r["sample"]["name"], subpopulation=r["sample"]["subpopulation"],
                         source_mode=r["source_mode"], kb_sha256=r["kb_sha256"],
                         created_at=r["generated_at"], summary=r["summary"], is_synthetic=False)))
        return [item for _, item in sorted(items, reverse=True)]

    def get_check(self, check_id_or_sample_id: str) -> Optional[dict]:
        key = check_id_or_sample_id
        if _CHECK_ID.fullmatch(key):
            for _, report in self._reports(key):
                return report
        matches = ((order, r) for order, r in self._reports()
                   if key in (r["sample"]["sample_id"], r["sample"]["name"]))
        return max(matches, default=(None, None))[1]

    def delete_check(self, check_id: str) -> bool:
        self._check_id(check_id)
        try:
            (self.path / (check_id + ".json")).unlink()
        except FileNotFoundError:
            return False
        (self.path / (check_id + ".md")).unlink(missing_ok=True)
        return True

import hashlib
from pathlib import Path

import pytest

from acad_active_site_conservation.source_consistency import require_sha256, sha256_file


def test_sha256_file_and_guard(tmp_path: Path) -> None:
    path = tmp_path / "x.json"
    path.write_text("abc", encoding="utf-8")
    expected = hashlib.sha256(b"abc").hexdigest()
    assert sha256_file(path) == expected
    require_sha256(path, expected, "x")


def test_guard_rejects_changed_file(tmp_path: Path) -> None:
    path = tmp_path / "x.json"
    path.write_text("abc", encoding="utf-8")
    expected = sha256_file(path)
    path.write_text("abcd", encoding="utf-8")
    with pytest.raises(ValueError, match="does not match"):
        require_sha256(path, expected, "x")

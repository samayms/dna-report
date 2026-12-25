import json
import re
import socket
import subprocess
import sys

import pytest

from dna_report import cli, report

PAGE = '<html><head></head><body><script type="application/json" id="report-data">{}</script></body></html>'


def test_data_cannot_become_html():
    nasty = {"x": "</script><script>alert(1)</script>&\\1"}
    page = report.render(PAGE, nasty)
    assert "alert(1)</script>" not in page
    assert json.loads(re.search(r'report-data">(.*?)</script>', page)[1]) == nasty


def test_page_blocks_outside_requests():
    assert "default-src 'none'" in report.render(PAGE, {})


def test_template_without_data_tag_is_refused():
    with pytest.raises(ValueError):
        report.render("<html><head></head></html>", {})


def test_unknown_allelix_version_stops():
    with pytest.raises(report.BadAllelixReport):
        report.build({"schema_version": "20"}, None, [], {}, None, frozenset())


def test_sandbox_really_blocks_a_listening_port():
    with socket.create_server(("127.0.0.1", 0)) as s:
        code = f"import socket; socket.create_connection(('127.0.0.1', {s.getsockname()[1]}), 2)"
        assert subprocess.run([sys.executable, "-c", code]).returncode == 0
        p = subprocess.run([*cli.SANDBOX, sys.executable, "-c", code], capture_output=True, text=True)
    assert p.returncode != 0 and "PermissionError" in p.stderr


def test_no_sandbox_means_nothing_is_read(monkeypatch):
    monkeypatch.setattr(cli, "SANDBOX", [])
    with pytest.raises(cli.Stop):
        cli.require_blocked_network()


def test_reports_are_private(tmp_path):
    f = tmp_path / "r"
    f.write_text("old")
    f.chmod(0o644)
    cli.write_private(f, "new")
    assert f.stat().st_mode & 0o777 == 0o600

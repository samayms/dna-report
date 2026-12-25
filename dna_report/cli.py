"""Commands: update (network, no DNA), demo (fake data), analyze (real data, no network)."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path

from . import ancestry, fake, labels, report

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "allelix"
CLINGEN = ROOT / "data" / "clingen.csv"
CLINGEN_URL = "https://search.clinicalgenome.org/kb/gene-validity/download"
MAC_CERTS = "/etc/ssl/cert.pem"
NEEDED = ["clinvar.GRCh37.sqlite", "gnomad.sqlite", "rsid_identity.sqlite", "pharmgkb.sqlite", "gwas.sqlite"]
SANDBOX = ["/usr/bin/sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
PROBE = ("import socket\n"
         "try: socket.create_connection(('127.0.0.1', 9), 1)\n"
         "except PermissionError: print('blocked')\n"
         "except OSError: print('open')\n")


class Stop(Exception):
    """A problem to show the owner in plain words."""


def allelix_command() -> list[str]:
    return [sys.executable, "-c", "from allelix.cli import main; main()"]


def require_blocked_network() -> None:
    """Prove the sandbox blocks connections before any DNA file is opened."""
    try:
        p = subprocess.run([*SANDBOX, sys.executable, "-c", PROBE], capture_output=True, text=True, timeout=30)
        blocked = p.stdout.strip() == "blocked"
    except OSError:
        blocked = False
    if not blocked:
        raise Stop("Could not block network access, so nothing was read. This tool needs macOS sandbox-exec.")


def run_allelix(dna: Path, out: Path) -> dict:
    p = subprocess.run(
        [*SANDBOX, *allelix_command(), "analyze", str(dna), "--data-dir", str(DATA), "--no-update",
         "--no-alphamissense", "--no-cadd", "--exclude-snpedia", "--build", "grch37",
         "--format", "ancestrydna", "--min-magnitude", "4", "--output", str(out)],
        capture_output=True, text=True)
    if p.returncode or not out.exists():
        # Its messages can contain genotypes, so they are never shown.
        raise Stop(f"Allelix could not analyze the file (exit code {p.returncode}). Its details are hidden because they can contain DNA results.")
    return json.loads(out.read_text("utf-8"))


def risk_frequencies(checked: list[dict]) -> dict[str, float]:
    """gnomAD frequency of each checked risk letter. Allelix has none where GRCh37's own letter is the risk."""
    db = sqlite3.connect(f"file:{DATA / 'gnomad.sqlite'}?mode=ro", uri=True)
    try:
        rows = ((v["rsid"], db.execute("SELECT MAX(af) FROM gnomad_frequencies WHERE rsid = ? AND alt = ?",
                                       (v["rsid"], v["risk"])).fetchone()[0]) for v in checked if v["risk"])
        return {rsid: af for rsid, af in rows if af is not None}
    finally:
        db.close()


def write_private(path: Path, text: str) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        os.fchmod(f.fileno(), 0o600)
        f.write(text)


def make_report(dna: Path, folder: Path) -> Path:
    missing = [n for n in NEEDED if not (DATA / n).exists()] + ([] if CLINGEN.exists() else ["clingen.csv"])
    if missing:
        raise Stop(f"Missing databases: {', '.join(missing)}. Run the update command first.")
    require_blocked_network()
    from allelix.reports.panels import load_builtin_panel

    checked = ancestry.load_checked()
    scan = ancestry.scan(dna, {v["rsid"] for v in checked})
    with tempfile.TemporaryDirectory(prefix="dna-report-") as tmp:
        result = run_allelix(dna, Path(tmp) / "allelix.json")
    day = datetime.fromtimestamp(CLINGEN.stat().st_mtime).strftime("%Y-%m-%d")
    data = report.build(result, scan, checked, labels.load_clingen(CLINGEN), day,
                        load_builtin_panel("acmg-sf").genes, risk_frequencies(checked))
    page = report.render((ROOT / "ui" / "index.html").read_text("utf-8"), data)
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    write_private(folder / "report.json", json.dumps(data, indent=1))
    write_private(folder / "report.html", page)
    return folder / "report.html"


def update() -> None:
    env = dict(os.environ)
    if Path(MAC_CERTS).exists():
        env.setdefault("SSL_CERT_FILE", MAC_CERTS)
    DATA.mkdir(parents=True, exist_ok=True)
    code = subprocess.run([*allelix_command(), "db", "update", "--data-dir", str(DATA),
                           "--build", "grch37", "--no-alphamissense"], env=env).returncode
    # curl checks certificates against the macOS trust store. /etc/ssl/cert.pem lacks ClinGen's root.
    new = CLINGEN.with_suffix(".new")
    subprocess.run(["/usr/bin/curl", "--fail", "--silent", "--show-error", "--location", "--proto", "=https",
                    "--max-time", "120", "--output", str(new), CLINGEN_URL], check=True)
    if "CFTR" not in labels.load_clingen(new):
        raise Stop("The ClinGen download looks incomplete. The old copy was kept.")
    shutil.move(new, CLINGEN)
    if code:
        raise Stop("Some allelix databases did not update. See the messages above.")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="dna_report")
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("update", help="download public databases (uses the network)")
    sub.add_parser("demo", help="make a report from a fake DNA file")
    sub.add_parser("analyze", help="make a report from your own file (no network)").add_argument("file", type=Path)
    args = p.parse_args(argv)
    try:
        if args.command == "update":
            update()
            return 0
        if args.command == "demo":
            page = make_report(fake.write(ROOT / "out" / "fake_ancestry.txt"), ROOT / "out")
        else:
            if not args.file.is_file():
                raise Stop("That file does not exist.")
            page = make_report(args.file, ROOT / "reports" / datetime.now().strftime("%Y-%m-%d_%H%M%S"))
        print(f"Report ready: {page}")
        return 0
    except (Stop, subprocess.CalledProcessError, ancestry.BadFile, report.BadAllelixReport, ValueError) as e:
        print(f"Stopped: {e}", file=sys.stderr)
        return 1

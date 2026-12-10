import json
import subprocess
import sys
from importlib.metadata import PackageNotFoundError, version

import bio_rs
from bio_rs import __main__ as cli


def test_json_report(capsys, monkeypatch):
    def fake_version(name):
        if name == "numpy":
            return "1.24.0"
        raise PackageNotFoundError(name)

    monkeypatch.setattr(cli, "version", fake_version)
    cli.main(["info", "--json"])

    report = json.loads(capsys.readouterr().out)
    assert report["bio_rs"] == bio_rs.__version__
    assert report["packages"] == {"numpy": "1.24.0", "bio-rs-gpl": None, "bio-rs-gpl3": None}
    assert report["upstream"]["newick"] is None


def test_module_entry_point():
    report = subprocess.check_output([sys.executable, "-m", "bio_rs", "info", "--json"], text=True)
    assert json.loads(report)["packages"]["numpy"] == version("numpy")

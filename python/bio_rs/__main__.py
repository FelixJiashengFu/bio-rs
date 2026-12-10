"""Report local package versions without importing optional upstream libraries."""

import argparse
import json
import platform
from importlib.metadata import PackageNotFoundError, version

from . import __version__


_UPSTREAM = (
    "atomium", "baltic", "DendroPy", "dnachisel", "EoN", "GOATOOLS", "ihm", "laptrack",
    "modlamp", "newick", "obonet", "peptides", "PhenoGraph", "propy3", "pyliftover",
    "PyVCF3", "Pyvolve", "SigProfilerMatrixGenerator", "toytree", "TreeSwift", "vcfpy",
)


def _versions(names):
    versions = {}
    for name in names:
        try:
            versions[name] = version(name)
        except PackageNotFoundError:
            versions[name] = None
    return versions


def _info(as_json):
    report = {
        "bio_rs": __version__,
        "python": {"implementation": platform.python_implementation(),
                   "version": platform.python_version()},
        "platform": {"system": platform.system(), "architecture": platform.machine()},
        "packages": _versions(("numpy", "bio-rs-gpl", "bio-rs-gpl3")),
        "upstream": _versions(_UPSTREAM),
    }
    if as_json:
        print(json.dumps(report, indent=2))
        return

    python = report["python"]
    system = report["platform"]
    print(f"bio-rs {__version__}")
    print(f"{python['implementation']} {python['version']} ({system['system']} {system['architecture']})")
    for title, packages in (("Packages", report["packages"]), ("Upstream packages", report["upstream"])):
        print(f"\n{title}")
        for name, installed in packages.items():
            print(f"  {name}: {installed or 'not installed'}")
    print("\nVersions reflect installed distribution metadata. Check each adapter for fast-path availability.")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="bio-rs", description=__doc__)
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command")
    info = commands.add_parser("info", help="report local package versions")
    info.add_argument("--json", action="store_true", help="emit a JSON report")
    args = parser.parse_args(argv)
    _info(args.command == "info" and args.json)


if __name__ == "__main__":
    main()

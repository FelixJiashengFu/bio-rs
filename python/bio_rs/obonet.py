"""Fast OBO parsing for ``obonet`` (tested with 1.1).

``obonet.read_obo`` spends most of its time matching every tag line against
a Python regular expression. bio-rs splits the file into stanzas and parses
the tag lines in Rust with the same regular expression (translated with
Python's definitions of ``\\s`` and ``$``), producing the same dictionaries;
building the NetworkX graph is left to obonet.

* ``install()`` / ``uninstall()`` — patch ``obonet.read.get_sections`` (used by
  ``read_obo``). Any input that is not plain ``str`` lines goes to the original.
* ``parse_tag_line(line)`` — same ``TagLine`` as ``obonet.read.parse_tag_line``.
"""

from obonet import read as _read

from ._core import obonet as _rs

__all__ = ["get_sections", "parse_tag_line", "install", "uninstall"]

_UP = {"get_sections": _read.get_sections}

def parse_tag_line(line):
    r = _rs.parse_tag_line_fields(line) if type(line) is str else None
    if r is None:
        return _read.parse_tag_line(line)
    return _read.TagLine(*r)

def get_sections(lines, include_clauses=False):
    """Drop-in ``obonet.read.get_sections``."""
    lines = list(lines)
    if not all(type(x) is str for x in lines):
        return _UP["get_sections"](iter(lines), include_clauses=include_clauses)
    sing = [_read.header_tag_singularity, _read.term_tag_singularity,
            _read.typedef_tag_singularity, _read.instance_tag_singularity]
    typedefs, terms, instances, header = _rs.get_sections(lines, sing, bool(include_clauses))
    if header is None:
        _read.logger.warning("got no header information")
        header = {}
    return typedefs, terms, instances, header

def install():
    _read.get_sections = get_sections

def uninstall():
    _read.get_sections = _UP["get_sections"]

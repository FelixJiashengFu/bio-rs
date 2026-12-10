"""Fast OBO parsing for ``obonet`` (tested with 1.3.0 and 1.4.0).

``obonet.read_obo`` spends most of its time matching every tag line against
a Python regular expression. bio-rs splits the file into stanzas and parses
common tag lines in Rust. The 1.4 parser delegates quoted and escaped lines
to obonet's parser. Building the NetworkX graph stays with obonet.

* ``install()`` / ``uninstall()`` — patch ``obonet.read.get_sections`` (used by
  ``read_obo``). Unknown upstream implementations and unsupported inputs use
  upstream parsing.
* ``parse_tag_line(line)`` — same ``TagLine`` as ``obonet.read.parse_tag_line``.
"""

from hashlib import sha256 as _sha256

from obonet import read as _read

from . import _fingerprint as _fp
from ._core import obonet as _rs

__all__ = ["get_sections", "parse_tag_line", "enabled", "install", "uninstall"]

_UP = {"get_sections": _read.get_sections}
_UP_STANZA, _UP_LINE, _UP_PATTERN = _read.parse_stanza, _read.parse_tag_line, _read.tag_line_pattern
_PROFILES = {
    ("f617c9206098c97b", "df3976b6c505d734", 96): False,  # obonet 1.3.0
    ("58141b3e1518def0", "1ed68d952d158492", 96): True,   # obonet 1.4.0
}


def _detect_profile():
    try:
        functions = _fp.combined([_UP["get_sections"], _UP_STANZA, _UP_LINE])
        pattern = _sha256(_UP_PATTERN.pattern.encode()).hexdigest()[:16]
        return _PROFILES.get((functions, pattern, _UP_PATTERN.flags))
    except (OSError, TypeError, SyntaxError, IndexError):
        return None


_MODERN = _detect_profile()


def _checked_line_parser():
    return (_MODERN is not None and _read.parse_tag_line is _UP_LINE
            and _read.tag_line_pattern is _UP_PATTERN)


def enabled():
    """True if the OBO stanza parser can use the Rust path with this obonet."""
    return _checked_line_parser() and _read.parse_stanza is _UP_STANZA


def _parse_fields(line):
    parsed = _read.parse_tag_line(line)
    return parsed.tag, parsed.value, parsed.trailing_modifier, parsed.comment


def parse_tag_line(line):
    r = None
    if type(line) is str and _checked_line_parser():
        try:
            r = _rs.parse_tag_line_fields(line, _MODERN)
        except UnicodeEncodeError:
            pass  # Python strings can contain lone surrogates.
    if r is None:
        return _read.parse_tag_line(line)
    return _read.TagLine(*r)


def get_sections(lines, include_clauses=False):
    """Drop-in ``obonet.read.get_sections``."""
    if not enabled() or type(include_clauses) is not bool:
        return _UP["get_sections"](lines, include_clauses=include_clauses)
    lines = list(lines)
    if not all(type(x) is str for x in lines):
        return _UP["get_sections"](iter(lines), include_clauses=include_clauses)
    sing = [_read.header_tag_singularity, _read.term_tag_singularity,
            _read.typedef_tag_singularity, _read.instance_tag_singularity]
    try:
        typedefs, terms, instances, header = _rs.get_sections(lines, sing, include_clauses, _MODERN, _parse_fields)
    except UnicodeEncodeError:
        return _UP["get_sections"](iter(lines), include_clauses=include_clauses)
    if header is None:
        _read.logger.warning("got no header information")
        header = {}
    if _MODERN:
        return _read.OboSections(typedefs, terms, instances, header)
    return typedefs, terms, instances, header


def install():
    _read.get_sections = get_sections


def uninstall():
    _read.get_sections = _UP["get_sections"]

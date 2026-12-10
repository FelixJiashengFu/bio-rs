"""Fast sample-column parsing for ``vcfpy`` (tested with 0.14).

For a VCF with many samples, vcfpy spends nearly all its time in
``RecordParser._handle_calls``: four Python function calls per FORMAT value and a regex
split per genotype. ``_handle_calls`` here splits and converts the sample columns in Rust
and builds the same ``Call`` objects (same ``data`` dicts, same ``gt_alleles``, ``called``
and ``ploidy``).

Values Rust is not certain about are converted by vcfpy's own ``convert_field_value``
(``"%"`` escapes, integers with spaces or underscores, ``nan``/``inf``, ...), and genotypes
that are not plain integers go through ``Call.__init__``, so warnings and errors are
vcfpy's. Records are handed to the original method when FORMAT checks are on
(``record_checks`` contains ``"FORMAT"``), when only some samples are parsed
(``parsed_samples``), when FORMAT contains ``FT``, for header types vcfpy does not know,
and when vcfpy's parser or ``Call`` class has been changed.

``install()`` / ``uninstall()`` patch ``vcfpy.parser.RecordParser._handle_calls``.
"""
import vcfpy as _vcfpy  # noqa: F401  (vcfpy.parser needs the package imported)
from vcfpy import header as _H
from vcfpy import parser as _P
from vcfpy import record as _R

from bio_rs._core import vcfpy as _rs

__all__ = ["install", "uninstall"]

_UP = {"_handle_calls": _P.RecordParser._handle_calls}
_TYPES = {"Integer": 0, "Float": 1, "Flag": 2, "Character": 3, "String": 4}
_ORIG = (_P.parse_field_value, _P.convert_field_value, _R.Call, _R.Call.__init__, _R.Call._genotype_updated,
         _P.RecordParser._parse_calls_data.__func__, _R.ALLELE_DELIM, _P.RecordParser._check_filters,
         _P.NoopFormatChecker.run, _H.SamplesInfos.is_parsed)
_ALLELE_PATTERN = _R.ALLELE_DELIM.pattern


def _pristine(parser):
    return ((_P.parse_field_value, _P.convert_field_value, _R.Call, _R.Call.__init__, _R.Call._genotype_updated,
             getattr(parser._parse_calls_data, "__func__", None), _R.ALLELE_DELIM,
             getattr(parser._check_filters, "__func__", None),
             getattr(parser._format_checker.run, "__func__", None),
             getattr(parser.samples.is_parsed, "__func__", None)) == _ORIG
            and _R.Call.__new__ is object.__new__
            and _R.ALLELE_DELIM.pattern == _ALLELE_PATTERN
            and _P._CONVERTERS.get("Integer") is int and _P._CONVERTERS.get("Float") is float
            and _P._CONVERTERS.get("String") is str and _P._CONVERTERS.get("Character") is str)


def _handle_calls(self, alts, format_, format_str, arr):
    """Drop-in for ``vcfpy.parser.RecordParser._handle_calls`` (identical result)."""
    if (type(self._format_checker) is not _P.NoopFormatChecker or type(self.samples) is not _H.SamplesInfos
            or self.samples.parsed_samples or type(format_) is not list or "FT" in format_ or not _pristine(self)):
        return _UP["_handle_calls"](self, alts, format_, format_str, arr)
    if format_str not in self._format_cache:
        self._format_cache[format_str] = list(map(self.header.get_format_field_info, format_))
    infos = self._format_cache[format_str]
    if len(infos) != len(format_):
        return _UP["_handle_calls"](self, alts, format_, format_str, arr)
    specs, tnames = [], []
    for info in infos:
        t = info.type
        code = _TYPES.get(t) if type(t) is str else None
        if code is None or info.id in ("FORMAT/FT", "FT"):
            return _UP["_handle_calls"](self, alts, format_, format_str, arr)
        specs.append((code, bool(info.number == 1)))
        tnames.append(t)
    names = self.samples.names
    if type(names) is not list or type(arr) is not list or len(arr) != 9 + len(names):
        return _UP["_handle_calls"](self, alts, format_, format_str, arr)
    calls = _rs.parse_calls(arr, names, format_, specs, tnames, _P.convert_field_value, _R.Call, True)
    if calls is None:
        return _UP["_handle_calls"](self, alts, format_, format_str, arr)
    return calls


def install():
    _P.RecordParser._handle_calls = _handle_calls


def uninstall():
    _P.RecordParser._handle_calls = _UP["_handle_calls"]

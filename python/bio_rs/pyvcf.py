"""Fast sample-column parsing for PyVCF3 (``import vcf``, tested with 1.0.4).

Without its Cython helper (PyVCF3 wheels do not ship one), PyVCF3 spends most of its time
in ``Reader._parse_samples``: a Python loop over every FORMAT value of every sample, then
``_Call.__init__`` with a regex split of the genotype. ``_parse_samples`` here does the
loop in Rust and builds the same ``_Call`` objects with the same ``CallData`` tuples
(same ints, floats, strings, ``None`` and lists; same ``gt_alleles``, ``ploidity``,
``called`` and ``gt_nums``).

Numbers Rust is not sure about (``"1_000"``, ``" 7"``, ``"nan"``, very long digit
strings, ...) are converted by Python's own ``int`` and ``float``. A record goes to the
original method when PyVCF3's Cython ``cparse`` is in use, when FORMAT has ``FT``, when a
value cannot be converted or a sample has more fields than FORMAT (so PyVCF3 raises its
own error), and when PyVCF3's ``_Call``, ``_map`` or type codes have been changed.

``install()`` / ``uninstall()`` patch ``vcf.parser.Reader._parse_samples``.
"""
from vcf import model as _M
from vcf import parser as _P

from bio_rs._core import pyvcf as _rs

__all__ = ["install", "uninstall"]

_UP = {"_parse_samples": _P.Reader._parse_samples}
_ORIG = (_M._Call, _M._Call.__init__, _P.Reader._map, _P.Reader._parse_sample_format, _M.allele_delimiter)
_SLOTS = tuple(_M._Call.__slots__)
_TUPLE_NEW = tuple.__new__


def _plain_namedtuple(fmt):
    """``fmt(*args)`` is ``tuple.__new__(fmt, args)``: an unchanged ``make_calldata_tuple`` class."""
    try:
        base, = fmt.__bases__
        new = vars(base)["__new__"]
        new = new.__func__ if type(new) is staticmethod else new
        return (fmt.__new__ is new and base.__bases__ == (tuple,) and type(fmt) is type is type(base)
                and fmt.__init__ is object.__init__
                and new.__code__.co_names == ("_tuple_new",) and new.__globals__.get("_tuple_new") is _TUPLE_NEW
                and new.__defaults__ is None and new.__code__.co_argcount == len(fmt._fields) + 1)
    except Exception:
        return False
_PATTERN = _M.allele_delimiter.pattern


def _pristine(reader):
    cls = type(reader)
    return ((_P._Call, _P._Call.__init__, cls._map, cls._parse_sample_format, _M.allele_delimiter) == _ORIG
            and "_map" not in vars(reader) and tuple(_M._Call.__slots__) == _SLOTS
            and _M.allele_delimiter.pattern == _PATTERN and _M._Call.__new__ is object.__new__
            and (_P.INTEGER, _P.FLOAT) == (0, 2) and _P.cparse is None
            and "int" not in vars(_P) and "float" not in vars(_P))


def _code(t):
    # the comparisons PyVCF3 makes: ``entry_type == INTEGER`` first, then ``== FLOAT``
    return 0 if t == _P.INTEGER else 2 if t == _P.FLOAT else 1


def _parse_samples(self, samples, samp_fmt, site):
    """Drop-in for ``vcf.parser.Reader._parse_samples`` (identical result)."""
    if samp_fmt not in self._format_cache:
        self._format_cache[samp_fmt] = self._parse_sample_format(samp_fmt)
    fmt = self._format_cache[samp_fmt]
    names = self.samples
    if (not _pristine(self) or type(names) is not list or type(samples) is not list
            or not isinstance(fmt, type) or "FT" in fmt._fields):
        return _UP["_parse_samples"](self, samples, samp_fmt, site)
    fields = fmt._fields
    if any(type(f) is not str for f in fields) or len(fmt._types) != len(fields) or len(fmt._nums) != len(fields):
        return _UP["_parse_samples"](self, samples, samp_fmt, site)
    codes = [_code(t) for t in fmt._types]
    one = [bool(n == 1) for n in fmt._nums]
    calls = _rs.parse_samples(names, samples, fmt, list(fields), codes, one, site, _M._Call,
                              _TUPLE_NEW if _plain_namedtuple(fmt) else None)
    if calls is None:
        return _UP["_parse_samples"](self, samples, samp_fmt, site)
    return calls


def install():
    _P.Reader._parse_samples = _parse_samples


def uninstall():
    _P.Reader._parse_samples = _UP["_parse_samples"]

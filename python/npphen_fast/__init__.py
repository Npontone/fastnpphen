"""npphen_fast: Python bindings to the C++ port of the R package npphen 2.0.1.

Same algorithms and outputs as npphen (Phen, PhenKplot data, ExtremeAnom, and the
map versions over many series). NA is NaN. Dates are given as day-of-year (1..366,
as lubridate::yday) or as numpy datetime64 / datetime.date values.
"""
import ctypes as _ct
import os as _os

import numpy as _np

__all__ = ["phen", "extreme_anom", "phen_kplot", "phen_map", "extreme_ano_map",
           "hpi", "kde", "NpphenError", "FREQUENCIES", "select_dgs"]

_lib = _ct.CDLL(_os.path.join(_os.path.dirname(__file__), "npphenfast.dll"))
_lib.npp_errmsg.restype = _ct.c_char_p
_lib.npp_errmsg.argtypes = [_ct.c_int]

FREQUENCIES = ("daily", "8-days", "16-days", "bi-weekly", "monthly")
_NGS = (365, 46, 23, 24, 12)
_OUTPUTS = ("both", "anomalies", "rfd", "clean")


class NpphenError(RuntimeError):
    pass


def select_dgs(frequency):
    f = _freq(frequency)
    if f == 3:
        return _np.array([1, 15, 32, 46, 60, 74, 91, 105, 121, 135, 152, 166, 182, 196, 213,
                          227, 244, 258, 274, 288, 305, 319, 335, 349])
    if f == 4:
        return _np.array([15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349])
    return _np.arange(1, 366, (1, 8, 16)[f])


def _freq(frequency):
    try:
        return FREQUENCIES.index(frequency)
    except ValueError:
        raise ValueError("Invalid frequency. Must be one of: daily, 8-days, 16-days, "
                         "bi-weekly or monthly") from None


def _d(a):
    return _np.ascontiguousarray(a, dtype=_np.float64)


def _p(a):
    return a.ctypes.data_as(_ct.POINTER(_ct.c_double))


def _i(v):
    return _ct.byref(_ct.c_int(int(v)))


def _ia(vals):
    return (_ct.c_int * len(vals))(*[int(v) for v in vals])


def _doy(dates):
    a = _np.asarray(dates)
    if _np.issubdtype(a.dtype, _np.number):
        return _d(a)
    d = a.astype("datetime64[D]")
    nat = _np.isnat(d)
    y = d.astype("datetime64[Y]")
    out = (d - y).astype(_np.int64) + 1.0
    out[nat] = _np.nan
    return _d(out)


def _h(h):
    return 1 if h == 1 else 2 if h == 2 else 0


def _rge(rge):
    r = _d(rge)
    if r.size != 2:
        raise ValueError("rge must be a vector of length 2")
    if r[0] > r[1]:
        raise ValueError("rge vector order must be minimum/maximum")
    return r


def _check(status, warn=None, rge=None):
    if status.value != 0:
        raise NpphenError(_lib.npp_errmsg(status.value).decode())
    if warn is not None and rge is not None:
        import warnings
        if warn.value & 1:
            warnings.warn(f"Points in x greater than xmax=c(365,{rge[1]:g}) have been excluded.")
        if warn.value & 2:
            warnings.warn(f"Points in x less than xmin=c(1,{rge[0]:g}) have been excluded.")


def _early_na(warn):
    return bool(warn.value & 4)


def phen(x, dates, h, frequency="16-days", rge=None, fast=True, threads=0):
    """Reference curve (npphen::Phen without the plot). Returns (days, values).

    If npphen would return rep(NA, n) early, values is all-NaN.
    """
    x = _d(x); doy = _doy(dates); r = _rge(rge)
    if doy.size != x.size:
        raise ValueError("N of dates and files do not match")
    f = _freq(frequency)
    out = _np.empty(_NGS[f]); st = _ct.c_int(0); w = _ct.c_int(0)
    _lib.npp_phen(_p(x), _p(doy), _i(x.size), _i(_h(h)), _i(f), _p(r), _i(1), _i(fast),
                  _i(threads), _p(out), _ct.byref(st), _ct.byref(w))
    _check(st, w, r)
    return select_dgs(frequency), out


def extreme_anom(x, dates, h, refp, anop, rge, output="both", rfd=0.9, fast=True, threads=0):
    """npphen::ExtremeAnom. refp/anop are 1-based index vectors, as in R.

    Returns a dict with 'anomalies' and/or 'rfd' (output "both", "anomalies", "rfd"),
    or 'clean' (anomalies with rfd below the threshold set to NaN).
    """
    x = _d(x); doy = _doy(dates); r = _rge(rge)
    refp = _np.asarray(refp); anop = _np.asarray(anop)
    if doy.size != x.size:
        raise ValueError("N of dates and files do not match")
    if output not in _OUTPUTS:
        raise ValueError("Invalid output. Must be 'both', 'anomalies', 'rfd' or 'clean'")
    if refp.min() >= refp.max() or anop.min() > anop.max():
        raise ValueError("for refp or anop, lower value > upper value")
    alen = int(anop.max() - anop.min() + 1)
    out = _np.empty(2 * alen); ol = _ct.c_int(0); st = _ct.c_int(0); w = _ct.c_int(0)
    _lib.npp_extreme_anom(_p(x), _p(doy), _i(x.size), _i(_h(h)),
                          _ia([refp.min(), refp.max(), refp.size]),
                          _ia([anop.min(), anop.max(), anop.size]), _p(r),
                          _i(_OUTPUTS.index(output)), _ct.byref(_ct.c_double(rfd)), _i(fast),
                          _i(threads), _p(out), _ct.byref(ol), _ct.byref(st), _ct.byref(w))
    _check(st, w, r)
    v = out[:ol.value]
    if output == "both":
        return {"anomalies": v[:alen], "rfd": v[alen:]}
    return {output: v}


def phen_kplot(x, dates, h, rge, fast=True, threads=0):
    """Data behind npphen::PhenKplot: (maxy[365], cumdens[365, 500]) or None when
    npphen would return rep(NA, 365) without plotting. Value axis is
    numpy.linspace(rge[0], rge[1], 500)."""
    x = _d(x); doy = _doy(dates); r = _rge(rge)
    maxy = _np.empty(365); cum = _np.empty(365 * 500)
    na = _ct.c_int(0); st = _ct.c_int(0); w = _ct.c_int(0)
    _lib.npp_phen_kplot(_p(x), _p(doy), _i(x.size), _i(_h(h)), _p(r), _i(fast), _i(threads),
                        _p(maxy), _p(cum), _ct.byref(na), _ct.byref(st), _ct.byref(w))
    _check(st, w, r)
    if na.value:
        return None
    return maxy, cum.reshape(500, 365).T


def _stack(X):
    X = _np.asarray(X, dtype=_np.float64)
    shape = X.shape[1:]
    return _np.ascontiguousarray(X.reshape(X.shape[0], -1)), shape


def phen_map(X, dates, h, frequency="16-days", rge=None, threads=0, fast=True):
    """PhenMap over an array X of shape (time, ...). Returns (days, out) with out of
    shape (n_days, ...). threads=0 uses all cores."""
    Xs, shape = _stack(X); nt, nc = Xs.shape
    doy = _doy(dates); r = _rge(rge); f = _freq(frequency)
    if doy.size != nt:
        raise ValueError("N of dates and files do not match")
    out = _np.empty(_NGS[f] * nc); st = _ct.c_int(0); cell = _ct.c_int(-1)
    _lib.npp_phen_map(_p(Xs), _i(nc), _i(nt), _p(doy), _i(_h(h)), _i(f), _p(r), _i(threads),
                      _i(fast), _p(out), _ct.byref(st), _ct.byref(cell))
    if st.value:
        raise NpphenError(f"cell {cell.value}: {_lib.npp_errmsg(st.value).decode()}")
    return select_dgs(frequency), out.reshape((_NGS[f],) + shape)


def extreme_ano_map(X, dates, h, refp, anop, rge, output="both", rfd=0.9, threads=0,
                    fast=True):
    """ExtremeAnoMap over an array X of shape (time, ...). Output layers follow
    npphen: for "both", anomalies then rfd (2*len(anop) layers)."""
    Xs, shape = _stack(X); nt, nc = Xs.shape
    doy = _doy(dates); r = _rge(rge)
    refp = _np.asarray(refp); anop = _np.asarray(anop)
    if output not in _OUTPUTS:
        raise ValueError("Invalid output. Must be 'both', 'anomalies', 'rfd' or 'clean'")
    if output == "clean" and rfd * 100 == 0:
        raise ValueError("For output = clean, rfd should be a value between 0 - 0.99")
    alen = int(anop.max() - anop.min() + 1)
    nout = 2 * alen if output == "both" else alen
    out = _np.empty(nout * nc); st = _ct.c_int(0); cell = _ct.c_int(-1)
    _lib.npp_extreme_ano_map(_p(Xs), _i(nc), _i(nt), _p(doy), _i(_h(h)),
                             _ia([refp.min(), refp.max(), refp.size]),
                             _ia([anop.min(), anop.max(), anop.size]), _p(r),
                             _i(_OUTPUTS.index(output)), _ct.byref(_ct.c_double(rfd)),
                             _i(threads), _i(fast), _p(out), _ct.byref(st), _ct.byref(cell))
    if st.value:
        raise NpphenError(f"cell {cell.value}: {_lib.npp_errmsg(st.value).decode()}")
    return out.reshape((nout,) + shape)


def hpi(x):
    """ks::Hpi for an (n, 2) array (no NaN). Returns the 2x2 bandwidth matrix."""
    x = _np.asarray(x, dtype=_np.float64)
    a, b = _d(x[:, 0]), _d(x[:, 1])
    H = _np.empty(4); st = _ct.c_int(0)
    _lib.npp_hpi(_p(a), _p(b), _i(a.size), _p(H), _ct.byref(st))
    _check(st)
    return H.reshape(2, 2).T


def kde(x, H, rge, fast=False, threads=1):
    """ks::kde(x, H, xmin=c(1, lo), xmax=c(365, hi), gridsize=c(365, 500))$estimate."""
    x = _np.asarray(x, dtype=_np.float64)
    a, b = _d(x[:, 0]), _d(x[:, 1]); r = _rge(rge)
    Hc = _d(_np.asarray(H, dtype=_np.float64).T.ravel())
    est = _np.empty(365 * 500); st = _ct.c_int(0); w = _ct.c_int(0)
    _lib.npp_kde(_p(a), _p(b), _i(a.size), _p(Hc), _p(r), _i(fast), _i(threads), _p(est),
                 _ct.byref(st), _ct.byref(w))
    _check(st, w, r)
    return est.reshape(500, 365).T

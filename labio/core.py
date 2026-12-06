"""Local, zero-GUI parsers for wet-lab instrument exports.

Turns vendor exports into deterministic JSON summaries without opening proprietary desktop GUIs:
  - ``prism``: GraphPad Prism ``.prism`` (ZIP container of JSON sheets + CSV tables)
  - ``melt``:  Roche LightCycler 96 ``-dF/dT`` melt ``.txt`` (UTF-16-LE) -> parabolic trough ``Tm``
  - ``hplc``:  Shimadzu LabSolutions PDA peak tables (UTF-16-LE) -> within-run conversion share
  - ``trace``: Shimadzu full chromatogram trace + LLS-SNIP baseline correction + MAD S/N peak picker
  - ``emf``:   Shimadzu/Word binary Windows ``.emf`` vector figures -> calibrated sample curves

Honesty guardrails (``flag, never fabricate``):
  - ``.prism`` (Prism 9+) is a ``PK`` ZIP archive whose dataset titles may be strings or ``{"string": ...}`` objects.
  - LightCycler ``-dF/dT`` exports define unfolding ``Tm`` at the derivative **trough** (minimum), not the argmax.
  - HPLC absolute peak areas vary with injection volume unless normalized to an internal standard; ``integrate``
    and ``hplc`` report within-run area share (``pct``) for cross-sample comparison.
  - Binary ``.emf`` records (``POLYLINE16``/``POLYGON16`` + ``EXTTEXTOUTW``) have downward-growing Y coordinates
    (smallest median Y = topmost stacked trace ``data1``).
"""
from __future__ import annotations

import codecs
import csv
import json
import os
import re
import struct
import tempfile
import zipfile

import numpy as np


def _trapz(y: np.ndarray, x: np.ndarray) -> float:
    fn = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return float(fn(y, x))


def _read_utf16(fn: str) -> str:
    try:
        with open(fn, encoding="utf-16") as fh:
            return fh.read().replace("\r\n", "\n")
    except Exception:
        with open(fn, encoding="utf-8", errors="replace") as fh:
            return fh.read().replace("\r\n", "\n")


def _avail_channels(fn: str, section: str = "Peak Table") -> list[int]:
    pat = r"\[Peak Table\(PDA-Ch(\d)\)\]" if section == "Peak Table" else r"\[PDA Multi Chromatogram\(Ch(\d)\)\]"
    return sorted({int(m) for m in re.findall(pat, _read_utf16(fn))})


def _resolve_ch(fn: str, ch: int | str | None, section: str = "Peak Table") -> tuple[int, list[int]]:
    avail = _avail_channels(fn, section)
    if ch in (None, "auto", "Auto"):
        use = avail[0] if avail else 1
    elif int(ch) in avail:
        use = int(ch)
    else:
        use = avail[0] if avail else int(ch)
    return use, avail


# ---------- GraphPad Prism (.prism = ZIP of JSON + CSV) ----------

def prism_tables(path: str) -> list[dict]:
    out = []
    with zipfile.ZipFile(path) as z:
        names = set(z.namelist())

        def jload(n: str):
            try:
                return json.loads(z.read(n))
            except Exception:
                return None

        def title_of(t):
            return t.get("string") if isinstance(t, dict) else t

        for n in sorted(names):
            if re.match(r"data/sheets/[^/]+/sheet\.json$", n):
                sh = jload(n)
                if not sh or "table" not in sh:
                    continue
                tuid = sh["table"]["uid"]
                csvn = f"data/tables/{tuid}/data.csv"
                if csvn not in names:
                    continue
                rows = [
                    r for r in csv.reader(z.read(csvn).decode("utf-8", "replace").splitlines())
                    if r and any(cell != "" for cell in r)
                ]
                ncol = max((len(r) for r in rows), default=0)
                cols = [
                    [(float(r[i]) if i < len(r) and r[i] not in ("", "nan") else None) for r in rows]
                    for i in range(ncol)
                ]
                xuid = sh["table"].get("xDataSet")
                dsets = sh["table"].get("dataSets", [])

                def dtitle(uid: str | None):
                    if not uid:
                        return None
                    d = jload(f"data/sets/{uid}.json") or {}
                    return title_of(d.get("title"))

                titles = (["(X) " + (dtitle(xuid) or "X")] if xuid else []) + [dtitle(u) or u[:8] for u in dsets]
                while len(titles) < ncol:
                    titles.append(f"col{len(titles)}")
                out.append({
                    "title": title_of(sh.get("title")),
                    "columns": titles[:ncol],
                    "n_rows": len(rows),
                    "n_cols": ncol,
                    "data": cols,
                })
    return out


# ---------- Roche LightCycler 96 melt (-dF/dT) ----------

def melt_tm(fn: str, lo: float = 35.0, hi: float = 65.0) -> tuple[float, float, int] | None:
    rows = [r.split("\t") for r in _read_utf16(fn).strip().split("\n")]
    if len(rows) < 2:
        return None
    temps = [float(x) for x in rows[0][1:]]
    wells = []
    for r in rows[1:]:
        if len(r) < 2:
            continue
        try:
            wells.append([float(x) for x in r[1:1 + len(temps)]])
        except ValueError:
            continue
    if not wells:
        return None
    v = np.asarray(wells[0], dtype=float)
    idx = [i for i, t in enumerate(temps) if lo <= t <= hi]
    if not idx:
        return None
    j = min(idx, key=lambda i: v[i])
    if 0 < j < len(temps) - 1:
        x0, x1, x2 = temps[j - 1], temps[j], temps[j + 1]
        y0, y1, y2 = v[j - 1], v[j], v[j + 1]
        d = y0 - 2 * y1 + y2
        tm = x1 - 0.5 * (x2 - x0) * (y2 - y0) / (2 * d) if d else x1
    else:
        tm = temps[j]
    return round(float(tm), 2), float(v[j]), len(wells)


# ---------- Shimadzu LabSolutions HPLC ----------

def hplc_peaks(fn: str, ch: int = 1) -> list[tuple[float, float, float]]:
    txt = _read_utf16(fn)
    m = re.search(r"\[Peak Table\(PDA-Ch%d\)\](.*?)(\n\[|\Z)" % ch, txt, re.S)
    out = []
    if m:
        for ln in m.group(1).split("\n"):
            f = ln.split("\t")
            if re.match(r"^\d+$", f[0].strip()) and len(f) > 5:
                out.append((float(f[1]), float(f[4]), float(f[5])))
    return out


def hplc_conversion(fn: str, ch: int = 1, sub_rt: float = 16.3, win: float = 0.7, prod_lo: float = 3.0) -> dict | None:
    pk = hplc_peaks(fn, ch)
    if not pk:
        return None
    sub = sum(a for r, a, _ in pk if abs(r - sub_rt) <= win)
    prod = sum(a for r, a, _ in pk if prod_lo <= r < (sub_rt - win))
    tot = sub + prod
    if tot == 0:
        return None
    return {
        "conv_pct": round(100 * prod / tot, 1),
        "sub_area": round(sub),
        "prod_area": round(prod),
        "peaks": [(round(r, 2), round(a)) for r, a, _ in pk],
    }


def snip_baseline(y, niter: int = 70) -> np.ndarray:
    """Iterative LLS-SNIP (Statistics-sensitive Non-linear Iterative Peak-clipping) baseline."""
    arr = np.asarray(y, dtype=float)
    ymin = float(arr.min())
    v = np.log(np.log(np.sqrt(np.clip(arr - ymin, 0.0, None) + 1.0) + 1.0) + 1.0)
    for p in range(1, niter + 1):
        if 2 * p >= len(v):
            break
        v = v.copy()
        v[p:-p] = np.minimum(v[p:-p], (v[:-2 * p] + v[2 * p:]) / 2.0)
    return (np.exp(np.exp(v) - 1.0) - 1.0) ** 2 + ymin


def hplc_trace(fn: str, ch: int = 1, baseline: bool = False) -> tuple[np.ndarray, np.ndarray] | None:
    txt = _read_utf16(fn)
    m = (
        re.search(r"\[PDA Multi Chromatogram\(Ch%d\)\](.*?)(\n\[|\Z)" % ch, txt, re.S)
        or re.search(r"\[LC Chromatogram\(.*?Ch%d.*?\)\](.*?)(\n\[|\Z)" % ch, txt, re.S)
    )
    if not m:
        return None
    interval = start = mult = None
    data = []
    for ln in m.group(1).split("\n"):
        f = ln.split("\t")
        k = f[0].strip()
        if k.startswith("Interval"):
            interval = float(f[1])
        elif k.startswith("Start Time"):
            start = float(f[1])
        elif k.startswith("Intensity Multiplier"):
            mult = float(f[1])
        elif re.match(r"^-?\d+(\.\d+)?$", k):
            data.append(float(f[-1]))
    if not data or interval is None or start is None:
        return None
    mult = mult or 1.0
    t = np.array([start + i * interval / 60000.0 for i in range(len(data))], dtype=float)
    y = np.array(data, dtype=float) * mult
    if baseline:
        y = np.clip(y - snip_baseline(y), 0.0, None)
    return t, y


# ---------- Binary Windows EMF vector chromatograms ----------

def emf_chromatograms(fn: str, t_offset: float = 0.0) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Recover baseline-corrected sample curves directly from binary EMF records without a GUI renderer."""
    with open(fn, "rb") as fh:
        b = fh.read()
    off = 0
    polys = []
    texts = []
    while off + 8 <= len(b):
        typ, size = struct.unpack_from("<II", b, off)
        if size < 8 or off + size > len(b):
            break
        if typ in (86, 87):  # EMR_POLYGON16 / EMR_POLYLINE16
            c = struct.unpack_from("<I", b, off + 8 + 16)[0]
            if 8 + 16 + 4 + 4 * c <= size and c > 1:
                pts = struct.unpack_from("<%dh" % (2 * c), b, off + 8 + 16 + 4)
                polys.append((c, np.array(pts[0::2], dtype=float), np.array(pts[1::2], dtype=float)))
        elif typ == 84:  # EMR_EXTTEXTOUTW
            try:
                ptl = struct.unpack_from("<2i", b, off + 8 + 16 + 12)
                nch, offs = struct.unpack_from("<II", b, off + 8 + 16 + 12 + 8)
                s_dec = b[off + offs: off + offs + 2 * nch].decode("utf-16-le", "replace")
                texts.append((ptl[0], ptl[1], s_dec))
            except Exception:
                pass
        off += size
    xt = sorted((x, float(s)) for x, y, s in texts if re.match(r"^\d+\.\d$", s.strip()) and y > 4000)
    if len(xt) < 2 or xt[-1][0] == xt[0][0]:
        return {}
    (x0, t0), (x1, t1) = xt[0], xt[-1]
    slope = (t1 - t0) / (x1 - x0)
    leg = {
        int(m.group(1)): m.group(2)
        for _, _, s in texts
        if ".lcd" in s
        for m in [re.search(r"(\d+):([\w\-]+)\.lcd", s)]
        if m
    }
    n_samples = len(leg)
    if n_samples == 0:
        return {}
    big = sorted(((c, xs, ys) for c, xs, ys in polys if c >= 50), key=lambda p: -p[0])[:n_samples]
    big = sorted(big, key=lambda p: float(np.median(p[2])))  # smallest median-y = topmost trace
    out = {}
    nums = sorted(leg.keys())
    for i, (_, xs, ys) in enumerate(big):
        o = np.argsort(xs)
        xs, ys = xs[o], ys[o]
        t = t0 + (xs - x0) * slope + t_offset
        inten = np.clip(np.median(ys) - ys, 0.0, None)
        if i < len(nums):
            out[leg[nums[i]]] = (t, inten)
    return out


# ---------- JSON-safe summary wrappers ----------

def _peaks(t, y, thr: float = 0.10, gap: float = 0.5, t_lo: float = 2.0, t_hi: float | None = None, min_snr: float = 6.0):
    t_arr = np.asarray(t, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    if y_arr.size == 0:
        return []
    hi = float(t_arr.max()) if t_hi is None else t_hi
    m = (t_arr >= t_lo) & (t_arr <= hi)
    if not m.any() or y_arr[m].max() <= 0:
        return []
    ref = float(y_arr[m].max())
    noise = 1.4826 * float(np.median(np.abs(y_arr[m] - np.median(y_arr[m])))) + 1e-9
    height_thr = max(thr * ref, min_snr * noise)
    k = 5
    ys = np.convolve(y_arr, np.ones(k) / k, mode="same")
    dt = max(float(t_arr[1] - t_arr[0]) if len(t_arr) > 1 else 1.0, 1e-6)
    half = max(2, int(0.5 / dt))
    out = []
    for i in range(2, len(y_arr) - 2):
        if not (t_lo <= t_arr[i] <= hi):
            continue
        if not (ys[i] > height_thr and ys[i] >= ys[i - 1] and ys[i] > ys[i + 1] and ys[i] > ys[i - 2] and ys[i] > ys[i + 2]):
            continue
        lf = ys[max(0, i - half)]
        rf = ys[min(len(ys) - 1, i + half)]
        if ys[i] - 0.5 * (lf + rf) < 0.5 * height_thr:
            continue
        rt = round(float(t_arr[i]), 2)
        if not out or rt - out[-1][0] > gap:
            out.append((rt, round(float(y_arr[i] / ref), 3)))
    return out


def prism(path: str) -> dict:
    if not os.path.exists(path):
        return {"ok": False, "error": f"prism file not found: {path}"}
    ts = prism_tables(path)
    return {
        "ok": True,
        "n_sheets": len(ts),
        "sheets": [
            {
                "title": s["title"],
                "columns": s["columns"],
                "n_rows": s["n_rows"],
                "n_cols": s["n_cols"],
                "data": s["data"] if s["n_rows"] * s["n_cols"] <= 400 else "omitted(>400 cells)",
            }
            for s in ts
        ],
    }


def melt(paths: str | list[str], lo: float = 35.0, hi: float = 65.0) -> dict:
    if isinstance(paths, str):
        paths = (
            sorted(os.path.join(paths, f) for f in os.listdir(paths) if f.endswith(".txt"))
            if os.path.isdir(paths)
            else [paths]
        )
    out = []
    for p in paths:
        try:
            r = melt_tm(p, lo, hi)
            out.append(
                {"file": os.path.basename(p), "tm_c": r[0], "trough_depth": round(r[1], 6), "n_well": r[2]}
                if r
                else {"file": os.path.basename(p), "error": "no melt curve"}
            )
        except Exception as e:
            out.append({"file": os.path.basename(p), "error": str(e)})
    return {"ok": True, "unit": "Tm = trough(min) of -dF/dT in [%g,%g] C" % (lo, hi), "results": out}


def hplc(paths: str | list[str], ch: int | str = "auto", sub_rt: float = 16.3, win: float = 0.7) -> dict:
    if isinstance(paths, str):
        paths = (
            sorted(os.path.join(paths, f) for f in os.listdir(paths) if f.endswith(".txt"))
            if os.path.isdir(paths)
            else [paths]
        )
    out = []
    for p in paths:
        try:
            use, avail = _resolve_ch(p, ch, "Peak Table")
            c = hplc_conversion(p, use, sub_rt, win)
            row = {"file": os.path.basename(p), "channel": use, "channels_avail": avail}
            row.update(c or {"error": "no peak table on any channel"})
            out.append(row)
        except Exception as e:
            out.append({"file": os.path.basename(p), "error": str(e)})
    return {
        "ok": True,
        "channel": ch,
        "substrate_rt": sub_rt,
        "note": "within-run area share only; absolute peak areas are not comparable across injections without an internal standard",
        "results": out,
    }


def trace(path: str, ch: int | str = "auto", baseline: bool = True) -> dict:
    try:
        use, avail = _resolve_ch(path, ch, "Chromatogram")
        r = hplc_trace(path, use, baseline=baseline)
    except Exception as e:
        return {"ok": False, "file": os.path.basename(path), "error": str(e)}
    if r is None:
        return {"ok": False, "file": os.path.basename(path), "error": "no chromatogram", "channels_avail": avail}
    t, y = r
    return {
        "ok": True,
        "file": os.path.basename(path),
        "channel": use,
        "channels_avail": avail,
        "baseline_flattened": bool(baseline),
        "n_points": int(len(t)),
        "t_min": round(float(t[0]), 2),
        "t_max": round(float(t[-1]), 2),
        "peaks_rt_relheight": _peaks(t, y),
    }


def emf(path: str, t_offset: float = 0.0) -> dict:
    try:
        d = emf_chromatograms(path, t_offset=t_offset)
    except Exception as e:
        return {"ok": False, "file": os.path.basename(path), "error": str(e)}
    samples = [
        {"sample": s, "n_points": int(len(t)), "peaks_rt_relheight": _peaks(t, y)}
        for s, (t, y) in d.items()
    ]
    return {
        "ok": True,
        "file": os.path.basename(path),
        "n_samples": len(samples),
        "note": (
            "Baseline-corrected curves parsed directly from binary EMF records; verify stacked trace "
            "order against a known control peak pattern and pass t_offset if tick labels are left-anchored."
        ),
        "samples": samples,
    }


def integrate(sources: str | list[str], windows: list[list], ch: int | str = "auto", baseline: bool = True) -> dict:
    """Integrate retention-time windows across Shimadzu .txt traces and/or .emf vector figures."""
    W = [(str(w[0]), float(w[1]), float(w[2])) for w in windows]
    rows = []

    def add(sample: str, t: np.ndarray, y: np.ndarray) -> None:
        t_arr = np.asarray(t, dtype=float)
        y_arr = np.clip(np.asarray(y, dtype=float), 0.0, None)
        areas = {}
        for name, lo, hi in W:
            m = (t_arr >= lo) & (t_arr <= hi)
            areas[name] = _trapz(y_arr[m], t_arr[m]) if int(m.sum()) > 1 else 0.0
        tot = sum(areas.values()) or 1.0
        rows.append({
            "sample": sample,
            "area": {k: round(v, 1) for k, v in areas.items()},
            "pct": {k: round(100 * v / tot, 1) for k, v in areas.items()},
        })

    for s in (sources if isinstance(sources, (list, tuple)) else [sources]):
        try:
            if s.lower().endswith(".emf"):
                for samp, (t, y) in emf_chromatograms(s).items():
                    add(f"{os.path.basename(s)}::{samp}", t, y)
            else:
                use, _ = _resolve_ch(s, ch, "Chromatogram")
                r = hplc_trace(s, use, baseline=baseline)
                if r:
                    add(os.path.basename(s), *r)
                else:
                    rows.append({"sample": os.path.basename(s), "error": "no chromatogram"})
        except Exception as e:
            rows.append({"sample": os.path.basename(s), "error": str(e)})
    return {
        "ok": True,
        "windows": [w[0] for w in W],
        "note": (
            "area = trapezoid integral on baseline-corrected trace; pct = within-sample share of listed "
            "windows (injection-volume-independent -> compare pct across runs unless an internal standard is included)."
        ),
        "comparison": rows,
    }


def _smoke() -> list[tuple[str, bool, object]]:
    checks = []

    def ck(label: str, fn):
        try:
            r = fn()
            checks.append((label, True, r))
        except Exception as e:
            checks.append((label, False, repr(e)))

    def _snip_ok():
        n = 300
        i = np.arange(n)
        ramp = np.linspace(0.0, 5.0, n)
        y = ramp + 3.0 * np.exp(-((i - 150) ** 2) / 40.0)
        base = snip_baseline(y)
        corr = y - base
        assert len(base) == n
        assert base[280] > base[20] + 1.0
        assert corr[150] > corr[20] + 1.0
        return True

    def _integrate_ok():
        t = np.linspace(0.0, 20.0, 800)
        y = 1000.0 * (np.exp(-((t - 5.0) ** 2) / 0.1) + 0.5 * np.exp(-((t - 15.0) ** 2) / 0.1))
        lines = [
            "[PDA Multi Chromatogram(Ch2)]",
            "Interval(msec)\t1500",
            "Start Time(min)\t0.000",
            "Intensity Multiplier\t1",
        ] + ["%d\t%.3f" % (idx, val) for idx, val in enumerate(y)]
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "smoke_trace.txt")
            with codecs.open(p, "w", "utf-16") as fh:
                fh.write("\r\n".join(lines))
            r = integrate([p], [["prod", 4.0, 6.0], ["sub", 14.0, 16.0]])
            pct = r["comparison"][0]["pct"]
            assert pct["prod"] > pct["sub"] and abs(pct["prod"] + pct["sub"] - 100.0) < 1.0
        return True

    ck("snip_baseline flattens drifting gradient ramp", _snip_ok)
    ck("integrate auto-detects PDA channel and computes within-run %", _integrate_ok)
    ck("missing file degrades gracefully to JSON error", lambda: json.dumps(hplc(["/no/such/file.txt"])) and True)
    return checks

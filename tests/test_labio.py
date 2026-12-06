from __future__ import annotations

import codecs
import json
import struct
import zipfile
from pathlib import Path

import numpy as np

from labio import emf, hplc, integrate, melt, prism, snip_baseline, trace


def test_prism_zip_archive_string_and_dict_titles(tmp_path: Path):
    p = tmp_path / "demo.prism"
    with zipfile.ZipFile(p, "w") as z:
        z.writestr(
            "data/sheets/sh1/sheet.json",
            json.dumps({
                "title": {"string": "MichaelisMenten"},
                "table": {"uid": "t1", "xDataSet": "ds_x", "dataSets": ["ds_y1", "ds_y2"]},
            }),
        )
        z.writestr("data/sets/ds_x.json", json.dumps({"title": "[S] (uM)"}))
        z.writestr("data/sets/ds_y1.json", json.dumps({"title": {"string": "WT"}}))
        z.writestr("data/sets/ds_y2.json", json.dumps({"title": "Mutant_A"}))
        z.writestr("data/tables/t1/data.csv", "10,0.45,1.12\n50,1.62,3.85\n200,2.41,5.60\n")

    res = prism(str(p))
    assert res["ok"] and res["n_sheets"] == 1
    sh = res["sheets"][0]
    assert sh["title"] == "MichaelisMenten"
    assert sh["columns"] == ["(X) [S] (uM)", "WT", "Mutant_A"]
    assert sh["n_rows"] == 3 and sh["data"][0] == [10.0, 50.0, 200.0]


def test_lightcycler_melt_parabolic_trough_ignores_edge_argmax(tmp_path: Path):
    temps = np.linspace(25.0, 85.0, 241)
    # True unfolding trough at 54.35 C, plus a positive edge spike at 82 C
    true_tm = 54.35
    curve = -3.2 * np.exp(-((temps - true_tm) ** 2) / 6.5) + 4.5 * np.exp(-((temps - 82.0) ** 2) / 1.5)
    txt_p = tmp_path / "melt.txt"
    header = "Well\t" + "\t".join(f"{t:.2f}" for t in temps)
    row = "A1\t" + "\t".join(f"{v:.5f}" for v in curve)
    with codecs.open(str(txt_p), "w", "utf-16") as fh:
        fh.write(header + "\r\n" + row + "\r\n")

    res = melt(str(txt_p), lo=35.0, hi=75.0)
    assert res["ok"]
    tm_est = res["results"][0]["tm_c"]
    assert abs(tm_est - true_tm) <= 0.05


def test_shimadzu_hplc_peaks_trace_snip_and_integrate(tmp_path: Path):
    t = np.linspace(0.0, 20.0, 801)
    drift = 40.0 * (t / 20.0) ** 1.4
    # Product peak at 4.8 min (area 2x), substrate peak at 14.4 min (area 1x)
    y_sig = 600.0 * np.exp(-((t - 4.8) ** 2) / 0.08) + 300.0 * np.exp(-((t - 14.4) ** 2) / 0.08)
    y_raw = drift + y_sig

    lines = [
        "[Peak Table(PDA-Ch2)]",
        "Peak#\tR.Time\tI.Time\tF.Time\tArea\tHeight",
        "1\t4.800\t4.300\t5.300\t240000\t600",
        "2\t14.400\t13.900\t14.900\t120000\t300",
        "",
        "[PDA Multi Chromatogram(Ch2)]",
        "Interval(msec)\t1500",
        "Start Time(min)\t0.000",
        "Intensity Multiplier\t1",
    ] + [f"{i}\t{v:.4f}" for i, v in enumerate(y_raw)]

    fn = tmp_path / "run_ch2.txt"
    with codecs.open(str(fn), "w", "utf-16") as fh:
        fh.write("\r\n".join(lines))

    hp = hplc(str(fn), ch="auto", sub_rt=14.4, win=0.7)
    assert hp["ok"] and abs(hp["results"][0]["conv_pct"] - 66.7) <= 0.2

    tr = trace(str(fn), ch="auto", baseline=True)
    assert tr["ok"] and tr["channel"] == 2
    rts = [rt for rt, _ in tr["peaks_rt_relheight"]]
    assert any(abs(rt - 4.8) < 0.15 for rt in rts)
    assert any(abs(rt - 14.4) < 0.15 for rt in rts)

    integ = integrate([str(fn)], [["product", 4.2, 5.4], ["substrate", 13.8, 15.0]])
    pct = integ["comparison"][0]["pct"]
    assert abs(pct["product"] - 66.7) <= 1.2 and abs(pct["product"] + pct["substrate"] - 100.0) <= 0.2

    base = snip_baseline(y_raw)
    # Raw drift at t=8..11 min is ~14..20 mAU; SNIP reduces residual baseline to < 6 mAU (<1% of peak)
    assert float(np.max(np.abs((y_raw - base)[(t > 8.0) & (t < 11.0)]))) < 6.5


def _pack_exttextoutw(x: int, y: int, text: str) -> bytes:
    s_bytes = text.encode("utf-16-le")
    nch = len(text)
    # Record layout expected by emf_chromatograms:
    # 0..8: typ(84), size
    # 8..24: rclBounds (16B)
    # 24..36: iGraphicsMode, exScale, eyScale (12B)
    # 36..44: ptlReference (x, y as <2i)
    # 44..52: nChars, offString (<II)
    off_str = 76
    raw_len = off_str + len(s_bytes)
    pad = (4 - (raw_len % 4)) % 4
    size = raw_len + pad
    buf = bytearray(size)
    struct.pack_into("<II", buf, 0, 84, size)
    struct.pack_into("<2i", buf, 36, x, y)
    struct.pack_into("<II", buf, 44, nch, off_str)
    buf[off_str: off_str + len(s_bytes)] = s_bytes
    return bytes(buf)


def _pack_polyline16(xs: np.ndarray, ys: np.ndarray) -> bytes:
    c = len(xs)
    size = 8 + 16 + 4 + 4 * c
    buf = bytearray(size)
    struct.pack_into("<II", buf, 0, 87, size)
    struct.pack_into("<I", buf, 24, c)
    pts = []
    for x, y in zip(xs, ys):
        pts.extend([int(round(x)), int(round(y))])
    struct.pack_into("<%dh" % (2 * c), buf, 28, *pts)
    return bytes(buf)


def test_binary_emf_vector_chromatogram_recovery(tmp_path: Path):
    # X ticks: x=1000 -> 0.0 min, x=5000 -> 20.0 min (y=4500 > 4000)
    recs = [
        _pack_exttextoutw(1000, 4500, "0.0"),
        _pack_exttextoutw(5000, 4500, "20.0"),
        _pack_exttextoutw(1200, 500, "1:WT_rxn.lcd"),
        _pack_exttextoutw(1200, 700, "2:NC_boil.lcd"),
    ]
    xs = np.linspace(1000, 5000, 200)
    t = (xs - 1000.0) / 200.0  # 0..20 min
    # EMF y grows downward: top trace (data 1 = WT_rxn) has baseline y=1500, peak dips to y=900 at 6.0 min & 14.0 min
    y_top = 1500.0 - 600.0 * np.exp(-((t - 6.0) ** 2) / 0.15) - 300.0 * np.exp(-((t - 14.0) ** 2) / 0.15)
    # Bottom trace (data 2 = NC_boil) has baseline y=3200, substrate-only peak at 14.0 min
    y_bot = 3200.0 - 700.0 * np.exp(-((t - 14.0) ** 2) / 0.15)
    # Write out of order in file to verify median-Y top-to-bottom sorting!
    recs.append(_pack_polyline16(xs, y_bot))
    recs.append(_pack_polyline16(xs, y_top))

    emf_p = tmp_path / "stacked.emf"
    emf_p.write_bytes(b"".join(recs))

    res = emf(str(emf_p))
    assert res["ok"] and res["n_samples"] == 2
    by_name = {s["sample"]: s["peaks_rt_relheight"] for s in res["samples"]}
    assert len(by_name["WT_rxn"]) == 2
    assert len(by_name["NC_boil"]) == 1
    assert abs(by_name["NC_boil"][0][0] - 14.0) < 0.25

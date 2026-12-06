"""Pure-stdlib SVG figure generator for SNIP chromatogram baseline correction and DSF melt curves."""
from __future__ import annotations

from pathlib import Path


def render_labio_svg(
    t_min: list[float],
    y_raw: list[float],
    y_base: list[float],
    temps_c: list[float],
    dfdt_apo: list[float],
    dfdt_holo: list[float],
    tm_apo: float,
    tm_holo: float,
) -> str:
    w, h = 840, 340
    p = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
        f'font-family="Helvetica, Arial, sans-serif" font-size="11.5">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="22" y="26" font-size="14.5" font-weight="bold" fill="#1f2937">'
        "labio: Zero-GUI Instrument Parsing — LLS-SNIP HPLC Baseline &amp; LightCycler DSF Melt</text>",
    ]

    # Panel A: HPLC chromatogram + SNIP baseline (x: 58..405, y: 64..276)
    ax0, ax1, ay0, ay1 = 58.0, 405.0, 64.0, 276.0
    tmin, tmax = min(t_min), max(t_min)
    ymin, ymax = 0.0, max(y_raw) * 1.08

    def sxa(t: float) -> float:
        return ax0 + (t - tmin) / max(1e-9, tmax - tmin) * (ax1 - ax0)

    def sya(v: float) -> float:
        return ay1 - (v - ymin) / max(1e-9, ymax - ymin) * (ay1 - ay0)

    p.append(f'<text x="{ax0:.1f}" y="50" font-size="12" font-weight="bold" fill="#374151">A. Shimadzu PDA trace + LLS-SNIP baseline</text>')
    # Highlight integration windows
    for wlo, whi, lbl in ((4.2, 5.8, "Product"), (13.6, 15.2, "Substrate")):
        p.append(
            f'<rect x="{sxa(wlo):.1f}" y="{ay0:.1f}" width="{sxa(whi) - sxa(wlo):.1f}" '
            f'height="{ay1 - ay0:.1f}" fill="#ecfeff" opacity="0.8"/>'
        )
        p.append(f'<text x="{(sxa(wlo) + sxa(whi)) / 2:.1f}" y="{ay0 + 14:.1f}" text-anchor="middle" font-size="9.5" fill="#0e7490">{lbl}</text>')

    p.append(f'<line x1="{ax0:.1f}" y1="{ay1:.1f}" x2="{ax1:.1f}" y2="{ay1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    p.append(f'<line x1="{ax0:.1f}" y1="{ay0:.1f}" x2="{ax0:.1f}" y2="{ay1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    for tv in (0, 5, 10, 15, 20):
        p.append(f'<text x="{sxa(tv):.1f}" y="{ay1 + 16:.1f}" text-anchor="middle" fill="#6b7280">{tv}</text>')
    p.append(f'<text x="{(ax0 + ax1) / 2:.1f}" y="{ay1 + 34:.1f}" text-anchor="middle" fill="#374151">Retention time (min)</text>')
    p.append(f'<text x="18" y="{(ay0 + ay1) / 2:.1f}" text-anchor="middle" fill="#374151" transform="rotate(-90 18 {(ay0 + ay1) / 2:.1f})">Absorbance (mAU)</text>')

    pts_raw = " ".join(f"{sxa(t):.1f},{sya(v):.1f}" for t, v in zip(t_min[::2], y_raw[::2]))
    pts_base = " ".join(f"{sxa(t):.1f},{sya(v):.1f}" for t, v in zip(t_min[::2], y_base[::2]))
    pts_corr = " ".join(f"{sxa(t):.1f},{sya(max(0.0, r - b)):.1f}" for t, r, b in zip(t_min[::2], y_raw[::2], y_base[::2]))
    p.append(f'<polyline fill="none" stroke="#94a3b8" stroke-width="1.6" points="{pts_raw}"/>')
    p.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="5,3" points="{pts_base}"/>')
    p.append(f'<polyline fill="none" stroke="#0f766e" stroke-width="2.2" points="{pts_corr}"/>')

    p.append(f'<line x1="{ax0 + 12:.1f}" y1="{ay0 + 26:.1f}" x2="{ax0 + 30:.1f}" y2="{ay0 + 26:.1f}" stroke="#94a3b8" stroke-width="1.8"/>')
    p.append(f'<text x="{ax0 + 35:.1f}" y="{ay0 + 30:.1f}" font-size="10" fill="#475569">Raw drifting trace</text>')
    p.append(f'<line x1="{ax0 + 12:.1f}" y1="{ay0 + 41:.1f}" x2="{ax0 + 30:.1f}" y2="{ay0 + 41:.1f}" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="5,3"/>')
    p.append(f'<text x="{ax0 + 35:.1f}" y="{ay0 + 45:.1f}" font-size="10" fill="#b91c1c">SNIP baseline</text>')
    p.append(f'<line x1="{ax0 + 12:.1f}" y1="{ay0 + 56:.1f}" x2="{ax0 + 30:.1f}" y2="{ay0 + 56:.1f}" stroke="#0f766e" stroke-width="2.2"/>')
    p.append(f'<text x="{ax0 + 35:.1f}" y="{ay0 + 60:.1f}" font-size="10" fill="#0f766e">Flattened (66.7% conv.)</text>')

    # Panel B: LightCycler -dF/dT melt curve (x: 475..815, y: 64..276)
    bx0, bx1, by0, by1 = 475.0, 815.0, 64.0, 276.0
    cmin, cmax = min(temps_c), max(temps_c)
    vmin = min(min(dfdt_apo), min(dfdt_holo)) * 1.12
    vmax = max(max(dfdt_apo), max(dfdt_holo)) * 1.15

    def sxb(c: float) -> float:
        return bx0 + (c - cmin) / max(1e-9, cmax - cmin) * (bx1 - bx0)

    def syb(v: float) -> float:
        return by1 - (v - vmin) / max(1e-9, vmax - vmin) * (by1 - by0)

    p.append(f'<text x="{bx0:.1f}" y="50" font-size="12" font-weight="bold" fill="#374151">B. LightCycler 96 −dF/dT trough Tm</text>')
    p.append(f'<line x1="{bx0:.1f}" y1="{by1:.1f}" x2="{bx1:.1f}" y2="{by1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    p.append(f'<line x1="{bx0:.1f}" y1="{by0:.1f}" x2="{bx0:.1f}" y2="{by1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    p.append(f'<line x1="{bx0:.1f}" y1="{syb(0.0):.1f}" x2="{bx1:.1f}" y2="{syb(0.0):.1f}" stroke="#e5e7eb" stroke-dasharray="3,3"/>')
    for cv in (30, 40, 50, 60, 70, 80):
        if cmin <= cv <= cmax:
            p.append(f'<text x="{sxb(cv):.1f}" y="{by1 + 16:.1f}" text-anchor="middle" fill="#6b7280">{cv}</text>')
    p.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="{by1 + 34:.1f}" text-anchor="middle" fill="#374151">Temperature (°C)</text>')
    p.append(f'<text x="{bx0 - 26:.1f}" y="{(by0 + by1) / 2:.1f}" text-anchor="middle" fill="#374151" transform="rotate(-90 {bx0 - 26:.1f} {(by0 + by1) / 2:.1f})">−dF/dT (rel. units)</text>')

    pts_apo = " ".join(f"{sxb(c):.1f},{syb(v):.1f}" for c, v in zip(temps_c, dfdt_apo))
    pts_holo = " ".join(f"{sxb(c):.1f},{syb(v):.1f}" for c, v in zip(temps_c, dfdt_holo))
    p.append(f'<polyline fill="none" stroke="#64748b" stroke-width="2.1" points="{pts_apo}"/>')
    p.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.4" points="{pts_holo}"/>')

    for tm, col, lbl, dy in ((tm_apo, "#475569", f"Apo Tm = {tm_apo:.2f} °C", -8.0), (tm_holo, "#1d4ed8", f"+Ligand Tm = {tm_holo:.2f} °C", 14.0)):
        xx = sxb(tm)
        p.append(f'<line x1="{xx:.1f}" y1="{by0 + 10:.1f}" x2="{xx:.1f}" y2="{by1:.1f}" stroke="{col}" stroke-width="1.2" stroke-dasharray="4,3"/>')
        p.append(f'<text x="{xx + 5:.1f}" y="{by1 - 24 + dy:.1f}" font-size="10.5" font-weight="bold" fill="{col}">{lbl}</text>')

    p.append('<text x="22" y="328" font-size="10.5" fill="#6b7280">Generated offline by labio · UTF-16-LE vendor exports, .prism ZIP archives &amp; binary Windows EMF vector figures</text>')
    p.append("</svg>\n")
    return "\n".join(p)


def write_labio_svg(
    out_path: str | Path,
    t_min: list[float],
    y_raw: list[float],
    y_base: list[float],
    temps_c: list[float],
    dfdt_apo: list[float],
    dfdt_holo: list[float],
    tm_apo: float,
    tm_holo: float,
) -> Path:
    path = Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        render_labio_svg(t_min, y_raw, y_base, temps_c, dfdt_apo, dfdt_holo, tm_apo, tm_holo),
        encoding="utf-8",
    )
    return path

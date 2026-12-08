# labio

[![ci](https://github.com/polyketide/labio/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/labio/actions/workflows/ci.yml)

Local, **zero-GUI parsers for wet-lab instrument exports** (`numpy` + Python stdlib, zero network calls):

- **GraphPad Prism (`.prism`)**: reads Prism 9+ `PK` ZIP containers (`data/sheets/*/sheet.json` + `data/tables/*/data.csv` + `data/sets/*.json`) directly without opening Prism or requiring legacy `.pzfx` XML export.
- **Roche LightCycler 96 DSF (`-dF/dT` `.txt`)**: decodes UTF-16-LE exports and extracts sub-grid parabolic unfolding $T_m$ at the **derivative trough** (minimum) inside `[lo, hi] °C` rather than getting fooled by high-temperature edge spikes.
- **Shimadzu LabSolutions HPLC (`.txt`)**: parses multi-channel PDA peak tables and full chromatograms (`UTF-16-LE`), applies iterative **LLS-SNIP** baseline flattening (`snip_baseline`), picks peaks above a robust MAD signal-to-noise floor, and integrates retention-time windows (`integrate`) into injection-independent within-run percentages.
- **Windows EMF vector chromatograms (`.emf`)**: parses binary `EMR_POLYLINE16` / `EMR_POLYGON16` polylines and `EMR_EXTTEXTOUTW` UTF-16-LE axis/legend records on macOS/Linux without any GDI/LibreOffice renderer, ordering stacked traces from top to bottom.

![LLS-SNIP baseline flattening and LightCycler -dF/dT melt extraction](examples/snip_and_melt.svg)

*Generated offline by `labio.plot.write_labio_svg()`.*

## Quick Demo (Input → Command → Output)

| Step | Clickable sample file(s) | Format & contents |
| :--- | :--- | :--- |
| **Input** | [`examples/demo/demo_hplc_ch1.txt`](examples/demo/demo_hplc_ch1.txt) · [`examples/demo/demo_melt_curve.txt`](examples/demo/demo_melt_curve.txt) | Shimadzu LabSolutions PDA ASCII chromatogram export & LightCycler `-dF/dT` thermal-shift curve (`WT` vs stabilized variant) |
| **Runner** | [`examples/demo/run_demo.sh`](examples/demo/run_demo.sh) | Reproducible zero-GUI parser pipeline |
| **Output** | [`examples/demo/hplc_trace_output.json`](examples/demo/hplc_trace_output.json) · [`examples/demo/melt_tm_output.json`](examples/demo/melt_tm_output.json) | LLS-SNIP baseline-corrected HPLC peaks (`MAD S/N`) and parabolic trough `Tm` (`54.4 °C` → `61.8 °C`, ignoring `82.5 °C` edge spike) |

```bash
labio trace examples/demo/demo_hplc_ch1.txt > examples/demo/hplc_trace_output.json
labio melt --lo 35 --hi 75 examples/demo/demo_melt_curve.txt > examples/demo/melt_tm_output.json
```

![labio CLI terminal run screenshot](examples/demo/terminal_demo.png)

## Install & verify

```bash
pip install git+https://github.com/polyketide/labio
labio --selftest
```

## CLI & Python usage

```bash
# 1. Extract parabolic trough Tm from LightCycler 96 -dF/dT export
labio melt run01_melt.txt --lo 35 --hi 75

# 2. Integrate product & substrate windows across Shimadzu .txt and/or .emf traces
labio integrate sample_wt.txt sample_mut.txt \
  --window product 4.2 5.8 \
  --window substrate 13.6 15.2

# 3. Extract data sheets from a GraphPad Prism 9/10 .prism archive
labio prism kinetics.prism
```

```python
from labio import emf, integrate, melt, prism, snip_baseline, trace

tables = prism("assay.prism")
tm_summary = melt("dsf_plate.txt", lo=35.0, hi=75.0)
comp = integrate(["wt.txt", "var1.txt"], [["product", 4.2, 5.8], ["substrate", 13.6, 15.2]])
```

## License

MIT. See [LICENSE](LICENSE).

# Stripline fabrication tolerances vs 802.3dj COM: code

Companion code for the preprint *"Which Stripline Fabrication Tolerances Move the 802.3dj Channel
Operating Margin? A Sobol Sensitivity Study at 212.5 Gb/s PAM4"*. Python 3.12 with `numpy`, `scipy`,
`matplotlib`, `scikit-rf`, `openpyxl`, plus SiCoPR (open-source port of the IEEE 802.3 COM reference
code, v1.3.0) for COM. Modules marked *(from paper 2)* are copied from the author's stripline FEXT study
(https://github.com/Melihakbulut221/stripline-fext-com) and `mtl.py` from the fiber-weave study
(https://github.com/Melihakbulut221/fiber-weave-com); paths were made local.

| File | What it does |
|---|---|
| `kesit_nu.py` | 2-D finite-volume solver on a non-uniform tensor grid whose break points move with the geometry (fixed cell counts, so outputs are smooth in the inputs); uniaxial permittivity, exact capacitance sensitivities |
| `yigin_nu.py` | Stack-up (core, prepreg, resin fill, resin-rich layer), three edge-coupled pairs with trapezoidal traces; per-unit-length tables, Wheeler incremental-inductance resistance |
| `kanal_nu.py` | Stack + length -> victim THRU and two FEXT four-port networks |
| `girdiler.py` | The ten tolerance inputs, x in [-1, 1] -> physical stack (resin content as a latent variable) |
| `uq.py` | Input laws (normal3 / uniform), Latin hypercube, Legendre PCE with LOO, centred Saltelli/Jansen Sobol and group indices |
| `is_listesi.py`, `com_is.py` | Job lists (3 contexts x 144 samples + nominal/near-nominal) and the COM runner |
| `analiz.py` | Surrogates, Sobol indices, bootstrap intervals, H5 regressions -> `results/analiz.json` |
| `koseler.py` | Worst/best vertices of the tolerance box vs surrogate quantiles (H4) and the corner COM jobs |
| `v_saltelli_il.py` | Direct Saltelli estimate on the full model for IL at 53 GHz (H6) |
| `v_ishigami.py`, `z_kontrol.py` | Checks: Ishigami function, impedance spread |
| `h6_ayrim.py` | H6 decomposition: same estimator on the surrogate over the identical design (exploratory) |
| `aralik.py` | Indices with narrowed roughness / loss-tangent ranges (exploratory) |
| `sayilar.py` | Numbers and tables for the paper |
| `fig_*.py` | Figures |
| `coklu.py`, `com_kos2.py`, `fext_metrik.py`, `tf_deney.py`, `kanal.py`, `yigin.py`, `kesit_an.py`, `is_listesi2.py`, `tarama_delta.py` | *(from paper 2)* multiconductor line, SiCoPR wrapper, Task Force channel cascade |

File names are Turkish (the author's working language); comments and outputs are English.

## Reproduce

```bash
python -m venv .venv && .venv/bin/pip install numpy scipy matplotlib scikit-rf openpyxl
git clone https://github.com/tbermen/SiCoPR && .venv/bin/pip install -e SiCoPR      # COM engine (v1.3.0 used)
export COM_CONFIG=$PWD/SiCoPR/examples/akinwale_CR_22dB_VendorX/config_com_dj_200G_CAKR_178_PKGA_06_2_2025__Case1.xlsx
export COM_PYTHON=$PWD/.venv/bin/python
# context T2 needs the public IEEE 802.3dj contribution akinwale_3dj_01_2311 (VendorX CR channel):
export TF_DIR=/path/to/akinwale_3dj_01_2311
.venv/bin/python v_ishigami.py                       # estimator check (seconds)
.venv/bin/python is_listesi.py                       # 441 jobs -> ../sonuclar/isler/ana.json
.venv/bin/python com_is.py ../sonuclar/isler/ana.json 8   # COM campaign (many hours, single-threaded SiCoPR)
.venv/bin/python analiz.py 200 && .venv/bin/python koseler.py
.venv/bin/python com_is.py ../sonuclar/isler/koseler.json 6 && .venv/bin/python koseler.py check
```

Scripts read and write `../sonuclar/` relative to `code/`; the released results are in `results/`.

Code: BSD-3-Clause. Data and figures: CC BY 4.0.

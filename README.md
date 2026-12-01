# Which stripline fabrication tolerances move the 802.3dj COM?

**A Sobol sensitivity study at 212.5 Gb/s PAM4** — preprint, code and data.

Hasan Melih Akbulut, independent researcher, 1 December 2026.

- Paper (PDF): [`paper/stripline_tolerance_com_preprint.pdf`](paper/stripline_tolerance_com_preprint.pdf) · landing page: <https://melihakbulut221.github.io/stripline-tolerance-com/>
- Code: [`code/`](code/) (Python; see [`code/README.md`](code/README.md) to reproduce)
- Results: [`results/`](results/) (every COM run as JSON, surrogate and Sobol analysis, sweeps, job lists)
- Hypotheses written before the COM runs, with the deviation log and final outcomes (Turkish): [`notes/`](notes/)

## What it does

A fabricator guarantees a differential impedance, but behind it sit about ten physical tolerances. This
study propagates ten of them — etch bias, undercut, copper thickness, core and prepreg thickness, prepreg
resin content (a latent variable moving thickness, Dk and Df together), Dk and Df lots, foil roughness —
through a field-solved three-pair stripline cross-section (non-uniform grid that deforms smoothly with the
geometry) and the exact six-conductor line to the IEEE 802.3dj channel operating margin, computed with
SiCoPR, an open-source port of the COM reference code. Three channels: a bare 4-in and 12-in trace and a
2-in trace appended to an 802.3dj Task Force cable channel; 144 Latin-hypercube samples each, polynomial
chaos surrogates, Sobol indices with bootstrap intervals.

## Main findings

- COM moves little: one standard deviation of 0.03–0.12 dB while the differential impedance spreads by ±2.4 Ω;
  equaliser steps of up to 0.1 dB make COM a rough function (in the 4-in trace about half of its variance).
- The etch bias, the main source of impedance spread, carries under 1 % of the COM variance of the bare traces but
  is a leading input once the trace joins a full Task Force channel. The impedance corners alone move COM by ≤0.04 dB.
- Foil roughness leads with a wide assumed range (±30 %); with a range equivalent to a published measurement
  (±12.6 %), core and copper thickness, resin content and prepreg permittivity lead in the bare traces.
- In this KR configuration bare-trace COM peaks near 8 in (8.73 dB at 2 in, 9.48 dB at 8 in, 7.91 dB at 16 in),
  so on shorter traces added loss raises COM and the worst-case direction flips.
- Worst-case corners (run with SiCoPR) lie 11–13 standard deviations below the mean COM but only 0.26–1.1 dB below
  the 0.1 % quantile.
- Impedance plus insertion loss explain 38–85 % of the COM variance; they miss the crosstalk part in the 12-in trace.
- Five of six hypotheses written before the runs failed; all are reported in the paper.

The study is computational (no measurements, one stack-up, one COM configuration); see the Limitations
section of the paper.

## Cite

```bibtex
@misc{akbulut2026stripltol,
  author       = {Akbulut, Hasan Melih},
  title        = {Which Stripline Fabrication Tolerances Move the 802.3dj Channel Operating Margin? {A} {Sobol} Sensitivity Study at 212.5 {Gb/s} {PAM4}},
  year         = {2026},
  month        = dec,
  howpublished = {Preprint},
  url          = {https://melihakbulut221.github.io/stripline-tolerance-com/}
}
```

## Licence

Code: BSD-3-Clause. Paper, figures and results: CC BY 4.0.

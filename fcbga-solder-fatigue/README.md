# FCBGA solder fatigue: C4 bumps and BGA balls under JEDEC thermal cycling (Abaqus)

A simplified finite-element study of a processor-style flip-chip BGA on a PCB under JEDEC JESD22-A104
condition G (−40 ↔ 125 °C). The model predicts warpage and the fatigue life of both solder levels
(C4 bumps and BGA balls). A scripted sweep then ranks the design levers and gives one design rule.
Project 2 of a packaging-reliability portfolio. Project 1 is the SiC power-module study (die attach under power cycling).

**Status:** W1 (parametric geometry + elastic checks) is scripted. It has not been run in Abaqus yet.

![W1 geometry](figures/w1_geometry_preview.png)

## Model (W1)

- 2D plane strain, half symmetry, section along the package diagonal (largest DNP).
- Si die 10 × 10 × 0.75 mm, 50 × 50 C4 bumps at 200 µm (outer 3 meshed, rest homogenised), underfill with fillet,
  35 × 35 × 1.0 mm organic substrate, 34 × 34 SAC305 balls at 1.0 mm pitch on Cu pads, 1.6 mm FR-4 PCB.
  Optional Cu lid with TIM1 and adhesive ring (`geometry.lid.enabled`).
- All inputs are in [`model/params.json`](model/params.json). [`docs/dev_log.md`](docs/dev_log.md) has the run steps and the log.

## Repository layout

```
model/
  params.json               geometry, materials, mesh, loads
  fc_geometry.py            geometry builder (plain Python, shared by all scripts)
  hand_calc.py              W1 DNP shear hand calc
  beam_check.py             W1 bilayer beam-theory curvature
  fc_w1_geometry_elastic.py W1 Abaqus model (full / bilayer_die / bilayer_lid / free_expansion)
tools/
  preview_geometry.py       draws the geometry from params.json (no Abaqus)
figures/                    geometry previews
docs/dev_log.md             week-by-week log
```

## Reproduce (W1)

```bash
python tools/preview_geometry.py
cd model
python hand_calc.py
python beam_check.py
abaqus cae noGUI=fc_w1_geometry_elastic.py -- params.json free_expansion
abaqus cae noGUI=fc_w1_geometry_elastic.py -- params.json bilayer_die
abaqus cae noGUI=fc_w1_geometry_elastic.py -- params.json bilayer_lid
abaqus cae noGUI=fc_w1_geometry_elastic.py -- params.json full
```

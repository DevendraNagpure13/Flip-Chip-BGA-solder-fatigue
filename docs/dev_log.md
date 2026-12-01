# Flip-chip BGA: C4 and BGA solder fatigue under JEDEC thermal cycling (simplified Abaqus study)

Processor-style FCBGA (bare die, optional lid) on a PCB, 2D plane-strain section with half
symmetry, cut along the package diagonal. Goal: warpage and the fatigue life of both solder
levels (C4 bumps and BGA balls) under JEDEC JESD22-A104 condition G (−40 ↔ 125 °C), a scripted
sweep of the design levers, and one design rule. Project 2 of the portfolio; it reuses the
scripting of the SiC power-module project.

| Week | Deliverable | Validation check |
|---|---|---|
| W1 | Parametric 2D geometry generator + elastic uniform-ΔT run | Die/substrate warpage vs Timoshenko; corner-ball shear vs DNP hand calc; free expansion |
| W2 | Viscoplastic SAC305, Tg-dependent underfill, JEDEC −40/125 °C profile | Single-element creep rate vs Garofalo; hysteresis loop stabilises |
| W3 | Submodels of the critical BGA ball and C4 bump; 3D eighth-symmetry anchor runs | Submodel boundary vs global; mesh convergence of averaged ΔW |
| W4 | Life: Darveaux + Syed energy + creep-strain; test-to-field factor | FE life ratio for two profiles vs Norris-Landzberg |
| W5 | Parameter sweep (~16 cases + lid cases) | Trends vs published FCBGA studies |
| W6 | Repo, figures, 2-page report, design rule, slides | |

## W1: files

| File | What it does | Needs Abaqus |
|---|---|---|
| `model/params.json` | every dimension, material, mesh and load setting | |
| `model/fc_geometry.py` | builds the geometry from params.json (regions, joints, mesh seeds). Shared by every script below | no |
| `model/hand_calc.py` | DNP shear hand calc for every ball and the corner C4 bump | no |
| `model/beam_check.py` | Timoshenko/plane-strain beam curvature for the two bilayer checks | no |
| `model/fc_w1_geometry_elastic.py` | the Abaqus model: 4 modes (full, bilayer_die, bilayer_lid, free_expansion) | yes |
| `tools/preview_geometry.py` | draws the geometry from params.json to `figures/w1_geometry_preview*.png` | no |

Every dimension the sweep will change is a parameter: die size and thickness, bump count / pitch /
diameter / height / number meshed explicitly, underfill on/off and fillet size, substrate size,
thickness and CTE, ball count / pitch / diameter / pad / standoff, Cu pads on/off, PCB thickness
and overhang, cut (diagonal or edge row), and the lid switch with all its dimensions.

## W1: how to run

On the Windows machine: `D:/Semiconductor/fcbga-solder-fatigue/model/`, params.json next to the scripts.
The Abaqus script builds every path from its own folder, so it runs from any working directory.

1. Look at the geometry first (any Python 3 with matplotlib):
   ```
   python tools/preview_geometry.py          # bare die
   python tools/preview_geometry.py --lid    # lid switched on
   ```
2. Hand calculations (any Python 3):
   ```
   cd model
   python hand_calc.py
   python beam_check.py
   ```
3. Validation runs, cheapest first. Each writes `w1_results_<mode>.json`:
   ```
   abaqus cae noGUI=fc_w1_geometry_elastic.py -- params.json free_expansion
   abaqus cae noGUI=fc_w1_geometry_elastic.py -- params.json bilayer_die
   abaqus cae noGUI=fc_w1_geometry_elastic.py -- params.json bilayer_lid
   ```
4. Real run:
   ```
   abaqus cae noGUI=fc_w1_geometry_elastic.py -- params.json full
   ```
   Then open `W1_full.odb` in Viewer and look at the deformed shape (scale ×20) and S12 in the balls.
   Repeat once with `"lid": {"enabled": true}` to check the lid geometry meshes (results are not used until W5).

Without `-- params.json <mode>` the script uses `w1.mode` from params.json (needed for File › Run Script inside CAE).

## Assumptions (W1)

- Units SI (m, Pa); temperatures in °C. Plane strain, half symmetry about the package centre.
- **Diagonal cut**: every plan-view position (die, substrate, PCB, joint centres, fillet, lid) is scaled
  by √2; diameters, pad widths and thicknesses are not. `"cut": "edge_row"` switches to an edge-row section.
- In 2D each row of joints is a solder *wall*, so absolute strains and lives are pessimistic: compare designs as ratios.
- Perfect bonding everywhere (shared nodes); no solder mask, no Cu traces in the substrate.
- Elastic, temperature-independent materials. Substrate and PCB isotropic (`use_orthotropic` switches
  to the transversely isotropic `ortho` blocks already in params.json). Underfill below Tg.
- Stress free at 25 °C, uniform ΔT = −100 K (elastic, so the sign only flips the results).
- C4 layer: only the outer 3 bumps are meshed; the rest is one homogenised layer (`C4_HOMOG`: 3D bump area
  fraction 0.196, Voigt E and ν, stiffness-weighted α → 16.3 GPa, 24.6 ppm/K). It only sets the stiffness away
  from the critical bumps; W3 submodels the corner bump.
- BGA ball = barrel through the 0.5 mm pad edges with a 0.6 mm maximum diameter; with 35 µm Cu pads the
  solder height is 0.45 − 2 × 0.035 = 0.38 mm.
- All substrate, PCB, underfill, TIM and adhesive values are **placeholders** from typical datasheet ranges.
  Each has a `_source` note in params.json; replace them with real data before W5.

## W1: geometry and mesh notes

- Built like the SiC model: separate parts merged with `keepIntersections=ON`, so the layers share nodes.
- Each layer is pre-split into columns at the joint edges it touches, so almost every face is a 4-sided
  structured block. The substrate is split into two halves (upper columns follow the die/bump features,
  lower columns follow the balls) so features above and below do not cut each other's columns.
- The underfill between the explicit bumps is one rectangle: the merge with the bump barrels cuts it into
  the pieces between bumps. The die is split at the fillet height so the fillet does not add a vertex to a die face.
- Joint contact faces get a fixed element count (`n_ball_x`, `n_c4_x`), joint sides `n_ball_y`, `n_c4_y`;
  every vertical edge gets the element count of its layer. Faces that cannot be structured (the fillet
  triangle, substrate faces where the two column sets meet) get a free quad-dominated mesh (CPE3 where needed).
  The script prints how many faces went each way and the node/element/triangle counts.
- If meshing fails, the script retries with a free mesh everywhere and says so. If a face matches no region
  it stops and prints its location (it means fc_geometry and the merged CAE geometry disagree).

## W1: expected values (from the hand calcs, before any FE run)

**Bilayer curvature** (`python beam_check.py`, ΔT = −100 K, 35 mm strip):

| Check | Beam theory | Target |
|---|---|---|
| bilayer_die: Si 0.75 mm on substrate 1.0 mm | κ = 1.46656 m⁻¹, edge deflection 224.6 µm (centre bows up) | FE within 1–2 % |
| bilayer_lid: Cu lid 1.5 mm on substrate 1.0 mm | κ = −0.02513 m⁻¹, edge deflection −3.8 µm | FE within 1–2 %, see note |

The lid and the substrate have the same CTE (17 ppm/K) in the placeholder data, so the lid bilayer curvature comes only
from the Poisson terms of plane strain and is tiny. It still checks the lid geometry and section, but a relative error on it
is sensitive. If it is off by more than a few %, compare the edge deflection in µm instead.

**Free expansion** (Cu everywhere, ΔT = −100 K): S11, S22, S12 ≈ 0 everywhere; S33 = −Eα ΔT = +204 MPa
everywhere (plane strain holds ε_z = 0, so S33 is not zero and von Mises is not zero: this is expected);
U1 = (1+ν) α ΔT x. The script prints `passed`.

**DNP shear** (`python hand_calc.py`, plane-strain α' = (1+ν)α, which is what the 2D model sees):

| Joint | DNP | Global formula Δα·ΔT·DNP/h | 2-zone (die + substrate locked under the die) |
|---|---|---|---|
| BALL_05 (die shadow, last ball under the die) | 6.36 mm | −0.49 % | 2.07 % |
| BALL_06 (first ball outside the die) | 7.78 mm | −0.59 % | 2.25 % (worst) |
| BALL_17 (corner) | 23.33 mm | −1.78 % | 1.06 % |
| C4_25 (corner bump), **no underfill** | 6.93 mm | −17.3 % | |

The classic global formula makes the corner ball worst. The 2-zone estimate, where the die locks the substrate
to an effective 6.8 ppm/K under the die, reverses the sign and makes the balls around the die edge worst.
The FE result decides between them. That is the first real finding of the project and the reason the plan
tracks both the corner and the die-shadow ball. The FE shear should be the same order as the 2-zone values and lower
(package and board bending relieve some of the mismatch). The no-underfill corner bump number (17 %) shows why
underfill is used: it is far beyond what SAC survives for more than a few cycles.

## W1 result

_Not run yet. Fill in after the Abaqus runs:_

| Check | FE | Reference | Error |
|---|---|---|---|
| free_expansion: max \|S11, S22, S12\| / (EαΔT) | | 0 | |
| bilayer_die curvature | | 1.46656 m⁻¹ | |
| bilayer_lid curvature | | −0.02513 m⁻¹ | |
| full: BALL_05 / BALL_06 / BALL_17 γ | | 2.07 / 2.25 / 1.06 % (2-zone) | FE/hand |
| full: nodes, elements, triangles | | | |

Also record: package, die and PCB warpage (µm), the worst ball in the FE, the max von Mises per part
(peaks at bi-material corners are singular, use them only to compare designs), and the merge + mesh time.

# Slip superlattices: mock slides, parts 1 and 2

Mock slides for "Slip superlattices: bending the rules of moiré" (CTCP, NYCU, Wednesday 9 December 2026, 14:30–15:30): the opening, part 1 (introduction, with frames on flat moiré bands and on why relaxation matters for the bands) and part 2 (moiré gives bending: a membrane Peierls–Nabarro theory). The plan for the whole talk is `claude/talk_slip_superlattices_plan.md` in the project.

## Repository

| Folder | Contents |
|---|---|
| `talk.tex`, `textext_noto_sans.tex` | the talk (svgbeamer) and the TexText preamble of its equations |
| `slides/` | the slides, one Inkscape SVG per subslide, a folder per part |
| `figures/` | the figures the slides embed |
| `tools/` | the Python generators (`suspended_figure.py`: the free-standing phase diagram from MoireRelaxBuckling's `studies/Suspended-TBG`): `svgkit.py` (drawing helpers, TexText equations), `figures.py`, `slides.py` (opening and part 1), `slides2.py` (part 2), `flat_bands_figure.py` (the flat-band figure from the output of `bm/bm_flat_bands.jl`); `slip_mechanism_figure.tex`, the TikZ source of the slip figure; `data/gamma_cut.csv`, the stacking energy of bilayer graphene along AA–AB–SP–BA–AA, from `gamma_cut.jl` (MoireRelaxBuckling) |
| `bm/` | the Bistritzer–MacDonald continuum model in Julia (`BMContinuum.jl`) and the script that computes the flat-band figure's data with checks (`bm_flat_bands.jl`) |

To rebuild from the repository root: `python3 tools/figures.py`, then `python3 tools/slides.py` and `python3 tools/slides2.py`. They need Python 3 with Pillow, pdflatex with the `noto-sans` and `mathastext` packages (set `TEXMFHOME` if they are not in your TeX distribution), and Inkscape. A rebuild overwrites the slides, so edits made in Inkscape belong in the generators or in a copy. The BM data: `julia -t auto bm/bm_flat_bands.jl bm_output`.

## Files

- `talk.tex`
  - your single-source template, with the frames of the opening and parts 1–2;
  - the dividers of parts 3–5, with their frames as commented skeleton lines from the plan;
  - copy `svgbeamer` and `navigation.tex` from another talk folder.
- `slides/`: Inkscape-editable SVGs (160 × 76.4 mm; the title pages 160 × 90 mm). The title, acknowledgments and outline pages are at the top; each part has a folder (`introduction/`, `moire-to-bending/`; `bending-to-moire/` and `outlook/` are next). There are two title pages:
  - `titleslide.svg` (the default): a 3D view of the relaxed bilayer on a lattice of bumps, with a colorbar that names the stackings;
  - `titleslide-maps.svg`: the three slip-moiré maps of your NCKU poster (swap it in at the `\fullslide{titleslide}` line of `talk.tex`).
  - All text is real Noto Sans text.
  - Equations are TexText objects: select one and run TexText to edit its LaTeX (Extensions → Text → TexText).
    - They are set in Noto Sans with the preamble `textext_noto_sans.tex` (standalone class, `noto-sans` and `mathastext`, pdflatex).
    - Put that file next to the preamble you use in TexText, or pick it once in the TexText dialog. TexText looks for a node's preamble by file name in the folder of the preamble you used last.
    - The LaTeX of each equation uses only standard commands (`amsmath`, `\boldsymbol`, `\textcolor[rgb]`), so it also compiles with another preamble; it then takes that preamble's font.
    - Recompiling every equation with your TexText 1.13 (Inkscape 1.2 here) leaves each one where it is, to within 0.001 mm.
  - Each element is a layer, so subslides can be rearranged in the Layers panel.
- `figures/`: the key figures as separate SVGs.
  - `twist_moire.svg`, `mismatch_moire.svg`: the two moiré lattices (top layer black, bottom gray) with the period L. The `_stackings` versions sit on the stacking-energy map with AA, AB and BA written on it, as on your NCKU poster. The twist (6°) and mismatch (10%) are exaggerated so the moiré shows.
  - `energy_bar.svg`: the colorbar of the stacking-energy maps (min to max).
  - `stacking_icons.svg`: AA, AB and BA in black and gray. The bottom layer is drawn wider, so AA shows both layers.
  - `stacking_energy.svg`: bilayer graphene along AA–AB–SP–BA–AA, from the stacking energy in MoireRelaxBuckling (AA 17.6, SP 3.06 meV/cell). The markers carry the map colors.
  - `tilt_flat.svg`, `tilt_bent.svg`: your tilt schematic (tilt_shift_schematic.py), redrawn in the talk's style. It shows the atoms that face each other along the normal and the offset h₀ sin θ.
  - `slip_teaser.svg`, `slip_mechanism.svg`: your TikZ slip figure, now typeset in Noto Sans (converted with Inkscape's PDF import, at true size).
  - `suspended_phases.svg`: the lowest state of free-standing graphene on hBN (the poster's diagram, recomputed) and of twisted bilayer graphene, against the twist angle, for the three box conditions.
    - Computed with MoireRelaxBuckling, `studies/Suspended-TBG`: no substrate, no pretension; for TBG the lowest state over the moiré cell and the 2×1 and √3×√3 supercells.
    - Drawn by `tools/suspended_figure.py` from the study's CSV files.
  - `tbg_flat_bands.svg`: bands of twisted bilayer graphene in the Bistritzer–MacDonald continuum model (one valley), computed with the Julia reference implementation `BMContinuum.jl`.
    - Parameters: w₀ = w₁ = 110 meV (theirs); v_F = 10⁶ m/s and a = 0.246 nm (my picks); plane waves with |G| ≤ 4|b| (converged: 3|b| to 6|b| give the same bandwidth to 0.001 meV).
    - Panels: the bands at 2° and at this model's magic angle (0.975°), and the bandwidth of the two central bands against the twist (1.15 meV at the magic angle). The flat bands are crimson, the color of the magic-angle marker.
    - In this rigid model the dispersive bands still touch the flat bands at Γ.
  - `poster_map_substrate.png`, `poster_map_stacking.png`, `poster_map_pmf.png`: the three slip-moiré maps cropped from your NCKU poster at 300 dpi, without their titles and colorbars (`titleslide-maps`).
  - `title_slip_superlattice.png`: 3D view of one relaxed run of the Patterned-Bernal study (`titleslide`).
    - The run is AB bilayer graphene on a triangular lattice of bumps: period 20 nm, 6 Å rms, φ = 0, isotropic box.
    - It shows both layers: the bottom layer (which follows the substrate) in gray, and the top layer colored by the stacking energy and drawn 70% opaque, so that the bottom layer shows through.
    - Heights and the 3.4 Å interlayer distance are both exaggerated 4×.
    - The color scale is fixed, from AB and BA (0) to AA (17.6 meV/cell). The colorbar on the slide names the stackings: AB, BA, SP and AA.
    - The honeycombs (top black, bottom gray, AB stacked) are texture only: their lattice constant is 37× the real one.

## To fill in

The dashed boxes need:
- **Literature panels:** the citation sits under each box, and the box says what the panel should show.
- **Your own figures:** rigid vs relaxed stacking maps (soft-side talk), and the buckling maps from the NCKU poster.
- **Photos and logos:** Lucian Covaci, Tse-Ming Chen, NCKU and QFort.

## Style (revised Dec 7)

- **Font:** Noto Sans everywhere, math included. All text is black; no gray text.
- **Citations:** green `#44aa00`, as in your quantum-geometry talk, in the format "A. Author et al., Journal **vol**, page (year)". Each citation is centered under its panel.
- **Boxes:** 0.15 mm lines. Key messages are 3.0 mm, in boxes of one height. Boxes in the same role on a slide have the same width.
- **Stacking:** the stacking-energy map (white to gold) with AA, AB and BA written on it, as on the poster. There are no colors per stacking.
- **Colors:**

  | use | color |
  |---|---|
  | layers | top black, bottom gray `#8c8c8c` |
  | slip and bending | red `#b30000` |
  | moiré period L | crimson `#c0143c` |
  | outline accent | navy `#011f5b` (the poster's) |

- **Outline (new layout):** four numbered parts at 10 pt, with a lot of white space.
  - On the outline slide, every part is shown with a navy-outlined number.
  - On each divider, the current part has a filled navy number, a bold title and a one-line description. The other parts fade to 30%.
  - The parts never move between dividers.
- **Font sizes:**

  | text | size |
  |---|---|
  | key messages | 3.0 mm |
  | body | 2.33 mm |
  | labels | 2.08 mm |
  | small | 1.85 mm |
  | citations | 1.76 mm |
  | outline | 3.4 mm |

`moire-3.svg` has a hidden layer, "teaser: bending?", with the slip figure and "… and bending?". Show it to plant the question early.

## Part 2: where the content comes from

The theory follows your derivations in the project:
- `buckling_mechanisms_reference.tex`: the elastic energy split as H∥ + H_c + H_h; the bending-induced stacking shift; the cost of shifting the stacking; the energy gains.
- `interlayer_curved_substrate.tex`: the stacking measured along the normal, and the rigid-tilt check.

Numbers on the slides, from those derivations:
- **Elastic constants:**
  - graphene: λ + 2μ ≈ 21 eV/Å², κ ≈ 1.5 eV;
  - bending length √(κ_b K∥) ≈ 0.5 Å, against h₀ = 3.4 Å.
- **Cost of shifting the stacking:** bending is cheaper by h₀²/(κ_b K∥) ≈ 40 (G/hBN), for every twist angle.
- **Full model, G/hBN at θ = 0:**
  - −0.78 meV/cell flat;
  - −3.13 meV/cell buckled;
  - ≈ 5 Å peak to peak.
- **TBG:** buckles below θ_c ≈ 2.8° (2.7–2.9°).
- **Domain walls:** ℓ ≈ 4 nm in bilayer graphene.

## References on the slides (DOIs checked)

- Y. Cao et al., Nature 556, 43 (2018), https://doi.org/10.1038/nature26160
- Y. Cao et al., Nature 556, 80 (2018), https://doi.org/10.1038/nature26154
- Y. Tang et al., Nature 579, 353 (2020), https://doi.org/10.1038/s41586-020-2085-3
- E. C. Regan et al., Nature 579, 359 (2020), https://doi.org/10.1038/s41586-020-2092-4
- M. Serlin et al., Science 367, 900 (2020), https://doi.org/10.1126/science.aay5533
- J. Cai et al., Nature 622, 63 (2023), https://doi.org/10.1038/s41586-023-06289-w
- H. Park et al., Nature 622, 74 (2023), https://doi.org/10.1038/s41586-023-06536-0
- Z. Lu et al., Nature 626, 759 (2024), https://doi.org/10.1038/s41586-023-07010-7
- J. S. Alden et al., PNAS 110, 11256 (2013), https://doi.org/10.1073/pnas.1309394110
- H. Yoo et al., Nat. Mater. 18, 448 (2019), https://doi.org/10.1038/s41563-019-0346-z
- R. Bistritzer and A. H. MacDonald, PNAS 108, 12233 (2011), https://doi.org/10.1073/pnas.1108174108
- N. N. T. Nam and M. Koshino, PRB 96, 075311 (2017), https://doi.org/10.1103/PhysRevB.96.075311
- J. Jung et al., Nat. Commun. 6, 6308 (2015), https://doi.org/10.1038/ncomms7308
- C. R. Woods et al., Nat. Phys. 10, 451 (2014), https://doi.org/10.1038/nphys2954
- G. Argentero et al., Nano Lett. 17, 1409 (2017), https://doi.org/10.1021/acs.nanolett.6b04360
- H. Şahin et al., PRB 80, 155453 (2009), https://doi.org/10.1103/PhysRevB.80.155453
- K. N. Kudin et al., PRB 64, 235406 (2001), https://doi.org/10.1103/PhysRevB.64.235406

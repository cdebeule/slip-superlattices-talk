# Slip superlattices: mock slides

Mock slides for "Slip superlattices: bending the rules of moiré" (CTCP, NYCU, Wednesday 9 December 2026, 14:30–15:30): the opening, part 1 (introduction), part 2 (moiré gives bending: a membrane Peierls–Nabarro theory), the opening slide of part 3 (bending gives moiré) and three backup slides. The plan for the whole talk is `claude/talk_slip_superlattices_plan.md` in the project.

## Repository

| Folder | Contents |
|---|---|
| `talk.tex` | the talk (svgbeamer) |
| `textext_preamble.tex` | the packages of your TexText preamble, as the generators compile the equations (written by `svgkit.py`) |
| `slides/` | the slides, one Inkscape SVG per subslide, a folder per part (`introduction/`, `moire-to-bending/`, `bending-to-moire/`, `backup/`) |
| `figures/` | the figures the slides embed (below) |
| `tools/` | the Python generators (below) and `data/`: `gamma_cut.csv` (the stacking energy of bilayer graphene along AA–AB–SP–BA–AA, from `gamma_cut.jl`) and `suspended/phases_{tbg,ghbn}.csv` (the free-standing sweeps of MoireRelaxBuckling's `studies/Suspended-TBG`, 18 shells) |
| `bin/` | `svgbeamer` (the talk for the browser, the PDF and the handout; `svgbeamer -h`) and `pdfshrink` (smaller PDFs: images downsampled with Ghostscript; svgbeamer's `dpi=N` uses it, and it shrinks any other PDF, e.g. `pdfshrink dpi=150 paper.pdf`) |
| `navigation.tex` | keyboard and mouse navigation of the browser version (`talk.tex` inputs it): next and previous, Home and End, blank screen (b or . black, w or , white), and a slide by its number: type 17 or B3 (shift-b, 3) and press Enter |
| `bm/` | the Bistritzer–MacDonald continuum model in Julia (`BMContinuum.jl`) and the script that computes the flat-band figure's data with checks (`bm_flat_bands.jl`) |

The generators in `tools/`:
- `svgkit.py`: drawing helpers and the TexText equations;
- `figures.py`: the vector figures; `flat_bands_figure.py`: the flat-band figure from the output of `bm/bm_flat_bands.jl`;
- `slides.py` (title, acknowledgments, outline, part 1), `slides2.py` (part 2), `slides3.py` (part 3), `slides4.py` (part 4, the outlook), `slides_backup.py` (backup);
- `suspended_maps.py`: the maps and 3D views of the free-standing moirés, from the fields that `studies/Suspended-TBG/Export-Fields.jl` writes; `energetics_figure.py`: their energetics (backup);
- `relaxed_tbg.jl`: the in-plane relaxed TBG of frame 7 (MoireRelax, 0.5°; data in `tools/data/relaxed/`);
- `bumps_fields.jl` and `tunneling_maps.py`: the interlayer tunneling of the relaxed slip superlattice (outlook), from the fields of `studies/Patterned-Bernal`;
- `heterostrain_map.py`: the heterostrain h₀∂_i∂_jh̄ of the same relaxed bilayer on the lattice of nanoholes (part 3), from the same exported fields (no new relaxation): the largest principal value, 2.3 % median and 3.4 % at most, i.e. the moiré periods of a 1.3° to 1.9° twist;
- `paper_panels.py`: the literature panels, cropped from the papers' PDFs (which are not in the repository);
- `patterned_panels.py`: the 1D and 2D maps of the Patterned-Bernal study, from its poster figures; the 2D maps of the lattice of nanoholes are `holes_poster_maps.png` of `Patterned-Bernal-Plot.jl` (until the holes are run: the bumps run turned upside down and rotated by 180°, by the S6 symmetry of Bernal bilayer graphene);
- `slip_mechanism_figure.tex`: the TikZ source of the slip figure;
- `layout_check.py`: the white space above and below the content of every slide in `talk.tex` (corner citations left out), with the slides that break the style's rules flagged; run it after a rebuild: `python3 tools/layout_check.py`.

To rebuild from the repository root: `python3 tools/figures.py`, then `python3 tools/slides.py`, `tools/slides2.py`, `tools/slides3.py`, `tools/slides4.py` and `tools/slides_backup.py` (the computed figures first if their data changed: `tools/heterostrain_map.py`, `tools/tunneling_maps.py`, `tools/energetics_figure.py`). They need Python 3 with Pillow and numpy, pdflatex (amsmath, bm, standalone) and Inkscape. The raster figures are rebuilt separately and need more: `suspended_maps.py` needs matplotlib, scipy and the exported fields; `paper_panels.py` needs the PDFs (`python3 tools/paper_panels.py FOLDER`). A rebuild overwrites the slides, so edits made in Inkscape belong in the generators or in a copy (`slides/titleslide.svg` is the exception, below). The BM data: `julia -t auto bm/bm_flat_bands.jl bm_output`.

## Slides

- Inkscape-editable SVGs, 160 × 80 mm under the 10 mm header of the 16:9 page (160 × 90 mm, as the title pages); there is no footer (Dec 8). The generators lay out in a frame of 76.4 mm (the slides' height with the old footer), which the viewBox centers in the slide (`svgkit.H`, `Y0`). A slide drawn by hand must be 160 × 80 mm. Each element is a layer, so subslides can be rearranged in the Layers panel. All text is real Noto Sans text.
- **Title:** `titleslide.svg` is your edited version (logos, date line); the generator writes `titleslide-generated.svg` and `titleslide-maps.svg` (the three slip-moiré maps of the NCKU poster) and leaves yours alone.
- **Equations** are TexText objects in standard LaTeX (Computer Modern): select one and run TexText to edit it (Extensions → Text → TexText).
  - Each one stores your preamble path, `/home/cdebeule/.config/inkscape/extensions/textext/default_packages.tex`, and uses only its packages (amsmath, amssymb, color, bm).
  - Here they are compiled with the same packages in the standalone class, with a 2 pt border so that no glyph is clipped to the TeX box (`textext_preamble.tex`).
  - Recompiling them with your TexText 1.13 (and that preamble) leaves each one where it is, to within 0.001 mm.
- **Moiré patterns** (`introduction/patterns.svg`): your `introduction-1.svg`, redrawn by `slides.py` (`patterns()`) in Noto Sans on the column grid.
- **Peierls–Nabarro:** the main talk has one slide, the moiré as a generalized Peierls–Nabarro problem (two elastic layers and the stacking energy of their relative displacement, the name of Dai, Xiang and Srolovitz, Nano Lett. 16, 5923 (2016)); the classical picture and the comparison with Frenkel–Kontorova are a backup (`backup/models.svg`).
- **Part 3 opening slide** (`bending-to-moire/question.svg`, rebuilt Dec 8): the coupling equation, centered; 1D: the stripes maps over Ho et al.'s 3D schematic of the corrugated substrate (2021); 2D: the lattice of nanoholes, its maps and the AFM of Hsieh et al. (arXiv:2609.31581) in one row, the AFM with its color bar (−20.5 to 9.5 nm, the colors sampled from the paper's Fig. 4a); the paper's pseudomagnetic mosaic (∼±5 T) and its proposed ruby lattice of localized spins, and the slip superlattice marked as new (not in the paper); the credit to Tse-Ming Chen and Yi-Chun Chen in the top-right corner.
- **Curvature acts as a heterostrain** (`bending-to-moire/heterostrain.svg`, Dec 8, redone with less text): left, a bent bilayer whose layers keep their spacing (the outer one ends at its last atom, short by h₀Δα, the slip); right, the computed heterostrain of the relaxed AB bilayer on the lattice of nanoholes (`heterostrain_map.py`); with slip, φ = φ₀ + u₂ − u₁ + h₀∇h̄ changes as the heterostrain ε_ij = h₀∂_i∂_jh̄; AB to BA when the slope changes by a/(√3h₀) ∼ 0.4; domains when L ≫ ℓ ∼ 6 nm; the box: ε ∼ h₀/R, L ∼ a/ε ∼ aR/h₀. The tilt angle of the mid-surface is α on slide 14 (θ stays the twist angle).
- **Free-standing moirés** (frame 17): the fixed box (clamped), with the moiré cell and the 2×1 and √3×√3 supercells for both systems. `moire-to-bending/suspended-free-*.svg` is the same frame with free contraction; it is kept but not in `talk.tex`.
- **Summary:** a small QR code in the top-right corner to the public in-plane code, github.com/cdebeule/MoireRelax (an advertisement; `slides4.qr_code`, segno, checked to decode).
- **Outlook** (`outlook/`): "electronic theory of deformed bilayer graphene": a real-space sketch of your tight-binding model (sites displaced by u and h, intralayer and interlayer hoppings) beside H_tb; below, intralayer (the continuum limit with the Dirac cones and one pseudogauge field with the internal strain built in, A = (1 − ζ)A_ac) and interlayer tunneling side by side; Vafek and Kang in the bottom-left corner (the title leaves no room in the header). Then "moiré tunneling in a slip superlattice" (panel titles are slide text; the color bar has the height of the panels).
- **Backup** (`backup/`): Peierls–Nabarro or Frenkel–Kontorova (the name of the model); the local stacking of a bent bilayer (plain lines); the cost of a stacking shift (the steps behind frame 15, in two columns); the free-standing moirés for the three box conditions (G/hBN with supercells, G/hBN in the moiré cell alone as on the poster, TBG); graphene on hBN with free edges (the nematic of the poster and the 2×1 smectic, against the clamped state; free edges give a state that depends on the cell, `tools/data/suspended/cells_check.txt`); their energetics (all three boxes; the fixed box is the main slide's; isotropic and free contraction depend on the largest cell allowed); the tunneling of a bent bilayer with the corrected α₁ (no ½) and α₂ (opposite sign), the hopping at a + φ + dẑ, and the comparison with Vafek and Kang's Eq. (15).

## Figures

- `twist_moire.svg`, `mismatch_moire.svg`: the two moiré lattices (top layer black, bottom gray) with an AA site at the center of the hexagon; the `_stackings` versions sit on the stacking-energy map with AA, AB and BA written on it, as on your NCKU poster. x is along the zigzag direction in every figure (Dec 8, 21:08), so the two moirés differ: the mismatch moiré is parallel to its lattices (period 16 mm, AA sites inside the corners, the period L along x, AB above and BA below the center), the twist moiré is turned by 90° from its lattices (period √3R/2 = 17.3 mm, 5.5°, AA sites at the middles of the edges, L along y, BA left and AB right). The relaxed map (`twist_moire_relaxed.svg`) marks the local rotation at every AA (red, twists more) and AB/BA site (blue, untwists).
- `energy_bar.svg`: the colorbar of the stacking-energy maps; `stacking_icons.svg`: AA, AB and BA; `stacking_energy.svg`: bilayer graphene along AA–AB–SP–BA–AA (AA 17.6, SP 3.06 meV/cell).
- `tilt_flat.svg`, `tilt_bent.svg`: your tilt schematic in the talk's style: the atoms that face each other along the normal, the dashed mid-surface h̄ and the offset h₀ sin θ.
- `slip_teaser.svg`, `slip_mechanism.svg`: your TikZ slip figure, in standard LaTeX fonts.
- `tbg_flat_bands.svg`: bands of twisted bilayer graphene in the Bistritzer–MacDonald model (one valley) from `BMContinuum.jl`: w₀ = w₁ = 110 meV, v_F = 10⁶ m/s, a = 0.246 nm, |G| ≤ 4|b|; the bands at 2° and at this model's magic angle (0.975°), and the bandwidth of the two central bands against the twist.
- `title_slip_superlattice.png`: the 3D view of the title slide (Patterned-Bernal, AB bilayer graphene on a lattice of bumps, period 20 nm).
- `suspended/`: the free-standing moirés (MoireRelaxBuckling, `studies/Suspended-TBG`, 18 shells, no substrate or tension).
  - `map_<system>_<θ>_<box>.png`: the mid-surface h̄ over three moiré periods, red up and blue down, each scaled to its own extreme (graphene on hBN seen from the graphene side); `maps.json` holds the extremes, the cells and the AA points drawn as dots.
  - The maps are drawn in the moiré frame (a moiré lattice vector along y); the nematic states of the moiré cell are shown in one of their three equivalent domains. `ghbnsc` is G/hBN with the supercells, `ghbn` the moiré cell alone.
  - `view3d_<system>_<θ>_<box>.png`: 3D views in the title's style (heights and interlayer distance ×5 and ×4, top layer colored by the stacking energy on the linear scale of `energy_bar.svg`; honeycomb textures of lattice constant L/22, twisted or mismatched so that they make the moiré).
  - `energetics.svg`: the energy of each supercell relative to the moiré cell and the rms buckling, against θ, per box.
- `twist_moire_relaxed.svg`: frame 7's relaxed moiré: the relaxed stacking energy of TBG at 0.5° in the frame of `twist_moire_stackings.svg`, with the honeycombs moved by ±u/2.
- `outlook/tunneling_maps.svg`: |T_BA|, |T_AB|, |T_AA| of the relaxed slip superlattice on the lattice of nanoholes (20 nm, 6 Å rms): the bumps registry rotated by 180°, with the interlayer distance of the local stacking (the curvature part of the spacing changes sign from bumps to holes, which S6 does not capture).
- `papers/`: the literature panels (each one's source and figure number in `tools/paper_panels.py`); panel letters are removed.
- `patterned/`: the substrate-height and stacking-energy maps of Patterned-Bernal, 1D (stripes), 2D (bumps, and `holes_maps.png` for the lattice of nanoholes).
- `logos/`: NCKU and QFort (from your title slide), UAntwerp (your acknowledgments file) and TSMC (rendered from your `tsmc.svg`).
- `intro/`: the photos of the moiré-patterns slide, from your `introduction-1.svg` (the parrot and the textile from Wikipedia).
- `poster_map_*.png`: the three slip-moiré maps cropped from your NCKU poster (`titleslide-maps`).

## Notes for future talks (CDB, Dec 8)

- **Text size.** On this 160 mm page, the sizes correspond on a standard 13.33-inch slide to: titles 30 pt, key boxes 17 pt, body 15 pt, labels 13 pt, small text and citations 11 pt. The usual floor for text the audience must read is 18 pt, so labels are hard to read beyond the first rows. Next time: one size up everywhere (key 9, body 8, labels 7 pt; 5 pt only for citations), which means about a third less text per slide.
- **Math.** Keep the LaTeX (Computer Modern) style everywhere; its strokes are thinner than Noto Sans, so never set math below the body size: a line with math is at least body size (7 pt now, 8 pt next time), and a 5–6 pt label that needs math is raised or loses the math.
- **Density.** One figure, one box, about 25 words of other text per main slide; derivations go to the backups.
- **Positions.** One baseline for the first line under the header and two or three heights for the key boxes; `tools/layout_check.py` flags the slides whose top and bottom white space break the rules.
- **Backup index** (idea, not for this talk). Links to B1, B2, ... so that a backup is one click away during questions: either one index slide of clickable thumbnails right after the summary, or a small row of numbered links in the header or a corner of every backup slide (to jump from one backup to another without going back). In the browser version, typing B3 and Enter already does it.
- **Style check** (idea). A check in `tools/build.sh` for any talk: font sizes only the four of the style, colors only those of the palette, no gray text, math never below the body size, and the first line and the boxes at their fixed heights.

## To fill in

- Nothing at the moment.

## Style

- **Fonts:** Noto Sans for text; math in standard LaTeX (Computer Modern), scaled 1.15× to match the text. All text is black; no gray text.
- **Key boxes (yours):** 0.2 mm black line, 2.0 times the text height (Dec 7: shorter), 2.5 mm side padding; pink highlight `#ffd5d5`; gray side remarks `#eaeaea`.
- **Bold:** only headings, the label before a colon (the keyword of a box), and CDB in citations; no bold for emphasis inside sentences, and none on backup slides.
- **Header (Dec 8):** white, the title at the content's left margin (8 mm) sitting on a navy rule, the slide number on its baseline at the right margin; no footer. Backups: a gray band and rule, no "backup:" in their titles, numbered B1, B2, ... (`\backupslides` in `talk.tex`; `\whiteheaderfalse` gives the gray band on every slide).
- **Margins:** the white space at the bottom about that at the top, and at least 4 mm. No "see backup" on slides.
- **Citations:** a single citation goes in the header when the title leaves room (`{\headcite{...}\slide{...}{...}}` in `talk.tex`); otherwise citations sit flush in a corner (`svgkit.CORNER`), stacked. Font sizes are whole points.
- **Citations:** green `#338000`, "A. Author et al., Journal **vol**, page (year)", centered under each panel; your own work with CDB in bold.
- **Stacking:** the stacking-energy map (white to gold) with AA, AB and BA written on it, as on the poster, in one palette everywhere (`svgkit.ENERGY`, Dec 8: a darker upper end, so AA stays visible on a washed-out projector). The 3D views (`tools/suspended_maps.py views`, from the fields kept in `tools/data/suspended/fields`), the slip-superlattice view of the title and summary (`tools/title_figure.py`, fields in `tools/data/title`) and the stacking panels of the patterned maps (`tools/repalette.py`) were remade in it on Dec 8 (21:08); the poster-palette versions are kept in `figures/poster_palette`, `figures/suspended/poster_palette` and `figures/patterned/poster_palette` (`ENERGY_POSTER`, `energy_bar_poster.svg`). The title slide's composite image was swapped for the new one; your original `titleslide.svg` is `figures/poster_palette/titleslide.svg`.
- **Colors:**

  | use | color |
  |---|---|
  | layers | top black, bottom gray `#8c8c8c` |
  | slip and bending | red `#b30000` |
  | moiré period L | crimson `#c0143c` |
  | outline accent | navy `#011f5b` (the poster's) |
  | phases (free-standing) | bending `#c4c4c4`, nematic `#cdb8de`, 2×1 `#bcdcae`, √3×√3 `#79b273`, stripes `#f2d39b`, flat `#f0f0f0` |

- **Font sizes (mm):** key messages 2.8, body 2.33, labels 2.08, small 1.85, citations 1.76, outline 3.4.
- **Outline:** four numbered parts; on each divider the current part has a filled navy number, a bold title and a one-line description, and the others fade to 30%.

## Part 2: where the content comes from

The theory follows your derivations in the project:
- `buckling_mechanisms_reference.tex`: the elastic energy H∥ + H_c + H_h; the bending-induced stacking shift; the cost of shifting the stacking; the energy gains.
- `interlayer_curved_substrate.tex`: the stacking measured along the normal, the rigid-tilt check, and the derivation on the backup slide.

Numbers on the slides:
- **Elastic constants:** graphene λ + 2μ ≈ 21 eV/Å², κ ≈ 1.5 eV.
- **Cost of shifting the stacking (heterobilayer):** in plane E = ½ Σ g² |Δ_g|²/K∥ with K∥ = Σ_l 1/(λ_l + 2μ_l); by bending E = ½ Σ κ_b g² |Δ_g|²/h₀². Bending is cheaper by h₀²/(κ_b K∥) ≈ 40 (G/hBN), for every period.
- **Full model, G/hBN at θ = 0:** −0.78 meV/cell flat, −3.13 meV/cell buckled, ≈ 5 Å peak to peak.
- **Free-standing, fixed box (frame 17):** G/hBN bending 0–3.75°, flat above (no supercell gains); TBG 2×1 0.50–2.70°, √3×√3 2.75–3.45°, flat above. With a 0.05 % pretension: G/hBN bending up to 3.5°; TBG 2×1 up to 2.0°, √3×√3 to 2.35°, flat above.
- **Free contraction (kept for reference):** G/hBN with supercells: bending at 0°, 2×1 0.05–2.85°, bending 2.90–3.80°; in the moiré cell alone: nematic 0.35–2.10°. TBG: stripes (one K mode, period 1.5 L, amplitude set by the cell) 0.50–0.80°, 2×1 0.85–3.40°, √3×√3 3.45–3.55°.
- **Domain walls:** ℓ ≈ 4 nm in bilayer graphene.

## References on the slides (DOIs checked)

- J. Wang and E. Tosatti, PNAS 121, e2418390121 (2024), https://doi.org/10.1073/pnas.2418390121 (read with its SI)
- S. Dai, Y. Xiang, and D. J. Srolovitz, Nano Lett. 16, 5923 (2016), https://doi.org/10.1021/acs.nanolett.6b02870 (read with its SI)
- O. Vafek and J. Kang, PRB 107, 075123 (2023), https://doi.org/10.1103/PhysRevB.107.075123 (read in full, Dec 8, from your PDF; the only citation on the outlook slide)
- R. Bistritzer and A. H. MacDonald, PNAS 108, 12233 (2011), https://doi.org/10.1073/pnas.1108174108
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
- N. N. T. Nam and M. Koshino, PRB 96, 075311 (2017), https://doi.org/10.1103/PhysRevB.96.075311; erratum PRB 101, 099901 (2020), https://doi.org/10.1103/PhysRevB.101.099901
- J. Jung et al., Nat. Commun. 6, 6308 (2015), https://doi.org/10.1038/ncomms7308
- C. R. Woods et al., Nat. Phys. 10, 451 (2014), https://doi.org/10.1038/nphys2954
- G. Argentero et al., Nano Lett. 17, 1409 (2017), https://doi.org/10.1021/acs.nanolett.6b04360
- H. Şahin et al., PRB 80, 155453 (2009), https://doi.org/10.1103/PhysRevB.80.155453
- K. N. Kudin et al., PRB 64, 235406 (2001), https://doi.org/10.1103/PhysRevB.64.235406
- S.-C. Ho et al., Nat. Electron. 4, 116 (2021), https://doi.org/10.1038/s41928-021-00537-5
- Y.-C. Hsieh, ..., C. De Beule, ..., T.-M. Chen, arXiv:2609.31581 (2026), https://arxiv.org/abs/2609.31581

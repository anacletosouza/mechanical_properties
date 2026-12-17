# Changelog

## 1.3.0

Structure building added, as three commands that form one pipeline.

* **`glycotransfer`** -- transfer a CHARMM-GUI glycoprotein parameterisation
  onto a homologous structure that has none. Vendored unmodified.
* **`swap-homolog`** -- replace the solute of an assembled system with a
  homologue, keeping the reference box, membrane and solvent. Residues are
  paired by Needleman-Wunsch alignment, never by residue number. Reads and
  writes `.gro` and `.pdb`. `--transfer` selects which parts of the reference
  come across; `--ref-top`/`--target-top` define the solute from the topology,
  so covalently bound lipids and cofactors are included automatically, and
  give exact charges.
* **`disulfides`** -- report SG-SG pairs at bonding distance that carry no
  bond in the topology, and with `--apply` add them: removes both thiol
  hydrogens, copies cystine types and charges from a reference that has one,
  and rebuilds angles, 1-4 pairs and proper dihedrals from the bond graph.
  Reporting is the default.

Example data under `examples/glycoprotein_WT/`.

# Changelog

All notable changes to Mec_Property are recorded here.

## [1.2.0]

### Figures

- Every figure shows values on their own microscopic unit (ns, rad/ns,
  kDa·nm²/ns, J/mol, pN·nm, µs⁻¹, Å, degrees), never divided by the mean, by
  k<sub>B</sub>T or by ħ. The "⟨X⟩⁻¹" axes and the reference line at 1 of the
  1.0.x figures are gone, and so are the `_norm` file names.
- No power of ten on any axis: tick labels are plain decimals with as many
  digits as the tick spacing needs, and the "1e−2"/"×10⁴" offset text is off.
- Distributions are smoothed histograms in **frames per bin** of a stated width
  (the area under each curve is that replica's number of frames), on one x range
  shared by every replica. `--normalize` draws probability densities instead.
- Colour-blind-safe palette (Okabe & Ito 2008): blue, vermillion, black and
  reddish purple for the first four series, then sky blue, orange, bluish green
  and yellow. These four are the set of distinct hues that stays most apart
  under simulated deuteranopia, protanopia and tritanopia (Machado et al. 2009).
  Each series also has its own line style (and each bar its own hatch), so the
  figures read in greyscale too. RMSD, RMSF and DCCM use the same palette; the
  DCCM map is blue–white–vermillion, centred on 0.
- The fitted line of the angular MSD is drawn only over the lags the fit used
  (it was drawn over 30 lags while the fit used 8).
- Each figure title starts with the system: `--label`, by default the last
  folders of `--output_dir` (e.g. `WT · theta1_vTM_v1`).
- `angle` now also draws the angular velocity of v1 and v2.

### Output files

- `angle`: rotational energies of v1 and v2 are in **J/mol** again (a 1.1.x
  edit had moved them to kJ/mol, where the values were about 0.0002).
  `summary.tsv` gains SD columns and the torque: `v*_E_sd_J_mol`,
  `v*_L_mod_sd_kDa_nm2_ns`, `v*_omega_mod_sd_rad_ns`, `v*_tau_mean_pN_nm`,
  `v*_tau_sd_pN_nm`.
- `rotation`: `summary.tsv` gains `tau_sd_pN_nm` and `precession_angle_sd_deg`;
  `report.txt` gains the per-replica means ± SD.
- New: `TSV/angular_msd_v1.tsv`, `TSV/angular_msd_v2.tsv` (`angle`) and
  `TSV/angular_msd.tsv` (`rotation`), the MSD curves behind the figures.
- Reports write every value as a plain decimal.

### Fixed

- `v1_v2_angles.py` did not run: a stray line of Markdown ("```[cite: 1]") had
  been pasted at its end.
- `D_rot_ns` in the `angle` diffusion summary was D·10⁹ instead of D·10⁻⁹
  (1.2 × 10¹⁵ instead of 0.0012 ns⁻¹). `D_rot_mus` was right.
- The first frame of a replica has no previous frame, so its rotational values
  are a placeholder 0. It is now left out of the means, the torque (where it
  produced a spurious spike) and the figures. Angles are unaffected.
- The inertia tensor and the masses were computed atom by atom in Python at every
  frame, which made `rotation` on a full system impractically slow. Both are now
  vectorised and the masses are read once; the results are unchanged.
- The stale `build/` folder and `egg-info` are removed from the source tree, so
  that a reinstall cannot pick up old scripts.

### Added

- `mec-property --version`.

## [1.1.0]

### Changed — output files are not backward compatible

Angular momentum and rotational energy are no longer normalised by ħ and k<sub>B</sub>T.
They are written on the kDa–nm–ns system instead, together with angular velocity, so
that every reported value stands on its own without a normalising constant:

| Quantity | 1.0.0 | 1.1.0 |
| -------- | ----- | ----- |
| Angular momentum | ħ | kDa·nm²/ns |
| Rotational energy | k<sub>B</sub>T | J/mol |
| Angular velocity | rad/ns | rad/ns (unchanged) |
| Torque | pN·nm | pN·nm (unchanged) |
| Rotational diffusion coefficient | μs⁻¹ | μs⁻¹ (unchanged) |
| Angles | degrees | degrees (unchanged) |

1 kDa·nm²/ns = 1.66053906660 × 10⁻³³ kg·m²/s. Rotational energy is given in J/mol rather
than kDa·nm²/ns² so that it can be compared directly with RT = 2577 J/mol at 310 K.

Column names change accordingly, in `*_timeseries.tsv` and `summary.tsv`:

- `Lx_hbar`, `Ly_hbar`, `Lz_hbar`, `L_mod_hbar` → `Lx_kDa_nm2_ns`, `Ly_kDa_nm2_ns`,
  `Lz_kDa_nm2_ns`, `L_mod_kDa_nm2_ns`
- `L_mod_chain_<X>_hbar` → `L_mod_chain_<X>_kDa_nm2_ns`
- `E_rot_kBT` → `E_rot_J_mol`
- `E_mean_kBT`, `E_sd_kBT` → `E_mean_J_mol`, `E_sd_J_mol`
- `L_mod_mean_hbar`, `L_mod_sd_hbar` → `L_mod_mean_kDa_nm2_ns`, `L_mod_sd_kDa_nm2_ns`
- `v1_E_mean_J`, `v2_E_mean_J` → `v1_E_mean_J_mol`, `v2_E_mean_J_mol`
- `v1_L_mod_mean_kg_m2_s`, `v2_L_mod_mean_kg_m2_s` → `v1_L_mod_mean_kDa_nm2_ns`,
  `v2_L_mod_mean_kDa_nm2_ns`
- `v1_omega_mod_mean_rad_s`, `v2_omega_mod_mean_rad_s` → `v1_omega_mod_mean_rad_ns`,
  `v2_omega_mod_mean_rad_ns`

Any script that reads these columns by name needs updating. Files written by 1.0.0
cannot be compared with files written by 1.1.0.

### Fixed

`compute_intrinsic_rotation` in `v1_v2_angles.py` computed the per-vector angular
momentum and rotational energy from positions in ångström and masses in amu, without the
conversion to metres and kilograms that `compute_rotational` in `rotational_properties.py`
already performed. The angular velocity was unaffected, because the ångström and amu
factors cancel in I⁻¹L, but angular momentum and rotational energy were off from SI by a
factor of about 1.7 × 10⁻⁴⁷. Dividing such a value by ħ or k<sub>B</sub>T produced a
number with no physical meaning, so the `v1_*` and `v2_*` angular momentum and energy
columns written by 1.0.0, and the summary values and plots derived from them, should be
discarded. The angles, `dtheta_dt_rad_per_ns` and the rotational diffusion coefficients
in the same files are unaffected.

### Documentation

The `--selection` section of the README now states that the default, `all`, takes in
every atom the trajectory holds — for a membrane-embedded protein that includes the
bilayer, whose moment of inertia can exceed the protein's by an order of magnitude — and
gives a worked selection for a glycosylated protein in a bilayer.

## [1.0.0]

Initial release.

# Changelog

All notable changes to Mec_Property are recorded here.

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

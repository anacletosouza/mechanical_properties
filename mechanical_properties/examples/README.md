# Examples

`spike_demo/` holds the backbone sites of the trimeric SARS-CoV-2 Spike over the first 50 ns of one
all-atom replica (`spike_aa_demo`, 3819 Cα) and of one coarse-grained Martini 3 replica optimized
with `auto_mart3` (`spike_cg_demo`, 3819 BB beads). They are reduced so that every command of the
README runs in seconds; the figures of the README come from the complete 500 ns trajectories of
four all-atom and two coarse-grained replicas.

The structure-building commands (`swap-homolog`, `glycotransfer`, `disulfides`) work on complete
topologies and structures, which are not shipped here because of their size.

## Rotational diffusion

```bash
cd spike_demo
mec-property rotation \
    --tpr_files spike_aa_demo.gro spike_cg_demo.gro \
    --xtc_files spike_aa_demo.xtc spike_cg_demo.xtc \
    --start_time_ps 0 --end_time_ps 50000 --df_rot 1 \
    --output_dir ROT
```

| trajectory | *D*<sub>rot</sub> (µs⁻¹) | τ<sub>c</sub> (ns) | R² |
|---|---|---|---|
| rep1 = all-atom | 4.27 | 117 | 0.997 |
| rep2 = Martini 3 | 1.26 | 395 | 0.982 |

## Hinge angle θ₂ of the stalk

```bash
mec-property angle \
    --tpr_files spike_aa_demo.gro spike_cg_demo.gro \
    --xtc_files spike_aa_demo.xtc spike_cg_demo.xtc \
    --time_start_ps 0 --time_end_ps 50000 \
    --chain_lengths "A:1273,B:1273,C:1273" \
    --chains_vector_v1 "A:1172:1202,B:1172:1202,C:1172:1202" \
    --chains_vector_v2 "A:1144:1158,B:1144:1158,C:1144:1158" \
    --pivot_v1 "C:1202" --pivot_v2 "C:1158" \
    --complement_theta --output_dir ANG_theta2
```

```
θ mean = 124.52 ± 9.98 degrees      (all-atom)
θ mean = 134.83 ± 9.81 degrees      (Martini 3)
```

The vectors of the other three angles: vTM 1214–1254 (pivot 1254), v1 1172–1202 (pivot 1202),
v2 1144–1158 (pivot 1158), v3 14–1138 (pivot 1138).

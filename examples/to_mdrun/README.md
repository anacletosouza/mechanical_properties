## Running Coarse-Grained Molecular Dynamics (Martini 3)

This example contains:

* ff_files (folder containing Martini Force Field 3 topologies)
* mdp      (folder containing mdp files)
* setup    (that you need to move cg.gro and cg.itp obtained from cg-martini3)

### 1. Prepare Input Files

Copy the following files into your `setup` directory:

* `cg.gro`
* `cg.itp`

---

### 2. Create `topol.top`

Generate the topology file with the following content:

```bash
cat <<EOF > topol.top
#include "../ff_files/martini_v3.0.0.itp"
#include "../ff_files/martini_v3.0.0_ffbonded_v2.itp"
#include "../ff_files/martini_v3.0.0_ions_v1.itp"
#include "../ff_files/martini_v3.0.0_solvents_v1.itp"

#include "cg.itp"

[ system ]
Carbohydrate in aqueous solution (CG Martini 3)

[ molecules ]
FA2     1
EOF
```

---

### 3. Install INSANE Tool

Make sure the INSANE tool is installed:

```bash
pip install insane
```

---

### 4. Define Simulation Box

```bash
gmx editconf -f cg.gro -d 2.0 -c -bt cubic -o newbox.gro
```

---

### 5. Solvate and Add Ions

```bash
insane -f newbox.gro -o solv_ions.gro -p from_insane.top -sol W -salt 0.15
```

---

### 6. Fix Ion Naming (Important)

Martini 3 requires specific ion names.

Replace:

* `NA+` → `NA`
* `CL-` → `CL`

```bash
sed -i 's/NA+/NA/g' from_insane.top
sed -i 's/CL-/CL/g' from_insane.top
```

Verify that these changes are reflected in both:

* `from_insane.top`
* `solv_ions.gro`

---

### 7. Update `topol.top`

Copy the molecule counts for:

* `W` (water)
* `NA`
* `CL`

from `from_insane.top` into the `[ molecules ]` section of `topol.top`.

---

### 8. Generate Index File

```bash
gmx make_ndx -f solv_ions.gro -o index.ndx
```

---

### 9. Energy Minimization

```bash
gmx grompp -f mdp/minimization.mdp -p topol.top -c solv_ions.gro -o em.tpr -r solv_ions.gro -maxwarn 2
gmx mdrun -deffnm em -v -pin on -nt 12
```

---

### 10. NVT Equilibration

```bash
gmx grompp -f mdp/nvt.mdp -p topol.top -c em.gro -o nvt.tpr -n index.ndx -r em.gro -maxwarn 2
gmx mdrun -deffnm nvt -nt 12 -v
```

---

### 11. NpT Equilibration

```bash
gmx grompp -f mdp/npt.mdp -p topol.top -c nvt.gro -o npt.tpr -n index.ndx -r nvt.gro -t nvt.cpt -maxwarn 2
gmx mdrun -deffnm npt -nt 12 -v
```

---

### 12. Production NpT MD run

```bash
gmx grompp -f mdp/md.mdp -p topol.top -c npt.gro -o md.tpr -n index.ndx -r npt.gro -t npt.cpt -maxwarn 2
gmx mdrun -deffnm md -nt 12 -v
```

---

### Notes

* Ensure all file paths are correct before running commands.
* Always verify topology consistency after modifying files.
* The `-maxwarn 2` flag should be used cautiously—investigate warnings when possible.



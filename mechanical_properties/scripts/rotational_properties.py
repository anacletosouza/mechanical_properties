import MDAnalysis as mda
import numpy as np
import argparse
import os
import csv
from tqdm import tqdm
from concurrent.futures import ProcessPoolExecutor, as_completed
from statsmodels.stats.multicomp import pairwise_tukeyhsd
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, ScalarFormatter, MultipleLocator, FormatStrFormatter, MaxNLocator, EngFormatter
from scipy import stats
from scipy.signal import savgol_filter
from scipy.optimize import curve_fit
from pathlib import Path
import warnings
warnings.filterwarnings('ignore', category=UserWarning)

# ==============================
# CONSTANTES SI
# ==============================

ANGSTROM_TO_M = 1e-10
PS_TO_S = 1e-12
AMU_TO_KG = 1.66053906660e-27
# ------------------------------------------------------------------
# Unit policy
# ------------------------------------------------------------------
# Everything is computed internally in SI units, but every number
# written to disk or drawn in a figure is expressed on the microscopic
# scales normally used for biomolecular systems, so that no reported
# value needs a power of ten:
#
#   time                ns
#   angular velocity    rad/ns
#   angular momentum    kDa*nm^2/ns
#   rotational energy   J/mol
#   torque              pN*nm
#   rotational diff.    1/us
#   correlation time    ns
# ------------------------------------------------------------------
# Distributions are plotted without normalisation by default: each KDE is
# scaled by its own number of observations, and every panel of a given
# variable shares the same axis range (see --normalize).
NORMALIZE = False

KB = 1.380649e-23  # Boltzmann constant (J/K)
TEMP_K = 310  # Temperature in Kelvin
KB_T = KB * TEMP_K  # Thermal energy in Joules
HBAR = 1.054571817e-34  # Reduced Planck constant (J·s)

# Reporting scales. Nothing is normalised by kB*T or by hbar: each quantity is
# converted to a unit on which the number itself is of order 0.01 to 1000.
KDA_NM2_PER_NS = 1.66053906660e-33    # 1 kDa*nm^2/ns   in kg*m^2/s
KDA_NM2_PER_NS2 = 1.66053906660e-24   # 1 kDa*nm^2/ns^2 in N*m
AVOGADRO = 6.02214076e23              # J -> J/mol

# ==============================
# MASSAS
# ==============================

element_masses = {
    "H": 1.008, "C": 12.011, "N": 14.007,
    "O": 15.999, "S": 32.06, "P": 30.974
}

def get_masses(ag):
    m = ag.masses.copy()
    for i, atom in enumerate(ag):
        if m[i] == 0 or np.isnan(m[i]):
            el = atom.element.strip() if atom.element else atom.name[0]
            m[i] = element_masses.get(el, 12.0)
    return m

# ==============================
# DETECT CHAINS
# ==============================

def detect_chains(u):
    protein_resids = set(u.select_atoms("protein").residues.resids)

    def classify(res):
        return "P" if res.resid in protein_resids else "O"

    blocks = []
    cur, cur_t = [], None

    for r in u.residues:
        t = classify(r)
        if cur_t is None:
            cur_t = t

        if t == cur_t:
            cur.append(r)
        else:
            blocks.append((cur_t, cur))
            cur, cur_t = [r], t

    if cur:
        blocks.append((cur_t, cur))

    chains = []
    for i in range(0, len(blocks), 2):
        P_block = blocks[i][1]
        O_block = blocks[i+1][1] if i+1 < len(blocks) else []
        chains.append(P_block + O_block)

    return chains

# ==============================
# ROTATIONAL CORE (ATOM LEVEL)
# ==============================

def compute_rotational(pos, prev_pos, masses, dt_ps):

    pos = pos * ANGSTROM_TO_M
    prev_pos = prev_pos * ANGSTROM_TO_M
    masses = masses * AMU_TO_KG
    dt = dt_ps * PS_TO_S

    com = np.average(pos, axis=0, weights=masses)
    com_prev = np.average(prev_pos, axis=0, weights=masses)

    r = pos - com
    r_prev = prev_pos - com_prev

    v = (r - r_prev) / dt

    L_atoms = np.cross(r, masses[:, None] * v)
    L = np.sum(L_atoms, axis=0)

    I = np.zeros((3,3))
    for i in range(len(masses)):
        ri = r[i]
        mi = masses[i]
        I += mi * (np.dot(ri,ri)*np.eye(3) - np.outer(ri,ri))

    omega = np.linalg.lstsq(I, L, rcond=None)[0]
    E = 0.5 * np.dot(L, omega)

    return L, omega, E, L_atoms

# ==============================
# DERIVED QUANTITIES (GLOBAL)
# ==============================

def compute_torque(times_ns, Lx, Ly, Lz):
    """Torque dL/dt from L in kDa*nm^2/ns and time in ns, returned in pN*nm."""
    dt_ns = np.mean(np.diff(times_ns))
    # (kDa*nm^2/ns^2) -> N*m -> pN*nm
    TO_PN_NM = KDA_NM2_PER_NS2 * 1e21
    if len(Lx) > 2:
        tau_x = np.gradient(Lx, dt_ns) * TO_PN_NM
        tau_y = np.gradient(Ly, dt_ns) * TO_PN_NM
        tau_z = np.gradient(Lz, dt_ns) * TO_PN_NM
        tau_mod = np.sqrt(tau_x**2 + tau_y**2 + tau_z**2)
        return tau_x, tau_y, tau_z, tau_mod
    return np.zeros_like(Lx), np.zeros_like(Ly), np.zeros_like(Lz), np.zeros_like(Lx)

def compute_precession(Lx, Ly, Lz, omega_x, omega_y, omega_z):
    """Compute precession angle between L and omega vectors"""
    L_norm = np.sqrt(Lx**2 + Ly**2 + Lz**2)
    omega_norm = np.sqrt(omega_x**2 + omega_y**2 + omega_z**2)
    
    dot = Lx*omega_x + Ly*omega_y + Lz*omega_z
    
    cos_theta = np.zeros_like(dot)
    mask = (L_norm > 0) & (omega_norm > 0)
    cos_theta[mask] = dot[mask] / (L_norm[mask] * omega_norm[mask])
    cos_theta = np.clip(cos_theta, -1, 1)
    
    theta_rad = np.arccos(cos_theta)
    theta_deg = theta_rad * 180 / np.pi
    
    L_hat_x = Lx / (L_norm + 1e-10)
    L_hat_y = Ly / (L_norm + 1e-10)
    L_hat_z = Lz / (L_norm + 1e-10)
    
    omega_parallel = (omega_x*L_hat_x + omega_y*L_hat_y + omega_z*L_hat_z)
    omega_perp_x = omega_x - omega_parallel * L_hat_x
    omega_perp_y = omega_y - omega_parallel * L_hat_y
    omega_perp_z = omega_z - omega_parallel * L_hat_z
    omega_perp_mod = np.sqrt(omega_perp_x**2 + omega_perp_y**2 + omega_perp_z**2)
    
    return theta_rad, theta_deg, omega_perp_mod

# ==============================
# ROTATIONAL DIFFUSION - ANGULAR MSD METHOD
# ==============================

def compute_rotation_matrix_from_displacement(prev_pos, current_pos):
    """
    Calculate incremental rotation matrix from displacement
    Using Kabsch algorithm on the displacement
    """
    Pc = prev_pos - prev_pos.mean(axis=0)
    Qc = current_pos - current_pos.mean(axis=0)
    
    C = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(C)
    
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    
    R = Vt.T @ D @ U.T
    return R

def rotation_angle_from_matrix(R):
    """
    Extract rotation angle from rotation matrix (in radians)
    θ = arccos((trace(R) - 1)/2)
    """
    trace = np.trace(R)
    cos_theta = np.clip((trace - 1) / 2, -1, 1)
    return np.arccos(cos_theta)

def compute_cumulative_rotation(rotations, start_idx, lag):
    """
    Compute cumulative rotation from start_idx to start_idx+lag
    R_cumulative = R[start_idx+lag-1] @ ... @ R[start_idx]
    """
    R_cum = np.eye(3)
    for j in range(lag):
        R_cum = rotations[start_idx + j] @ R_cum
    return R_cum

def compute_angular_msd(rotations, dt_ps, max_lag_time_ps, df_rot=6):
    """
    Compute Mean Square Angular Displacement
    ⟨θ²(t)⟩ = (df_rot) * D_rot t
    
    where df_rot is 2, 4, or 6 depending on degrees of freedom:
    df_rot=2: ⟨θ²⟩ = 2·D_rot·t (1 DOF)
    df_rot=4: ⟨θ²⟩ = 4·D_rot·t (2 DOF)
    df_rot=6: ⟨θ²⟩ = 6·D_rot·t (3 DOF)
    
    Returns:
    lags_ps: lag times in picoseconds
    msd: mean square angular displacement (rad²)
    """
    n_frames = len(rotations)
    n_lags = min(int(max_lag_time_ps / dt_ps), n_frames // 4)
    
    lags_ps = np.arange(1, n_lags + 1) * dt_ps
    msd = np.zeros(n_lags)
    msd_std = np.zeros(n_lags)
    
    for lag_idx, lag in enumerate(range(1, n_lags + 1)):
        angles_sq = []
        
        for i in range(n_frames - lag):
            R_cum = compute_cumulative_rotation(rotations, i, lag)
            theta = rotation_angle_from_matrix(R_cum)
            angles_sq.append(theta ** 2)
        
        msd[lag_idx] = np.mean(angles_sq)
        msd_std[lag_idx] = np.std(angles_sq) / np.sqrt(len(angles_sq))
    
    return lags_ps, msd, msd_std

def fit_diffusion_from_msd(lags_ps, msd, dt_ps, df_rot=6):
    """
    Extract rotational diffusion coefficient from MSD
    ⟨θ²(t)⟩ = (df_rot) * D_rot t
    
    where df_rot is 2, 4, or 6 depending on degrees of freedom:
    df_rot=2: ⟨θ²⟩ = 2·D_rot·t (1 DOF)
    df_rot=4: ⟨θ²⟩ = 4·D_rot·t (2 DOF)
    df_rot=6: ⟨θ²⟩ = 6·D_rot·t (3 DOF)
    """
    t_seconds = lags_ps * PS_TO_S
    
    # Use initial linear regime (first 20-30% of data)
    n_fit = max(5, min(len(t_seconds) // 5, 30))
    
    def linear_model(t, D):
        return df_rot * D * t
    
    try:
        popt, pcov = curve_fit(linear_model, t_seconds[:n_fit], msd[:n_fit])
        D_rot = popt[0]
        D_rot_err = np.sqrt(pcov[0, 0]) if pcov is not None else 0
        
        # Calculate R² for fit quality
        residuals = msd[:n_fit] - linear_model(t_seconds[:n_fit], D_rot)
        ss_res = np.sum(residuals**2)
        ss_tot = np.sum((msd[:n_fit] - np.mean(msd[:n_fit]))**2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0
        
        return D_rot, D_rot_err, r_squared
    except:
        return 0.0, 0.0, 0.0

def compute_rotational_diffusion_from_trajectory(tpr_file, xtc_file, start_ps, end_ps,
                                                 df_rot=6, selection="all",
                                                 min_frames=20):
    """
    Compute rotational diffusion coefficient from MD trajectory using angular MSD
    
    Parameters:
    -----------
    df_rot : int
        Degrees of freedom for rotational diffusion (1, 2, or 3)
        Default 6 refers to the scaling factor (2, 4, or 6 respectively)
        df_rot=1 -> scaling factor 2 (1 DOF)
        df_rot=2 -> scaling factor 4 (2 DOF)
        df_rot=3 -> scaling factor 6 (3 DOF)
    """
    # Convert df_rot to scaling factor
    if df_rot == 1:
        scaling_factor = 2
        dof_name = "1 DOF"
    elif df_rot == 2:
        scaling_factor = 4
        dof_name = "2 DOF"
    elif df_rot == 3:
        scaling_factor = 6
        dof_name = "3 DOF"
    else:
        raise ValueError(f"df_rot must be 1, 2, or 3. Got {df_rot}")
    
    u = mda.Universe(tpr_file, xtc_file)
    
    start_idx = None
    end_idx = None
    for i, ts in enumerate(u.trajectory):
        if ts.time >= start_ps and start_idx is None:
            start_idx = i
        if ts.time >= end_ps:
            end_idx = i
            break
    
    if start_idx is None or end_idx is None:
        raise ValueError(f"Time window {start_ps}-{end_ps} ps not found")
    
    # Use protein backbone for rotation calculation
    base = u.select_atoms(selection)
    sel = base.select_atoms("name CA")
    if len(sel) < 10:
        sel = base
        print(f"  Warning: Using all protein atoms for {os.path.basename(tpr_file)}")
    
    # Compute incremental rotations
    rotations = []
    prev_pos = None
    
    for ts in tqdm(u.trajectory[start_idx:end_idx], desc="  Computing rotations"):
        current_pos = sel.positions.copy()
        
        if prev_pos is not None:
            R = compute_rotation_matrix_from_displacement(prev_pos, current_pos)
            rotations.append(R)
        
        prev_pos = current_pos.copy()
    
    rotations = np.array(rotations)
    dt_ps = u.trajectory.dt
    
    print(f"  Computed {len(rotations)} incremental rotations (dt={dt_ps:.1f} ps)")
    print(f"  Using {dof_name} (⟨θ²⟩ = {scaling_factor}·D_rot·t)")
    
    if len(rotations) < min_frames:
        print(f"  WARNING: only {len(rotations)} incremental rotations "
              f"(minimum: {min_frames}). The rotational diffusion coefficient "
              f"will not be estimated for this replica; save the trajectory with "
              f"a smaller time step, or lower --min_frames at your own risk.")
        return None
    
    # Compute angular MSD with specified degrees of freedom
    max_lag_ps = min(20000, len(rotations) * dt_ps / 4)  # Max 20 ns or 1/4 of trajectory
    lags_ps, msd, msd_std = compute_angular_msd(rotations, dt_ps, max_lag_ps, scaling_factor)
    
    # Fit diffusion coefficient with specified scaling
    D_rot, D_err, r2 = fit_diffusion_from_msd(lags_ps, msd, dt_ps, scaling_factor)
    
    return {
        'D_rot': D_rot,
        'D_rot_error': D_err,
        'D_rot_mus': D_rot / 1e6,          # s^-1 -> us^-1
        'D_rot_err_mus': D_err / 1e6,      # s^-1 -> us^-1
        'tau_c_ns': (1.0 / (scaling_factor * D_rot) * 1e9) if D_rot > 0 else float('nan'),
        'tau_c_err_ns': ((D_err / (scaling_factor * D_rot ** 2)) * 1e9)
                        if D_rot > 0 else float('nan'),
        'r_squared': r2,
        'lags_ps': lags_ps,
        'msd': msd,
        'msd_std': msd_std,
        'dt_ps': dt_ps,
        'n_frames': len(rotations),
        'df_rot': df_rot,
        'scaling_factor': scaling_factor,
        'dof_name': dof_name
    }

# ==============================
# PROCESS REPLICA
# ==============================

def process_replica(args_tuple):

    tpr, xtc, start, end, rep_id, output_dir, selection = args_tuple

    u = mda.Universe(tpr, xtc)
    dt_ps = u.trajectory.dt

    system = u.select_atoms(selection)
    if len(system) == 0:
        raise ValueError(
            f"Selection '{selection}' matched no atoms in {os.path.basename(tpr)}")
    if selection.strip() != "all":
        print(f"  Replica {rep_id}: selection '{selection}' kept "
              f"{len(system)} of {len(u.atoms)} atoms")

    chains = detect_chains(u)

    # map global atom indices onto the selected subset
    sel_index = {gi: li for li, gi in enumerate(system.indices)}
    chain_indices = []
    for chain in chains:
        idx = [sel_index[i] for r in chain for i in r.atoms.indices if i in sel_index]
        if idx:
            chain_indices.append(np.array(idx))
    chain_labels = [chr(65 + i) for i in range(len(chain_indices))]

    tsv_dir = os.path.join(output_dir, "TSV")
    os.makedirs(tsv_dir, exist_ok=True)
    
    outfile = os.path.join(tsv_dir, f"rep{rep_id}_timeseries.tsv")

    with open(outfile, "w", newline="") as f:

        writer = csv.writer(f, delimiter="\t")

        # columns are written directly on the microscopic scales
        header = [
            "time_ns",
            "Lx_kDa_nm2_ns", "Ly_kDa_nm2_ns", "Lz_kDa_nm2_ns", "L_mod_kDa_nm2_ns",
            "omega_x_rad_ns", "omega_y_rad_ns", "omega_z_rad_ns",
            "omega_mod_rad_ns",
            "E_rot_J_mol"
        ]

        for label in chain_labels:
            header.append(f"L_mod_chain_{label}_kDa_nm2_ns")
            header.append(f"omega_mod_chain_{label}_rad_ns")

        writer.writerow(header)

        prev_pos = None

        for ts in tqdm(u.trajectory, desc=f"Replica {rep_id}", position=rep_id, leave=False):

            t = ts.time

            if t < start:
                prev_pos = system.positions.copy()
                continue

            if t > end:
                break

            pos = system.positions.copy()
            masses = get_masses(system)

            if prev_pos is None:
                L = np.zeros(3)
                omega = np.zeros(3)
                E = 0
                L_atoms = np.zeros((len(pos),3))
            else:
                L, omega, E, L_atoms = compute_rotational(pos, prev_pos, masses, dt_ps)

            row = [
                t / 1000.0,                                  # ps -> ns
                L[0] / KDA_NM2_PER_NS, L[1] / KDA_NM2_PER_NS, L[2] / KDA_NM2_PER_NS,
                np.linalg.norm(L) / KDA_NM2_PER_NS,          # kg*m^2/s -> kDa*nm^2/ns
                omega[0] * 1e-9, omega[1] * 1e-9, omega[2] * 1e-9,
                np.linalg.norm(omega) * 1e-9,                # rad/s -> rad/ns
                E * AVOGADRO                                 # J -> J/mol
            ]

            for idx in chain_indices:
                # Per-chain angular momentum and angular velocity must be referred
                # to the chain's OWN centre of mass and its OWN inertia tensor.
                # The previous version summed L_atoms (computed about the whole-system
                # COM) and divided by a hard-coded I = m*(10 A)^2, which is ~25x too
                # small for a Spike protomer (real R_g ~ 45-50 A) and therefore
                # inflated omega_chain by the same factor.
                if prev_pos is None:
                    L_chain = np.zeros(3)
                    omega_chain = np.zeros(3)
                else:
                    L_chain, omega_chain, _E_chain, _ = compute_rotational(
                        pos[idx], prev_pos[idx], masses[idx], dt_ps
                    )
                row.append(np.linalg.norm(L_chain) / KDA_NM2_PER_NS)
                row.append(np.linalg.norm(omega_chain) * 1e-9)

            writer.writerow(row)

            prev_pos = pos.copy()

    return outfile

# ==============================
# Plotting functions
# ==============================

class RotationalPlotter:
    def __init__(self, output_dir, results_data):
        self.output_dir = Path(output_dir)
        self.results_data = results_data
        
        self.tsv_dir = self.output_dir / "TSV"
        self.figures_dir = self.output_dir / "FIGURES"
        self.timeseries_dir = self.figures_dir / "TIME_SERIES"
        self.prob_distr_dir = self.figures_dir / "PROB_DISTR"
        self.diffusion_dir = self.figures_dir / "DIFFUSION"
        self.angular_dir = self.figures_dir / "ANGULAR_VELOCITY"
        self.combined_dir = self.figures_dir / "COMBINED"
        
        self.timeseries_dir.mkdir(parents=True, exist_ok=True)
        self.prob_distr_dir.mkdir(parents=True, exist_ok=True)
        self.diffusion_dir.mkdir(parents=True, exist_ok=True)
        self.angular_dir.mkdir(parents=True, exist_ok=True)
        self.combined_dir.mkdir(parents=True, exist_ok=True)
        
        # Set global font sizes
        plt.rcParams['font.size'] = 16
        plt.rcParams['axes.labelsize'] = 16
        plt.rcParams['axes.titlesize'] = 16
        plt.rcParams['xtick.labelsize'] = 16
        plt.rcParams['ytick.labelsize'] = 16
        plt.rcParams['legend.fontsize'] = 14
    
    def _convert_units(self, var, values):
        """Convert SI units to publication-friendly units"""
        if var.startswith('omega_'):
            return values, 'rad/ns'
        elif var in ('E_rot', 'E_rot_over_kT'):
            return values, 'J/mol'
        elif var == 'tau_mod':
            return values, 'pN·nm'
        elif var.startswith('L_'):
            return values, 'kDa·nm²/ns'
        elif var == 'precession_angle_deg':
            return values, 'degrees'
        return values, ''
    
    def _global_range(self, var, pad=0.02):
        """Common axis range for a variable across every replica."""
        lo, hi = np.inf, -np.inf
        for data in self.results_data.values():
            if var in data:
                v = np.asarray(data[var]['values'], dtype=float)
                v = v[np.isfinite(v)]
                if v.size:
                    lo = min(lo, float(v.min()))
                    hi = max(hi, float(v.max()))
        if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
            return 0.0, 1.0
        span = hi - lo
        return lo - pad * span, hi + pad * span

    def _calculate_histogram_peak(self, values, bins=100):
        """Calculate histogram peak height for proper density scaling"""
        hist, bin_edges = np.histogram(values, bins=bins, density=True)
        return np.max(hist)
    
    def _setup_publication_plot(self, fig, ax):
        """Setup publication-ready plot parameters"""
        # Remove grids
        ax.grid(False)
        
        # Set tick parameters
        ax.tick_params(axis='both', which='major', labelsize=16, width=1.5, length=8)
        ax.tick_params(axis='both', which='minor', labelsize=14, width=1, length=4)
        
        # Set spine width
        for spine in ax.spines.values():
            spine.set_linewidth(1.5)
        
        # Use plain formatting
        ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
        ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
    
    def _setup_probability_axis_from_histogram(self, ax, values, replica_name, var_name):
        """Setup probability density axis based on histogram peak"""
        # Calculate histogram peak for this specific replica and variable
        hist_peak = self._calculate_histogram_peak(values)
        
        # Set y-limit to 1.2 times the peak
        ax.set_ylim(0, hist_peak * 1.2)
        
        # Format y-axis
        ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
        ax.ticklabel_format(style='plain', axis='y', useOffset=False)
    
    def debug_data_quality(self):
        """Debug function to check data quality before plotting"""
        print("\n" + "="*60)
        print("DATA QUALITY DIAGNOSTIC")
        print("="*60)
        
        for replica, data in self.results_data.items():
            print(f"\n{replica}:")
            
            # Check E_rot
            if 'E_rot' in data:
                e_vals = data['E_rot']['values']
                e_kbt = e_vals
                print(f"  E_rot: min={np.min(e_kbt):.6f}, max={np.max(e_kbt):.6f}, mean={np.mean(e_kbt):.6f}")
            
            # Check L_mod
            if 'L_mod' in data:
                l_vals = data['L_mod']['values']
                l_reported = l_vals
                print(f"  L_mod: min={np.min(l_reported):.6f}, max={np.max(l_reported):.6f}, mean={np.mean(l_reported):.6f}")
            
            # Check omega_mod
            if 'omega_mod' in data:
                w_vals = data['omega_mod']['values']
                w_ns = w_vals
                print(f"  omega_mod: min={np.min(w_ns):.6f}, max={np.max(w_ns):.6f}, mean={np.mean(w_ns):.6f}")
    
    def plot_time_series(self):
        """Generate time series plots"""
        print("\n" + "="*60)
        print("Generating Time Series Plots")
        print("="*60)
        
        # Run debug first
        self.debug_data_quality()
        
        colors = plt.cm.Blues(np.linspace(0.4, 0.9, len(self.results_data)))
        
        # E_rot in kBT
        fig, ax = plt.subplots(figsize=(12, 6))
        self._setup_publication_plot(fig, ax)
        
        for idx, (replica, data) in enumerate(self.results_data.items()):
            if 'E_rot' in data:
                times_ns = data['E_rot']['times']
                values_kbt = data['E_rot']['values']
                ax.plot(times_ns, values_kbt, label=replica, 
                        color=colors[idx], linewidth=1.5, alpha=0.7)
        
        ax.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
        ax.set_ylabel('Rotational Energy (J/mol)', fontsize=16, fontweight='bold')
        ax.set_title('Rotational Energy Time Series', fontsize=16, fontweight='bold')
        ax.legend(loc='best', fontsize=14, frameon=False)
        
        plt.tight_layout()
        for fmt in ['png', 'svg']:
            plt.savefig(self.timeseries_dir / f'rotational_energy_timeseries.{fmt}', dpi=500)
        plt.close()
        
        # L_mod
        fig, ax = plt.subplots(figsize=(12, 6))
        self._setup_publication_plot(fig, ax)
        
        for idx, (replica, data) in enumerate(self.results_data.items()):
            if 'L_mod' in data:
                times_ns = data['L_mod']['times']
                values_reported = data['L_mod']['values']
                ax.plot(times_ns, values_reported, label=replica, 
                       color=colors[idx], linewidth=1.5, alpha=0.7)
        
        ax.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
        ax.set_ylabel('Angular Momentum (kDa·nm²/ns)', fontsize=16, fontweight='bold')
        ax.set_title('Total Angular Momentum', fontsize=16, fontweight='bold')
        ax.legend(loc='best', fontsize=14, frameon=False)
        plt.tight_layout()
        for fmt in ['png', 'svg']:
            plt.savefig(self.timeseries_dir / f'rotational_L_mod_timeseries.{fmt}', dpi=500)
        plt.close()
        
        # omega_mod
        fig, ax = plt.subplots(figsize=(12, 6))
        self._setup_publication_plot(fig, ax)
        
        for idx, (replica, data) in enumerate(self.results_data.items()):
            if 'omega_mod' in data:
                times_ns = data['omega_mod']['times']
                values_ns = data['omega_mod']['values']
                ax.plot(times_ns, values_ns, label=replica, 
                       color=colors[idx], linewidth=1.5, alpha=0.7)
        
        ax.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
        ax.set_ylabel('Angular Velocity (rad/ns)', fontsize=16, fontweight='bold')
        ax.set_title('Angular Velocity Magnitude', fontsize=16, fontweight='bold')
        ax.legend(loc='best', fontsize=14, frameon=False)
        plt.tight_layout()
        for fmt in ['png', 'svg']:
            plt.savefig(self.timeseries_dir / f'rotational_omega_mod_timeseries.{fmt}', dpi=500)
        plt.close()
    
    def plot_angular_msd(self):
        """Generate angular MSD plots for diffusion analysis"""
        print("\n" + "="*60)
        print("Generating Angular MSD Plots")
        print("="*60)
        
        colors = plt.cm.Blues(np.linspace(0.4, 0.9, len(self.results_data)))
        
        fig, ax = plt.subplots(figsize=(10, 8))
        self._setup_publication_plot(fig, ax)
        
        for idx, (replica, data) in enumerate(self.results_data.items()):
            if 'diffusion' in data:
                diff = data['diffusion']
                lags_ps = diff['lags_ps']
                msd = diff['msd']
                msd_std = diff['msd_std']
                D_rot = diff['D_rot']
                r2 = diff['r_squared']
                dof_name = diff.get('dof_name', '3 DOF')
                scaling_factor = diff.get('scaling_factor', 6)
                
                # Plot MSD with error bands
                lags_ns = lags_ps / 1000
                ax.errorbar(lags_ns, msd, yerr=msd_std, 
                           color=colors[idx], linewidth=2, capsize=3,
                           label=f"{replica} ({dof_name}, D={D_rot/1e6:.2f} μs⁻¹, R²={r2:.3f})")
                
                # Plot fit line
                t_sec = lags_ps[:min(30, len(lags_ps))] * PS_TO_S
                fit_line = scaling_factor * D_rot * t_sec
                ax.plot(lags_ns[:min(30, len(lags_ns))], fit_line, 
                       '--', color=colors[idx], alpha=0.5, linewidth=1.5)
        
        ax.set_xlabel('Lag Time (ns)', fontsize=16, fontweight='bold')
        ax.set_ylabel('⟨θ²(t)⟩ (rad²)', fontsize=16, fontweight='bold')
        ax.set_title('Angular Mean Square Displacement', fontsize=16, fontweight='bold')
        ax.legend(loc='best', fontsize=14, frameon=False)
        ax.set_xlim(0, None)
        ax.set_ylim(0, None)
        
        plt.tight_layout()
        for fmt in ['png', 'svg']:
            plt.savefig(self.diffusion_dir / f'angular_msd.{fmt}', dpi=500)
        plt.close()
    
    def plot_angular_msd_individual(self):
        """Generate individual angular MSD plots for each replica"""
        print("\n" + "="*60)
        print("Generating Individual Angular MSD Plots")
        print("="*60)

        for replica, data in self.results_data.items():
            if 'diffusion' not in data:
                continue

            diff = data['diffusion']
            lags_ns = diff['lags_ps'] / 1000
            msd = diff['msd']
            msd_std = diff['msd_std']
            D_rot = diff['D_rot']
            r2 = diff['r_squared']
            dof_name = diff.get('dof_name', '3 DOF')
            scaling_factor = diff.get('scaling_factor', 6)

            fig, ax = plt.subplots(figsize=(6, 5))
            self._setup_publication_plot(fig, ax)

            ax.errorbar(lags_ns, msd, yerr=msd_std,
                       color='black', linewidth=1.5,
                       marker='o', markersize=3, capsize=2)

            # Fit inicial
            n_fit = min(30, len(lags_ns))
            t_sec = diff['lags_ps'][:n_fit] * PS_TO_S
            fit_line = scaling_factor * D_rot * t_sec

            ax.plot(lags_ns[:n_fit], fit_line,
                   '--', color='red', linewidth=1)

            ax.set_xlabel('Δt (ns)', fontsize=16, fontweight='bold')
            ax.set_ylabel('MSD (rad²)', fontsize=16, fontweight='bold')
            ax.set_title(f'{replica} ({dof_name})\nD = {D_rot/1e6:.2f} μs⁻¹, R² = {r2:.3f}', fontsize=14)

            plt.tight_layout()

            for fmt in ['png', 'svg']:
                plt.savefig(self.diffusion_dir / f'angular_msd_{replica}.{fmt}', dpi=500)

            plt.close()
    
    def plot_distributions(self):
        """Generate probability distribution plots with histogram-based scaling"""
        print("\n" + "="*60)
        print("Generating Distribution Plots")
        print("="*60)
        
        colors = plt.cm.Blues(np.linspace(0.4, 0.9, len(self.results_data)))
        
        variables = ['E_rot', 'L_mod', 'omega_mod', 'tau_mod', 'precession_angle_deg']
        titles = {
            'E_rot': 'Rotational Energy',
            'L_mod': 'Angular Momentum',
            'omega_mod': 'Angular Velocity',
            'tau_mod': 'Torque',
            'precession_angle_deg': 'Precession Angle'
        }
        
        for var in variables:
            fig, ax = plt.subplots(figsize=(10, 6))
            self._setup_publication_plot(fig, ax)
            
            has_data = False
            
            # Store histogram peaks for each replica to find global max
            peak_heights = []
            
            for replica, data in self.results_data.items():
                if var in data:
                    values_raw = data[var]['values'].copy()
                    
                    # Convert units for distribution
                    if var == 'E_rot':
                        values = values_raw
                        unit = 'J/mol'
                    elif var == 'L_mod':
                        values = values_raw
                        unit = 'kDa·nm²/ns'
                    elif var == 'omega_mod':
                        values = values_raw
                        unit = 'rad/ns'
                    elif var == 'tau_mod':
                        values = values_raw
                        unit = 'pN·nm'
                    elif var == 'precession_angle_deg':
                        values = values_raw
                        unit = 'degrees'
                    else:
                        values = values_raw
                        unit = ''
                    
                    if len(values) > 10:
                        # KDE on the common range of every replica, scaled by the
                        # number of frames: the curves are NOT normalised, so the
                        # area under each one is its own number of observations
                        # and the replicas can be compared directly.
                        lo, hi = self._global_range(var)
                        x_range = np.linspace(lo, hi, 500)
                        kde = stats.gaussian_kde(values)
                        y = kde(x_range) * (len(values) if not NORMALIZE else 1.0)
                        peak_heights.append(np.max(y))

                        ax.plot(x_range, y, color=colors[list(self.results_data.keys()).index(replica)],
                               linewidth=2.5, label=replica)
                        has_data = True
            
            if not has_data:
                plt.close()
                continue
            
            # common scale for every replica of this variable
            lo, hi = self._global_range(var)
            ax.set_xlim(lo, hi)
            if peak_heights:
                ax.set_ylim(0, max(peak_heights) * 1.05)

            ax.set_xlabel(f'{titles[var]} ({unit})', fontsize=16, fontweight='bold')
            ax.set_ylabel('Probability Density' if NORMALIZE else 'Counts',
                          fontsize=16, fontweight='bold')
            ax.set_title(f'{titles[var]} Distribution', fontsize=16, fontweight='bold')
            ax.legend(loc='best', fontsize=14, frameon=False)
            
            # Use plain formatting for y-axis
            ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
            ax.ticklabel_format(style='plain', axis='y', useOffset=False)
            
            plt.tight_layout()
            for fmt in ['png', 'svg']:
                plt.savefig(self.prob_distr_dir / f'rotational_{var}_distribution.{fmt}', dpi=500)
            plt.close()
    
    def plot_diffusion_summary(self):
        """Plot diffusion coefficients summary"""
        print("\n" + "="*60)
        print("Generating Diffusion Summary Plot")
        print("="*60)
        
        replicas = []
        D_vals = []
        D_errors = []
        dof_labels = []
        
        for rep, data in self.results_data.items():
            if 'diffusion' in data:
                replicas.append(rep)
                D_vals.append(data['diffusion']['D_rot_mus'])
                D_errors.append(data['diffusion']['D_rot_err_mus'])
                dof_labels.append(data['diffusion'].get('dof_name', '3 DOF'))
        
        if not replicas:
            return
        
        x = np.arange(len(replicas))
        width = 0.6
        
        fig, ax = plt.subplots(figsize=(10, 6))
        self._setup_publication_plot(fig, ax)
        
        bars = ax.bar(x, D_vals, width, yerr=D_errors, capsize=5,
                     color=plt.cm.Blues(np.linspace(0.5, 0.8, len(replicas))),
                     edgecolor='black', linewidth=1.5)
        
        ax.set_xlabel('Replica', fontsize=16, fontweight='bold')
        ax.set_ylabel('Rotational Diffusion Coefficient (μs⁻¹)', fontsize=16, fontweight='bold')
        ax.set_title(f'Rotational Diffusion Coefficients from Angular MSD\n({dof_labels[0] if dof_labels else "3 DOF"})', fontsize=16, fontweight='bold')
        ax.set_xticks(x)
        ax.set_xticklabels(replicas, fontsize=16)
        
        plt.tight_layout()
        for fmt in ['png', 'svg']:
            plt.savefig(self.diffusion_dir / f'diffusion_summary.{fmt}', dpi=500)
        plt.close()
    
    def plot_combined(self):
        """Generate combined time series + distribution plots"""
        print("\n" + "="*60)
        print("Generating Combined Plots")
        print("="*60)
        
        key_quantities = [('E_rot', 'Rotational Energy', 'J/mol'), 
                          ('L_mod', 'Angular Momentum', 'kDa·nm²/ns'),
                          ('omega_mod', 'Angular Velocity', 'rad/ns')]
        
        colors = plt.cm.Blues(np.linspace(0.4, 0.9, len(self.results_data)))
        
        for var, title, default_unit in key_quantities:
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
            self._setup_publication_plot(fig, ax1)
            self._setup_publication_plot(fig, ax2)
            
            has_data = False
            peak_heights = []
            
            # Time series plot
            for idx, (replica, data) in enumerate(self.results_data.items()):
                if var in data:
                    times_ns = data[var]['times']
                    
                    # Convert values appropriately
                    if var == 'E_rot':
                        values_converted = data[var]['values']
                        unit = 'J/mol'
                    elif var == 'L_mod':
                        values_converted = data[var]['values']
                        unit = 'kDa·nm²/ns'
                    elif var == 'omega_mod':
                        values_converted = data[var]['values']
                        unit = 'rad/ns'
                    else:
                        values_converted, unit = self._convert_units(var, data[var]['values'])
                    
                    ax1.plot(times_ns, values_converted, label=replica, 
                            color=colors[idx], linewidth=1.5, alpha=0.7)
                    has_data = True
            
            if not has_data:
                plt.close()
                continue
            
            ax1.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
            ax1.set_ylabel(f'{title} ({unit})', fontsize=16, fontweight='bold')
            ax1.set_title('Time Series', fontsize=16, fontweight='bold')
            ax1.legend(loc='best', fontsize=14, frameon=False)
            
            # Distribution plot
            for idx, (replica, data) in enumerate(self.results_data.items()):
                if var in data:
                    values_raw = data[var]['values'].copy()
                    
                    # Convert for distribution
                    if var == 'E_rot':
                        values = values_raw
                        unit = 'J/mol'
                    elif var == 'L_mod':
                        values = values_raw
                        unit = 'kDa·nm²/ns'
                    elif var == 'omega_mod':
                        values = values_raw
                        unit = 'rad/ns'
                    else:
                        values = values_raw
                        unit = default_unit
                    
                    if len(values) > 10:
                        lo, hi = self._global_range(var)
                        x_range = np.linspace(lo, hi, 500)
                        kde = stats.gaussian_kde(values)
                        y = kde(x_range) * (len(values) if not NORMALIZE else 1.0)
                        peak_heights.append(np.max(y))
                        
                        ax2.plot(x_range, y, label=replica, 
                                color=colors[idx], linewidth=2.5)
            
            lo, hi = self._global_range(var)
            ax2.set_xlim(lo, hi)
            if peak_heights:
                ax2.set_ylim(0, max(peak_heights) * 1.05)
            
            ax2.set_xlabel(f'{title} ({unit})', fontsize=16, fontweight='bold')
            ax2.set_ylabel('Probability Density' if NORMALIZE else 'Counts',
                           fontsize=16, fontweight='bold')
            ax2.set_title('Distribution', fontsize=16, fontweight='bold')
            ax2.legend(loc='best', fontsize=14, frameon=False)
            
            # Use plain formatting for y-axis
            ax2.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
            ax2.ticklabel_format(style='plain', axis='y', useOffset=False)
            
            plt.suptitle(f'{title} Analysis', fontsize=16, fontweight='bold')
            plt.tight_layout()
            
            for fmt in ['png', 'svg']:
                plt.savefig(self.combined_dir / f'rotational_combined_{var}.{fmt}', dpi=500)
            plt.close()

# ==============================
# MAIN
# ==============================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--tpr_files", nargs="+", required=True)
    parser.add_argument("--xtc_files", nargs="+", required=True)
    parser.add_argument("--start_time_ps", type=float, required=True)
    parser.add_argument("--end_time_ps", type=float, required=True)
    parser.add_argument("--df_rot", type=int, default=3, choices=[1, 2, 3],
                       help="Degrees of freedom for rotational diffusion: 1, 2, or 3. "
                            "Default 6 refers to the scaling factor (2, 4, or 6 respectively). "
                            "<θ²> = 2·D_rot·t for 1 DOF (df_rot=1), "
                            "<θ²> = 4·D_rot·t for 2 DOF (df_rot=2), "
                            "<θ²> = 6·D_rot·t for 3 DOF (df_rot=3)")
    parser.add_argument("--output_dir", default="rotational_analysis")
    parser.add_argument("--selection", default="all",
                        help="MDAnalysis selection used for every rotational "
                             "property (default: 'all', i.e. the whole system "
                             "including glycans). Use 'protein' to restrict the "
                             "analysis to the protein only.")
    parser.add_argument("--protein_only", action="store_true",
                        help="Shortcut for --selection protein: excludes glycans, "
                             "lipids, ions and water from every calculation.")
    parser.add_argument("--normalize", action="store_true",
                        help="Plot the distributions as normalised probability "
                             "densities (area = 1). By default the curves are NOT "
                             "normalised: each one is scaled by its number of "
                             "observations and every panel of a variable shares "
                             "the same axis range.")
    parser.add_argument("--min_frames", type=int, default=20,
                        help="Minimum number of incremental rotations required to "
                             "estimate the rotational diffusion coefficient "
                             "(default: 20).")

    args = parser.parse_args()

    global NORMALIZE
    NORMALIZE = args.normalize

    if args.protein_only:
        args.selection = "protein"
    print(f"Atom selection: {args.selection}")

    # Validate df_rot
    if args.df_rot not in [1, 2, 3]:
        raise ValueError(f"df_rot must be 1, 2, or 3. Got {args.df_rot}")

    os.makedirs(args.output_dir, exist_ok=True)

    jobs = []
    for i, (tpr, xtc) in enumerate(zip(args.tpr_files, args.xtc_files), start=1):
        jobs.append((tpr, xtc, args.start_time_ps, args.end_time_ps, i,
                     args.output_dir, args.selection))

    outputs = [None] * len(jobs)
    
    with ProcessPoolExecutor(max_workers=len(jobs)) as executor:
        future_to_index = {executor.submit(process_replica, job): i for i, job in enumerate(jobs)}
        for future in as_completed(future_to_index):
            idx = future_to_index[future]
            outputs[idx] = future.result()
    
    outputs = [out for out in outputs if out is not None]

    # ==============================
    # STATISTICS & POST-PROCESSING
    # ==============================

    results_data = {}
    summary_rows = []

    for i, file in enumerate(outputs):
        data = np.genfromtxt(file, names=True, delimiter="\t")
        replica_name = f"rep{i+1}"
        
        results_data[replica_name] = {}
        
        for col in data.dtype.names:
            results_data[replica_name][col] = {
                'times': data["time_ns"],
                'values': data[col]
            }
        
        times = data["time_ns"]
        tau_x, tau_y, tau_z, tau_mod = compute_torque(
            times, data["Lx_kDa_nm2_ns"], data["Ly_kDa_nm2_ns"], data["Lz_kDa_nm2_ns"])
        results_data[replica_name]['tau_mod'] = {'times': times, 'values': tau_mod}
        
        theta_rad, theta_deg, omega_perp_mod = compute_precession(
            data["Lx_kDa_nm2_ns"], data["Ly_kDa_nm2_ns"], data["Lz_kDa_nm2_ns"],
            data["omega_x_rad_ns"], data["omega_y_rad_ns"], data["omega_z_rad_ns"]
        )
        results_data[replica_name]['precession_angle_deg'] = {'times': times, 'values': theta_deg}
        results_data[replica_name]['omega_perp_mod'] = {'times': times, 'values': omega_perp_mod}
        
        # canonical aliases so that the plots find the expected keys
        alias = {'E_rot_J_mol': ('E_rot', 'E_rot_over_kT'),
                 'L_mod_kDa_nm2_ns': ('L_mod',),
                 'omega_mod_rad_ns': ('omega_mod',)}
        for col, names in alias.items():
            if col in data.dtype.names:
                for nm in names:
                    results_data[replica_name][nm] = {
                        'times': times, 'values': data[col]}
        
        summary_rows.append({
            "replica": replica_name,
            "E_mean_J_mol": np.mean(data["E_rot_J_mol"]),
            "E_sd_J_mol": np.std(data["E_rot_J_mol"]),
            "L_mod_mean_kDa_nm2_ns": np.mean(data["L_mod_kDa_nm2_ns"]),
            "L_mod_sd_kDa_nm2_ns": np.std(data["L_mod_kDa_nm2_ns"]),
            "omega_mod_mean_rad_ns": np.mean(data["omega_mod_rad_ns"]),
            "omega_mod_sd_rad_ns": np.std(data["omega_mod_rad_ns"]),
            "tau_mean_pN_nm": np.mean(tau_mod),
            "precession_angle_mean_deg": np.mean(theta_deg)
        })

    summary_file = os.path.join(args.output_dir, "TSV", "summary.tsv")
    os.makedirs(os.path.dirname(summary_file), exist_ok=True)
    
    with open(summary_file, "w") as f:
        writer = csv.DictWriter(f, fieldnames=summary_rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    # ==============================
    # TUKEY HSD FOR ALL PARAMETERS
    # ==============================
    
    print("\n" + "="*60)
    print("Performing Tukey HSD tests for all parameters")
    print("="*60)
    
    tukey_results = {}
    parameters = ['E_rot', 'L_mod', 'omega_mod', 'tau_mod', 'precession_angle_deg']
    
    for param in parameters:
        all_vals = []
        groups = []
        
        for rep, data in results_data.items():
            if param in data:
                vals = data[param]['values']
                all_vals.extend(vals)
                groups.extend([rep] * len(vals))
        
        if len(all_vals) > 0 and len(set(groups)) >= 2:
            tukey_results[param] = pairwise_tukeyhsd(all_vals, groups)
            print(f"  {param}: completed")
        elif len(set(groups)) < 2:
            print(f"  {param}: skipped (a single replica provides no groups "
                  f"to compare)")
    
    tukey_file = os.path.join(args.output_dir, "TSV", "tukey_all_parameters.tsv")
    with open(tukey_file, "w") as f:
        for param, res in tukey_results.items():
            f.write(f"\n=== {param} ===\n")
            f.write(str(res))
            f.write("\n\n")

    # ==============================
    # ROTATIONAL DIFFUSION ANALYSIS (ANGULAR MSD)
    # ==============================

    print("\n" + "="*60)
    print("Computing Rotational Diffusion via Angular MSD")
    print("="*60)
    
    # Map df_rot to description
    if args.df_rot == 1:
        dof_desc = "1 DOF: ⟨θ²⟩ = 2·D_rot·t"
    elif args.df_rot == 2:
        dof_desc = "2 DOF: ⟨θ²⟩ = 4·D_rot·t"
    else:
        dof_desc = "3 DOF: ⟨θ²⟩ = 6·D_rot·t"
    
    print(f"Using {dof_desc}")

    diffusion_summary = []

    for i, (tpr, xtc) in enumerate(zip(args.tpr_files, args.xtc_files)):
        replica_name = f"rep{i+1}"
        print(f"  Processing {replica_name}...")
        
        try:
            diff_result = compute_rotational_diffusion_from_trajectory(
                tpr, xtc, args.start_time_ps, args.end_time_ps, args.df_rot,
                selection=args.selection, min_frames=args.min_frames
            )

            if diff_result is None:
                continue

            results_data[replica_name]['diffusion'] = diff_result
            
            diffusion_summary.append({
                'replica': replica_name,
                'df_rot': diff_result['df_rot'],
                'scaling_factor': diff_result['scaling_factor'],
                'dof_name': diff_result['dof_name'],
                'D_rot_mus': diff_result['D_rot_mus'],
                'D_rot_error_mus': diff_result['D_rot_err_mus'],
                'tau_c_ns': diff_result['tau_c_ns'],
                'tau_c_error_ns': diff_result['tau_c_err_ns'],
                'r_squared': diff_result['r_squared'],
                'dt_ns': diff_result['dt_ps'] / 1000.0,
                'n_frames': diff_result['n_frames']
            })
            
            print(f"    {diff_result['dof_name']}: D_rot = "
                  f"{diff_result['D_rot_mus']:.3f} ± "
                  f"{diff_result['D_rot_err_mus']:.3f} μs⁻¹   "
                  f"τ_c = {diff_result['tau_c_ns']:.1f} ± "
                  f"{diff_result['tau_c_err_ns']:.1f} ns")
            print(f"    R² = {diff_result['r_squared']:.4f}")
            
        except Exception as e:
            print(f"    ERROR: {e}")
            import traceback
            traceback.print_exc()
            continue

    if diffusion_summary:
        diffusion_file = os.path.join(args.output_dir, "TSV", "diffusion_summary.tsv")
        with open(diffusion_file, "w") as f:
            writer = csv.DictWriter(f, fieldnames=diffusion_summary[0].keys(), delimiter="\t")
            writer.writeheader()
            writer.writerows(diffusion_summary)

    # Report
    report = f"""
Rotational Dynamics Statistical Report
======================================

Temperature: {TEMP_K} K
RT = {KB_T * AVOGADRO:.0f} J/mol  (the scale to read rotational energies against)
1 kDa·nm²/ns = {KDA_NM2_PER_NS:.3e} kg·m²/s

Units Conversion:
- Energy: J → J/mol
- Angular Velocity: rad/s → rad/ns
- Torque: N·m → pN·nm
- Angular Momentum: kg·m²/s → kDa·nm²/ns

Methodology for Rotational Diffusion:
- Angular Mean Square Displacement (MSD) method
- {dof_desc}
- Diffusion coefficient from linear fit to initial regime

Angular MSD Results:
===================
"""

    for row in diffusion_summary:
        report += f"\n{row['replica']}:\n"
        report += f"  {row['dof_name']}\n"
        report += f"  D_rot = {row['D_rot_mus']:.3f} ± {row['D_rot_error_mus']:.3f} μs⁻¹\n"
        report += f"  τ_c = {row['tau_c_ns']:.1f} ± {row['tau_c_error_ns']:.1f} ns\n"
        report += f"  R² (fit quality) = {row['r_squared']:.4f}\n"
        report += f"  dt = {row['dt_ns']:.3f} ns, frames = {row['n_frames']}\n"

    report += "\nTukey HSD Results (Multiple comparisons):\n"
    report += "=" * 40 + "\n"

    for param, res in tukey_results.items():
        report += f"\n{param}:\n"
        report += str(res)
        report += "\n"

    report += "\nInterpretation: reject == True → significantly different\n"

    report_file = os.path.join(args.output_dir, "report.txt")
    with open(report_file, "w") as f:
        f.write(report)

    # ==============================
    # GENERATE FIGURES
    # ==============================
    
    plotter = RotationalPlotter(args.output_dir, results_data)
    plotter.plot_time_series()
    plotter.plot_angular_msd()
    plotter.plot_angular_msd_individual()
    plotter.plot_distributions()
    plotter.plot_diffusion_summary()
    plotter.plot_combined()

if __name__ == "__main__":
    main()

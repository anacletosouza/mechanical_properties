import MDAnalysis as mda
import numpy as np
import argparse
import os
import csv
from tqdm import tqdm
from concurrent.futures import ProcessPoolExecutor, as_completed
from statsmodels.stats.multicomp import pairwise_tukeyhsd
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, ScalarFormatter, MultipleLocator, FormatStrFormatter, MaxNLocator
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
        residues = P_block + O_block
        atoms = sum([res.atoms for res in residues])
        chains.append(atoms)

    return chains

# ==============================
# PARSE CHAIN SELECTIONS (COM CORREÇÃO DE OFFSET)
# ==============================

def parse_chain_selection(selection_str, chains_dict):
    """
    Parse chain selection like 'A:319:541,B:319:541,C:319:541'
    CORRIGIDO: Agora lida com offset de resids por chain
    """
    if not selection_str:
        return []
    
    selected_atoms = []
    parts = selection_str.split(',')
    
    for part in parts:
        if ':' in part:
            chain_id, start_res, end_res = part.split(':')
            start_res = int(start_res)
            end_res = int(end_res)
            
            if chain_id in chains_dict:
                chain_atoms = chains_dict[chain_id]
                
                chain_resids = [r.resid for r in chain_atoms.residues]
                if not chain_resids:
                    continue
                    
                min_resid = min(chain_resids)
                
                global_start = min_resid + start_res - 1
                global_end = min_resid + end_res - 1
                
                for residue in chain_atoms.residues:
                    if global_start <= residue.resid <= global_end:
                        selected_atoms.extend(residue.atoms)
    
    return selected_atoms

def parse_pivot_selection(selection_str, chains_dict):
    """
    Parse pivot selection like 'A:319,B:320,C:319'
    CORRIGIDO: Agora lida com offset de resids por chain
    """
    if not selection_str:
        return None
    
    selected_atoms = []
    parts = selection_str.split(',')
    
    for part in parts:
        if ':' in part:
            chain_id, resid = part.split(':')
            resid = int(resid)
            
            if chain_id in chains_dict:
                chain_atoms = chains_dict[chain_id]
                
                chain_resids = [r.resid for r in chain_atoms.residues]
                if not chain_resids:
                    continue
                    
                min_resid = min(chain_resids)
                
                global_resid = min_resid + resid - 1
                
                for residue in chain_atoms.residues:
                    if residue.resid == global_resid:
                        selected_atoms.extend(residue.atoms)
                        break
    
    if selected_atoms:
        return selected_atoms
    return None

def get_default_pivot(chains_dict):
    """Get default pivot as center of mass of smallest residue in each chain"""
    pivot_atoms = []
    for chain in chains_dict.values():
        min_resid = min(chain.residues, key=lambda r: r.resid)
        pivot_atoms.extend(min_resid.atoms)
    return pivot_atoms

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

def compute_vector_angle(v1, v2):
    """Compute angle between two vectors in degrees"""
    v1_norm = np.linalg.norm(v1)
    v2_norm = np.linalg.norm(v2)
    
    if v1_norm == 0 or v2_norm == 0:
        return 0.0
    
    cos_theta = np.dot(v1, v2) / (v1_norm * v2_norm)
    cos_theta = np.clip(cos_theta, -1, 1)
    theta_rad = np.arccos(cos_theta)
    theta_deg = theta_rad * 180 / np.pi
    
    return theta_deg

def compute_intrinsic_rotation(atom_group, prev_pos, current_pos, masses, dt_ps):
    """Intrinsic rotation (spin) of the atom group, in SI units.

    Positions arrive in angstrom and masses in amu and are converted here, as
    compute_rotational already does. Without the conversion the angular
    velocity is still correct, because the angstrom and amu factors cancel in
    I^-1 L, but the angular momentum and the rotational energy are not: they
    come out in amu*A^2/s and amu*A^2/s^2, about 1.7e-47 away from SI.
    """
    current_pos = current_pos * ANGSTROM_TO_M
    prev_pos = prev_pos * ANGSTROM_TO_M
    masses = masses * AMU_TO_KG

    com = np.average(current_pos, axis=0, weights=masses)
    com_prev = np.average(prev_pos, axis=0, weights=masses)
    
    r = current_pos - com
    r_prev = prev_pos - com_prev
    
    dt = dt_ps * PS_TO_S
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
    
    return L, omega, E

def compute_intrinsic_quantities(atom_group, prev_pos, current_pos, masses, dt_ps):
    """Compute intrinsic rotational quantities with proper units"""
    L, omega, E = compute_intrinsic_rotation(atom_group, prev_pos, current_pos, masses, dt_ps)
    
    tau = np.zeros(3)
    
    # reported on the kDa, nm, ns scales; nothing normalised by kB*T or hbar
    return {
        'L': L / KDA_NM2_PER_NS,
        'L_mod': np.linalg.norm(L) / KDA_NM2_PER_NS,
        'omega': omega * 1e-9,
        'omega_mod': np.linalg.norm(omega) * 1e-9,
        'E': E * AVOGADRO,
        'tau': tau,
        'tau_mod': 0
    }

# ==============================
# TORQUE AND PRECESSION
# ==============================

def compute_torque(times, Lx, Ly, Lz):
    """Compute torque as dL/dt"""
    dt_s = np.mean(np.diff(times)) * 1e-12
    if len(Lx) > 2:
        tau_x = np.gradient(Lx, dt_s)
        tau_y = np.gradient(Ly, dt_s)
        tau_z = np.gradient(Lz, dt_s)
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
    
    return theta_rad, theta_deg

# ==============================
# PROCESS REPLICA
# ==============================

def process_replica(args_tuple):
    (tpr, xtc, start, end, rep_id, output_dir, 
     chains_vector_v1, chains_vector_v2, pivot_v1, pivot_v2, complement_theta) = args_tuple

    u = mda.Universe(tpr, xtc)
    dt_ps = u.trajectory.dt
    
    if dt_ps == 0:
        raise ValueError(f"dt_ps is zero — trajectory issue in {tpr}")
    
    print(f"  dt_ps = {dt_ps}")
    
    chains = detect_chains(u)
    chains_dict = {chr(65+i): chain for i, chain in enumerate(chains)}
    
    v1_atoms_list = parse_chain_selection(chains_vector_v1, chains_dict)
    v2_atoms_list = parse_chain_selection(chains_vector_v2, chains_dict)
    
    if not v1_atoms_list or not v2_atoms_list:
        raise ValueError(f"Could not parse atom selections")
    
    v1_atoms = mda.AtomGroup(v1_atoms_list)
    v2_atoms = mda.AtomGroup(v2_atoms_list)
    
    if pivot_v1:
        pivot_v1_atoms_list = parse_pivot_selection(pivot_v1, chains_dict)
    else:
        pivot_v1_atoms_list = get_default_pivot(chains_dict)
    
    if pivot_v2:
        pivot_v2_atoms_list = parse_pivot_selection(pivot_v2, chains_dict)
    else:
        pivot_v2_atoms_list = get_default_pivot(chains_dict)
    
    pivot_v1_atoms = mda.AtomGroup(pivot_v1_atoms_list) if pivot_v1_atoms_list else None
    pivot_v2_atoms = mda.AtomGroup(pivot_v2_atoms_list) if pivot_v2_atoms_list else None
    
    tsv_dir = os.path.join(output_dir, "TSV")
    os.makedirs(tsv_dir, exist_ok=True)
    
    outfile = os.path.join(tsv_dir, f"rep{rep_id}_timeseries.tsv")
    
    prev_pos_v1 = None
    prev_pos_v2 = None
    prev_theta = None
    prev_time = None
    
    with open(outfile, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        
        header = [
            "time_ps",
            "v1_Lx", "v1_Ly", "v1_Lz", "v1_L_mod",
            "v1_omega_x", "v1_omega_y", "v1_omega_z", "v1_omega_mod",
            "v1_E_rot",
            "v2_Lx", "v2_Ly", "v2_Lz", "v2_L_mod",
            "v2_omega_x", "v2_omega_y", "v2_omega_z", "v2_omega_mod",
            "v2_E_rot",
            "theta_deg", "dtheta_dt_rad_per_ns"
        ]
        writer.writerow(header)
        
        for ts in tqdm(u.trajectory, desc=f"Replica {rep_id}", position=rep_id, leave=False):
            t = ts.time
            
            if t < start:
                prev_pos_v1 = v1_atoms.positions.copy()
                prev_pos_v2 = v2_atoms.positions.copy()
                prev_time = t
                continue
            
            if t > end:
                break
            
            pos_v1 = v1_atoms.positions.copy()
            pos_v2 = v2_atoms.positions.copy()
            
            masses_v1 = get_masses(v1_atoms)
            masses_v2 = get_masses(v2_atoms)
            
            com_v1 = np.average(pos_v1, axis=0, weights=masses_v1)
            com_v2 = np.average(pos_v2, axis=0, weights=masses_v2)
            
            if pivot_v1_atoms:
                pivot_pos_v1 = np.average(pivot_v1_atoms.positions, axis=0)
            else:
                pivot_pos_v1 = np.average(pos_v1, axis=0, weights=masses_v1)
            
            if pivot_v2_atoms:
                pivot_pos_v2 = np.average(pivot_v2_atoms.positions, axis=0)
            else:
                pivot_pos_v2 = np.average(pos_v2, axis=0, weights=masses_v2)
            
            vector_v1 = com_v1 - pivot_pos_v1
            vector_v2 = com_v2 - pivot_pos_v2
            
            theta_deg = compute_vector_angle(vector_v1, vector_v2)
            
            if complement_theta:
                theta_deg = 180 - theta_deg
            
            if prev_theta is not None and prev_time is not None:
                delta_t_ns = (t - prev_time) / 1000.0
                delta_theta_rad = np.radians(theta_deg - prev_theta)
                dtheta_dt = delta_theta_rad / delta_t_ns if delta_t_ns > 0 else 0
            else:
                dtheta_dt = 0
            
            if prev_pos_v1 is not None:
                v1_quant = compute_intrinsic_quantities(
                    v1_atoms, prev_pos_v1, pos_v1, masses_v1, dt_ps
                )
            else:
                v1_quant = {
                    'L': np.zeros(3), 'L_mod': 0,
                    'omega': np.zeros(3), 'omega_mod': 0,
                    'E': 0, 'tau': np.zeros(3), 'tau_mod': 0
                }
            
            if prev_pos_v2 is not None:
                v2_quant = compute_intrinsic_quantities(
                    v2_atoms, prev_pos_v2, pos_v2, masses_v2, dt_ps
                )
            else:
                v2_quant = {
                    'L': np.zeros(3), 'L_mod': 0,
                    'omega': np.zeros(3), 'omega_mod': 0,
                    'E': 0, 'tau': np.zeros(3), 'tau_mod': 0
                }
            
            row = [
                t,
                v1_quant['L'][0], v1_quant['L'][1], v1_quant['L'][2], v1_quant['L_mod'],
                v1_quant['omega'][0], v1_quant['omega'][1], v1_quant['omega'][2], v1_quant['omega_mod'],
                v1_quant['E'],
                v2_quant['L'][0], v2_quant['L'][1], v2_quant['L'][2], v2_quant['L_mod'],
                v2_quant['omega'][0], v2_quant['omega'][1], v2_quant['omega'][2], v2_quant['omega_mod'],
                v2_quant['E'],
                theta_deg, dtheta_dt
            ]
            
            writer.writerow(row)
            
            prev_pos_v1 = pos_v1.copy()
            prev_pos_v2 = pos_v2.copy()
            prev_theta = theta_deg
            prev_time = t
    
    return outfile

# ==============================
# ROTATIONAL DIFFUSION ANALYSIS - ANGULAR MSD METHOD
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

def compute_angular_msd(rotations, dt_ps, max_lag_time_ps):
    """
    Compute Mean Square Angular Displacement
    ⟨θ²(t)⟩ = 2 D_rot t
    
    Returns:
    lags_ps: lag times in picoseconds
    msd: mean square angular displacement (rad²)
    msd_std: standard error of the mean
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

def fit_diffusion_from_msd(lags_ps, msd):
    """
    Extract rotational diffusion coefficient from MSD
    ⟨θ²(t)⟩ = 2 D_rot t
    
    For 3D rotational diffusion: ⟨θ²(t)⟩ = 6 D_rot t (for small angles)
    Here we use the 1D/2D interpretation: ⟨θ²(t)⟩ = 2 D_rot t
    """
    t_seconds = lags_ps * PS_TO_S
    
    # Use initial linear regime (first 20-30% of data)
    n_fit = max(5, min(len(t_seconds) // 5, 30))
    
    def linear_model(t, D):
        return 2 * D * t
    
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

def compute_rotational_diffusion_from_trajectory(tpr_file, xtc_file, start_ps, end_ps, atom_group):
    """
    Compute rotational diffusion coefficient from MD trajectory using angular MSD
    CORRIGIDO: Usa AtomGroup diretamente em vez de seleção de string
    """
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
    
    # Usar AtomGroup fornecido diretamente
    sel = u.atoms[atom_group.indices]
    if len(sel) < 3:
        raise ValueError(f"Not enough atoms selected: {len(sel)}")
    
    # Compute incremental rotations
    rotations = []
    prev_pos = None
    
    for ts in tqdm(u.trajectory[start_idx:end_idx], desc="  Computing rotations"):
        current_pos = sel.positions.copy()
        
        if prev_pos is not None:
            R = compute_rotation_matrix_from_displacement(prev_pos, current_pos)
            #angle = rotation_angle_from_matrix(R)
            #print(f"Rotation angle (rad): {angle}")
            rotations.append(R)
        
        prev_pos = current_pos.copy()
    
    rotations = np.array(rotations)
    dt_ps = u.trajectory.dt
    
    if dt_ps == 0:
        raise ValueError(f"dt_ps is zero — trajectory issue")
    
    if len(rotations) < 100:
        raise ValueError(f"Not enough frames: {len(rotations)}")
    
    # Compute angular MSD
    max_lag_ps = min(20000, len(rotations) * dt_ps / 4)  # Max 20 ns or 1/4 of trajectory
    lags_ps, msd, msd_std = compute_angular_msd(rotations, dt_ps, max_lag_ps)
    
    # Fit diffusion coefficient
    D_rot, D_err, r2 = fit_diffusion_from_msd(lags_ps, msd)
    
    return {
        'D_rot': D_rot,
        'D_rot_error': D_err,
        'D_rot_mus': D_rot / 1e6,  # Convert to μs⁻¹
        'D_rot_ns': D_rot * 1e9,    # Convert to ns⁻¹
        'r_squared': r2,
        'lags_ps': lags_ps,
        'msd': msd,
        'msd_std': msd_std,
        'dt_ps': dt_ps,
        'n_frames': len(rotations)
    }

# ==============================
# PLOTTING CLASS
# ==============================

class VectorAnalysisPlotter:
    def __init__(self, output_dir, results_data):
        self.output_dir = Path(output_dir)
        self.results_data = results_data
        
        # Precompute means for normalization
        self.means = self._compute_means()
        
        self.figures_dir = self.output_dir / "FIGURES"
        self.timeseries_dir = self.figures_dir / "TIME_SERIES"
        self.prob_distr_dir = self.figures_dir / "PROB_DISTR"
        self.diffusion_dir = self.figures_dir / "DIFFUSION"
        self.combined_dir = self.figures_dir / "COMBINED"
        
        self.timeseries_dir.mkdir(parents=True, exist_ok=True)
        self.prob_distr_dir.mkdir(parents=True, exist_ok=True)
        self.diffusion_dir.mkdir(parents=True, exist_ok=True)
        self.combined_dir.mkdir(parents=True, exist_ok=True)
        
        plt.rcParams['font.size'] = 16
        plt.rcParams['axes.labelsize'] = 16
        plt.rcParams['axes.titlesize'] = 16
        plt.rcParams['xtick.labelsize'] = 16
        plt.rcParams['ytick.labelsize'] = 16
        plt.rcParams['legend.fontsize'] = 14
    
    def _compute_means(self):
        """Compute mean values for each variable and replica (in SI units)"""
        means = {}
        
        for replica, data in self.results_data.items():
            means[replica] = {}
            
            # Energia (Joules)
            if 'v1_E_rot' in data:
                means[replica]['v1_E_mean'] = np.mean(data['v1_E_rot']['values'])
            if 'v2_E_rot' in data:
                means[replica]['v2_E_mean'] = np.mean(data['v2_E_rot']['values'])
            
            # Momento angular (kg·m²/s)
            if 'v1_L_mod' in data:
                means[replica]['v1_L_mean'] = np.mean(data['v1_L_mod']['values'])
            if 'v2_L_mod' in data:
                means[replica]['v2_L_mean'] = np.mean(data['v2_L_mod']['values'])
        
        # Compute torque means from derivative
        for replica, data in self.results_data.items():
            for prefix in ['v1', 'v2']:
                if f'{prefix}_Lx' in data:
                    Lx = data[f'{prefix}_Lx']['values']
                    Ly = data[f'{prefix}_Ly']['values']
                    Lz = data[f'{prefix}_Lz']['values']
                    times = data[f'{prefix}_Lx']['times']
                    _, _, _, tau_mod = compute_torque(times, Lx, Ly, Lz)
                    means[replica][f'{prefix}_tau_mean'] = np.mean(tau_mod)
                    # Store torque values for later use
                    data[f'{prefix}_tau_mod'] = {'times': times, 'values': tau_mod}
        
        return means
    
    def _setup_publication_plot(self, fig, ax):
        """Setup publication-ready plot parameters"""
        ax.grid(False)
        ax.tick_params(axis='both', which='major', labelsize=16, width=1.5, length=8)
        ax.tick_params(axis='both', which='minor', labelsize=14, width=1, length=4)
        for spine in ax.spines.values():
            spine.set_linewidth(1.5)
        
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.ticklabel_format(style='scientific', axis='y', scilimits=(-2, 2))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.yaxis.get_offset_text().set_fontsize(14)
        ax.xaxis.get_offset_text().set_fontsize(14)
    
    def _add_mean_box(self, ax, mean_value, unit, loc='upper right'):
        """Add a text box with mean value"""
        mean_text = f'Mean = {mean_value:.3e} {unit}'
        props = dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='gray')
        ax.text(0.95, 0.95, mean_text, transform=ax.transAxes, fontsize=12,
                verticalalignment='top', horizontalalignment='right',
                bbox=props)
    
    def _get_si_unit(self, var):
        """Get SI unit for variable"""
        if 'E_rot' in var:
            return 'J'
        elif 'L_mod' in var:
            return 'kg·m²/s'
        elif 'tau_mod' in var:
            return 'N·m'
        return ''
    
    def plot_time_series(self):
        """Generate time series plots with normalized values (X/X_mean)"""
        print("\n" + "="*60)
        print("Generating Time Series Plots")
        print("="*60)
        
        colors = plt.cm.Blues(np.linspace(0.4, 0.9, len(self.results_data)))
        
        for prefix in ['v1', 'v2']:
            quantities = [
                (f'{prefix}_E_rot', 'Rotational Energy'),
                (f'{prefix}_L_mod', 'Angular Momentum'),
                (f'{prefix}_tau_mod', 'Torque')
            ]
            
            for var, title in quantities:
                fig, ax = plt.subplots(figsize=(12, 6))
                self._setup_publication_plot(fig, ax)
                
                for idx, (replica, data) in enumerate(self.results_data.items()):
                    if var in data:
                        times_ns = data[var]['times'] / 1000
                        values = data[var]['values']
                        
                        # Normalize by mean
                        mean_key = var.replace('_mod', '_mean')
                        mean_val = self.means[replica].get(mean_key, 1.0)
                        norm_values = values / mean_val
                        
                        ax.plot(times_ns, norm_values, label=replica, 
                               color=colors[idx], linewidth=1.5, alpha=0.7)
                
                ax.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
                ax.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
                ax.set_ylabel(f'{title} (⟨{title}⟩$^{{-1}}$)', fontsize=16, fontweight='bold')
                ax.set_title(f'{title} Time Series - {prefix.upper()}', fontsize=16, fontweight='bold')
                ax.axhline(y=1.0, color='red', linestyle='--', linewidth=1, alpha=0.5)
                ax.legend(loc='best', fontsize=14, frameon=False)
                
                plt.tight_layout()
                for fmt in ['png', 'svg']:
                    plt.savefig(self.timeseries_dir / f'{var}_timeseries_norm.{fmt}', dpi=500)
                plt.close()
        
        # Theta angle time series (not normalized)
        fig, ax = plt.subplots(figsize=(12, 6))
        self._setup_publication_plot(fig, ax)
        
        for idx, (replica, data) in enumerate(self.results_data.items()):
            if 'theta_deg' in data:
                times_ns = data['theta_deg']['times'] / 1000
                ax.plot(times_ns, data['theta_deg']['values'], label=replica,
                       color=colors[idx], linewidth=1.5, alpha=0.7)
        
        ax.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
        ax.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
        ax.set_ylabel('θ (°)', fontsize=16, fontweight='bold')
        ax.set_title('Angle Between Vectors Time Series', fontsize=16, fontweight='bold')
        ax.legend(loc='best', fontsize=14, frameon=False)
        
        plt.tight_layout()
        for fmt in ['png', 'svg']:
            plt.savefig(self.timeseries_dir / f'theta_angle_timeseries.{fmt}', dpi=500)
        plt.close()
    
    def plot_distributions(self):
        """Generate probability distribution plots with normalized values"""
        print("\n" + "="*60)
        print("Generating Distribution Plots")
        print("="*60)
        
        colors = plt.cm.Blues(np.linspace(0.4, 0.9, len(self.results_data)))
        
        for prefix in ['v1', 'v2']:
            variables = [
                (f'{prefix}_E_rot', 'Rotational Energy'),
                (f'{prefix}_L_mod', 'Angular Momentum'),
                (f'{prefix}_tau_mod', 'Torque')
            ]
            
            for var, title in variables:
                fig, ax = plt.subplots(figsize=(10, 6))
                self._setup_publication_plot(fig, ax)
                
                for idx, (replica, data) in enumerate(self.results_data.items()):
                    if var in data:
                        values = data[var]['values']
                        
                        # Normalize by mean
                        mean_key = var.replace('_mod', '_mean')
                        mean_val = self.means[replica].get(mean_key, 1.0)
                        norm_values = values / mean_val
                        
                        if len(norm_values) > 10:
                            # Remove outliers for KDE
                            norm_values = np.clip(norm_values, 
                                                 np.percentile(norm_values, 1), 
                                                 np.percentile(norm_values, 99))
                            kde = stats.gaussian_kde(norm_values)
                            x_range = np.linspace(norm_values.min(), norm_values.max(), 500)
                            y = kde(x_range)
                            
                            ax.plot(x_range, y, color=colors[idx], linewidth=2.5, label=replica)
                            
                            # Add mean box with SI value
                            si_unit = self._get_si_unit(var)
                            si_mean = mean_val
                            self._add_mean_box(ax, si_mean, si_unit)
                
                ax.xaxis.set_major_formatter(ScalarFormatter())
                ax.ticklabel_format(style='scientific', axis='x', scilimits=(-2, 2))
                ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
                ax.xaxis.get_offset_text().set_fontsize(14)
                
                ax.set_xlabel(f'{title} (⟨{title}⟩$^{{-1}}$)', fontsize=16, fontweight='bold')
                ax.set_ylabel('Probability Density', fontsize=16, fontweight='bold')
                ax.set_title(f'{title} Distribution - {prefix.upper()}', fontsize=16, fontweight='bold')
                ax.axvline(x=1.0, color='red', linestyle='--', linewidth=1.5, alpha=0.5)
                ax.legend(loc='best', fontsize=14, frameon=False)
                
                plt.tight_layout()
                for fmt in ['png', 'svg']:
                    plt.savefig(self.prob_distr_dir / f'{var}_distribution_norm.{fmt}', dpi=500)
                plt.close()
        
        # Theta angle distribution (not normalized)
        fig, ax = plt.subplots(figsize=(10, 6))
        self._setup_publication_plot(fig, ax)
        
        for idx, (replica, data) in enumerate(self.results_data.items()):
            if 'theta_deg' in data:
                values = data['theta_deg']['values']
                if len(values) > 10:
                    kde = stats.gaussian_kde(values)
                    x_range = np.linspace(values.min(), values.max(), 500)
                    y = kde(x_range)
                    ax.plot(x_range, y, color=colors[idx], linewidth=2.5, label=replica)
                    
                    # Add mean box
                    theta_mean = np.mean(values)
                    self._add_mean_box(ax, theta_mean, '°')
        
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.ticklabel_format(style='scientific', axis='x', scilimits=(-2, 2))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.xaxis.get_offset_text().set_fontsize(14)
        
        ax.set_xlabel('θ (°)', fontsize=16, fontweight='bold')
        ax.set_ylabel('Probability Density', fontsize=16, fontweight='bold')
        ax.set_title('Angle Between Vectors Distribution', fontsize=16, fontweight='bold')
        ax.legend(loc='best', fontsize=14, frameon=False)
        
        plt.tight_layout()
        for fmt in ['png', 'svg']:
            plt.savefig(self.prob_distr_dir / f'theta_angle_distribution.{fmt}', dpi=500)
        plt.close()
    
    def plot_angular_msd(self, diffusion_results):
        """Generate angular MSD plots"""
        print("\n" + "="*60)
        print("Generating Angular MSD Plots")
        print("="*60)
        
        colors = plt.cm.Blues(np.linspace(0.4, 0.9, len(diffusion_results)))
        
        for system in ['v1', 'v2']:
            fig, ax = plt.subplots(figsize=(10, 8))
            self._setup_publication_plot(fig, ax)
            
            for idx, (replica, diff_data) in enumerate(diffusion_results.items()):
                if system in diff_data:
                    diff = diff_data[system]
                    lags_ns = diff['lags_ps'] / 1000
                    msd = diff['msd']
                    msd_std = diff['msd_std']
                    D_rot = diff['D_rot']
                    r2 = diff['r_squared']
                    
                    ax.errorbar(lags_ns, msd, yerr=msd_std, 
                               color=colors[idx], linewidth=2, capsize=3,
                               label=f"{replica} (D={D_rot/1e6:.2f} μs⁻¹, R²={r2:.3f})")
                    
                    n_fit = min(30, len(lags_ns))
                    t_sec = diff['lags_ps'][:n_fit] * PS_TO_S
                    fit_line = 2 * D_rot * t_sec
                    ax.plot(lags_ns[:n_fit], fit_line, 
                           '--', color=colors[idx], alpha=0.5, linewidth=1.5)
            
            ax.set_xlabel('Lag Time (ns)', fontsize=16, fontweight='bold')
            ax.set_ylabel('⟨θ²(t)⟩ (rad²)', fontsize=16, fontweight='bold')
            ax.set_title(f'Angular Mean Square Displacement - {system.upper()}', fontsize=16, fontweight='bold')
            ax.legend(loc='best', fontsize=14, frameon=False)
            ax.set_xlim(0, None)
            ax.set_ylim(0, None)
            
            plt.tight_layout()
            for fmt in ['png', 'svg']:
                plt.savefig(self.diffusion_dir / f'angular_msd_{system}.{fmt}', dpi=500)
            plt.close()
    
    def plot_diffusion_summary(self, diffusion_results):
        """Plot diffusion coefficients summary"""
        print("\n" + "="*60)
        print("Generating Diffusion Summary Plot")
        print("="*60)
        
        replicas = list(diffusion_results.keys())
        
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
        self._setup_publication_plot(fig, ax1)
        self._setup_publication_plot(fig, ax2)
        
        v1_D = []
        v1_errors = []
        v1_r2 = []
        v2_D = []
        v2_errors = []
        v2_r2 = []
        
        for rep in replicas:
            if 'v1' in diffusion_results[rep]:
                v1_D.append(diffusion_results[rep]['v1']['D_rot_mus'])
                v1_errors.append(diffusion_results[rep]['v1']['D_rot_error'] / 1e6)
                v1_r2.append(diffusion_results[rep]['v1']['r_squared'])
            else:
                v1_D.append(0)
                v1_errors.append(0)
                v1_r2.append(0)
            
            if 'v2' in diffusion_results[rep]:
                v2_D.append(diffusion_results[rep]['v2']['D_rot_mus'])
                v2_errors.append(diffusion_results[rep]['v2']['D_rot_error'] / 1e6)
                v2_r2.append(diffusion_results[rep]['v2']['r_squared'])
            else:
                v2_D.append(0)
                v2_errors.append(0)
                v2_r2.append(0)
        
        x = np.arange(len(replicas))
        width = 0.35
        
        ax1.bar(x - width/2, v1_D, width, yerr=v1_errors, capsize=5,
                color='steelblue', edgecolor='black', linewidth=1.5,
                label='Vector v1')
        ax1.bar(x + width/2, v2_D, width, yerr=v2_errors, capsize=5,
                color='lightblue', edgecolor='black', linewidth=1.5,
                label='Vector v2')
        
        ax1.set_xlabel('Replica', fontsize=16, fontweight='bold')
        ax1.set_ylabel('Rotational Diffusion Coefficient (μs⁻¹)', fontsize=16, fontweight='bold')
        ax1.set_title('Diffusion Coefficients', fontsize=16, fontweight='bold')
        ax1.set_xticks(x)
        ax1.set_xticklabels(replicas, fontsize=16)
        ax1.legend(loc='best', fontsize=14, frameon=False)
        
        ax2.bar(x - width/2, v1_r2, width, color='steelblue', edgecolor='black', 
                linewidth=1.5, label='Vector v1')
        ax2.bar(x + width/2, v2_r2, width, color='lightblue', edgecolor='black',
                linewidth=1.5, label='Vector v2')
        
        ax2.set_xlabel('Replica', fontsize=16, fontweight='bold')
        ax2.set_ylabel('R² (Fit Quality)', fontsize=16, fontweight='bold')
        ax2.set_title('Diffusion Fit Quality', fontsize=16, fontweight='bold')
        ax2.set_xticks(x)
        ax2.set_xticklabels(replicas, fontsize=16)
        ax2.set_ylim(0, 1)
        ax2.legend(loc='best', fontsize=14, frameon=False)
        
        plt.tight_layout()
        for fmt in ['png', 'svg']:
            plt.savefig(self.diffusion_dir / f'diffusion_summary.{fmt}', dpi=500)
        plt.close()
    
    def plot_combined(self):
        """Generate combined time series + distribution plots"""
        print("\n" + "="*60)
        print("Generating Combined Plots")
        print("="*60)
        
        colors = plt.cm.Blues(np.linspace(0.4, 0.9, len(self.results_data)))
        
        for prefix in ['v1', 'v2']:
            quantities = [
                (f'{prefix}_E_rot', 'Rotational Energy'),
                (f'{prefix}_L_mod', 'Angular Momentum'),
                (f'{prefix}_tau_mod', 'Torque')
            ]
            
            for var, title in quantities:
                fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
                self._setup_publication_plot(fig, ax1)
                self._setup_publication_plot(fig, ax2)
                
                # Time series (normalized)
                for idx, (replica, data) in enumerate(self.results_data.items()):
                    if var in data:
                        times_ns = data[var]['times'] / 1000
                        values = data[var]['values']
                        mean_key = var.replace('_mod', '_mean')
                        mean_val = self.means[replica].get(mean_key, 1.0)
                        norm_values = values / mean_val
                        
                        ax1.plot(times_ns, norm_values, label=replica, 
                                color=colors[idx], linewidth=1.5, alpha=0.7)
                
                ax1.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
                ax1.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
                ax1.set_ylabel(f'{title} (⟨{title}⟩$^{{-1}}$)', fontsize=16, fontweight='bold')
                ax1.set_title('Time Series', fontsize=16, fontweight='bold')
                ax1.axhline(y=1.0, color='red', linestyle='--', linewidth=1, alpha=0.5)
                ax1.legend(loc='best', fontsize=14, frameon=False)
                
                # Distribution (normalized)
                for idx, (replica, data) in enumerate(self.results_data.items()):
                    if var in data:
                        values = data[var]['values']
                        mean_key = var.replace('_mod', '_mean')
                        mean_val = self.means[replica].get(mean_key, 1.0)
                        norm_values = values / mean_val
                        
                        if len(norm_values) > 10:
                            norm_values = np.clip(norm_values, 
                                                 np.percentile(norm_values, 1), 
                                                 np.percentile(norm_values, 99))
                            kde = stats.gaussian_kde(norm_values)
                            x_range = np.linspace(norm_values.min(), norm_values.max(), 500)
                            y = kde(x_range)
                            ax2.plot(x_range, y, color=colors[idx], linewidth=2.5, label=replica)
                
                ax2.xaxis.set_major_formatter(ScalarFormatter())
                ax2.ticklabel_format(style='scientific', axis='x', scilimits=(-2, 2))
                ax2.xaxis.set_major_locator(MaxNLocator(nbins=5))
                ax2.xaxis.get_offset_text().set_fontsize(14)
                
                ax2.set_xlabel(f'{title} (⟨{title}⟩$^{{-1}}$)', fontsize=16, fontweight='bold')
                ax2.set_ylabel('Probability Density', fontsize=16, fontweight='bold')
                ax2.set_title('Distribution', fontsize=16, fontweight='bold')
                ax2.axvline(x=1.0, color='red', linestyle='--', linewidth=1.5, alpha=0.5)
                ax2.legend(loc='best', fontsize=14, frameon=False)
                
                plt.suptitle(f'{title} Analysis - {prefix.upper()}', fontsize=16, fontweight='bold')
                plt.tight_layout()
                
                for fmt in ['png', 'svg']:
                    plt.savefig(self.combined_dir / f'combined_{var}_norm.{fmt}', dpi=500)
                plt.close()
        
        # Combined plot for theta angle (not normalized)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
        self._setup_publication_plot(fig, ax1)
        self._setup_publication_plot(fig, ax2)
        
        for idx, (replica, data) in enumerate(self.results_data.items()):
            if 'theta_deg' in data:
                times_ns = data['theta_deg']['times'] / 1000
                ax1.plot(times_ns, data['theta_deg']['values'], label=replica,
                        color=colors[idx], linewidth=1.5, alpha=0.7)
        
        ax1.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
        ax1.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
        ax1.set_ylabel('θ (°)', fontsize=16, fontweight='bold')
        ax1.set_title('Time Series', fontsize=16, fontweight='bold')
        ax1.legend(loc='best', fontsize=14, frameon=False)
        
        for idx, (replica, data) in enumerate(self.results_data.items()):
            if 'theta_deg' in data:
                values = data['theta_deg']['values']
                if len(values) > 10:
                    kde = stats.gaussian_kde(values)
                    x_range = np.linspace(values.min(), values.max(), 500)
                    y = kde(x_range)
                    ax2.plot(x_range, y, label=replica, 
                            color=colors[idx], linewidth=2.5)
                    
                    # Add mean box
                    theta_mean = np.mean(values)
                    self._add_mean_box(ax2, theta_mean, '°')
        
        ax2.xaxis.set_major_formatter(ScalarFormatter())
        ax2.ticklabel_format(style='scientific', axis='x', scilimits=(-2, 2))
        ax2.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax2.xaxis.get_offset_text().set_fontsize(14)
        
        ax2.set_xlabel('θ (°)', fontsize=16, fontweight='bold')
        ax2.set_ylabel('Probability Density', fontsize=16, fontweight='bold')
        ax2.set_title('Distribution', fontsize=16, fontweight='bold')
        ax2.legend(loc='best', fontsize=14, frameon=False)
        
        plt.suptitle('Angle Between Vectors Analysis', fontsize=16, fontweight='bold')
        plt.tight_layout()
        
        for fmt in ['png', 'svg']:
            plt.savefig(self.combined_dir / f'combined_theta_angle.{fmt}', dpi=500)
        plt.close()

# ==============================
# MAIN
# ==============================

def main():
    parser = argparse.ArgumentParser()
    
    parser.add_argument("--tpr_files", nargs="+", required=True,
                       help="GROMACS .tpr files")
    parser.add_argument("--xtc_files", nargs="+", required=True,
                       help="GROMACS .xtc files")
    parser.add_argument("--time_start_ps", type=int, required=True,
                       help="Start time in ps")
    parser.add_argument("--time_end_ps", type=int, required=True,
                       help="End time in ps")
    
    parser.add_argument("--chains", type=str, default=None,
                       help="Comma-separated list of chains (e.g., 'A,B,C,...Z')")
    
    parser.add_argument("--chains_vector_v1", type=str, required=True,
                       help="Chain:residue_range for v1 (e.g., 'A:319:541,B:319:541')")
    parser.add_argument("--chains_vector_v2", type=str, required=True,
                       help="Chain:residue_range for v2 (e.g., 'A:819:900,B:900:1541,C:819:900')")
    
    parser.add_argument("--pivot_v1", type=str, default=None,
                       help="Chain:residue for v1 pivot (e.g., 'A:319,B:320,C:319')")
    parser.add_argument("--pivot_v2", type=str, default=None,
                       help="Chain:residue for v2 pivot (e.g., 'A:820,B:834,C:820')")
    
    parser.add_argument("--complement_theta", action="store_true",
                       help="Use 180 - theta as angle")
    parser.add_argument("--output_dir", default="vector_analysis")
    
    args = parser.parse_args()
    
    os.makedirs(args.output_dir, exist_ok=True)
    
    # Create jobs
    jobs = []
    for i, (tpr, xtc) in enumerate(zip(args.tpr_files, args.xtc_files), start=1):
        jobs.append((tpr, xtc, args.time_start_ps, args.time_end_ps, i, args.output_dir,
                    args.chains_vector_v1, args.chains_vector_v2, 
                    args.pivot_v1, args.pivot_v2, args.complement_theta))
    
    outputs = [None] * len(jobs)
    
    with ProcessPoolExecutor(max_workers=len(jobs)) as executor:
        future_to_index = {executor.submit(process_replica, job): i for i, job in enumerate(jobs)}
        for future in as_completed(future_to_index):
            idx = future_to_index[future]
            outputs[idx] = future.result()
    
    outputs = [out for out in outputs if out is not None]
    
    # Load results
    results_data = {}
    summary_rows = []
    
    for i, file in enumerate(outputs):
        data = np.genfromtxt(file, names=True, delimiter="\t")
        replica_name = f"rep{i+1}"
        
        results_data[replica_name] = {}
        
        for col in data.dtype.names:
            results_data[replica_name][col] = {
                'times': data["time_ps"],
                'values': data[col]
            }
        
        # Compute torque for v1 and v2
        for prefix in ['v1', 'v2']:
            Lx = data[f'{prefix}_Lx']
            Ly = data[f'{prefix}_Ly']
            Lz = data[f'{prefix}_Lz']
            times = data["time_ps"]
            tau_x, tau_y, tau_z, tau_mod = compute_torque(times, Lx, Ly, Lz)
            results_data[replica_name][f'{prefix}_tau_mod'] = {'times': times, 'values': tau_mod}
        
        summary_rows.append({
            "replica": replica_name,
            "theta_mean_deg": np.mean(data["theta_deg"]),
            "theta_std_deg": np.std(data["theta_deg"]),
            "dtheta_dt_mean_rad_ns": np.mean(data["dtheta_dt_rad_per_ns"]),
            "v1_E_mean_J_mol": np.mean(data["v1_E_rot"]),
            "v1_L_mod_mean_kDa_nm2_ns": np.mean(data["v1_L_mod"]),
            "v1_omega_mod_mean_rad_ns": np.mean(data["v1_omega_mod"]),
            "v2_E_mean_J_mol": np.mean(data["v2_E_rot"]),
            "v2_L_mod_mean_kDa_nm2_ns": np.mean(data["v2_L_mod"]),
            "v2_omega_mod_mean_rad_ns": np.mean(data["v2_omega_mod"]),
        })
    
    summary_file = os.path.join(args.output_dir, "TSV", "summary.tsv")
    os.makedirs(os.path.dirname(summary_file), exist_ok=True)
    
    with open(summary_file, "w") as f:
        writer = csv.DictWriter(f, fieldnames=summary_rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)
    
    # ==============================
    # ROTATIONAL DIFFUSION ANALYSIS (ANGULAR MSD)
    # ==============================
    
    print("\n" + "="*60)
    print("Computing Rotational Diffusion via Angular MSD")
    print("="*60)
    
    # Detectar chains e criar AtomGroups para v1 e v2
    ref_u = mda.Universe(args.tpr_files[0], args.xtc_files[0])
    chains = detect_chains(ref_u)
    chains_dict = {chr(65+i): chain for i, chain in enumerate(chains)}
    
    # Parse selections para v1 e v2
    v1_atoms_list = parse_chain_selection(args.chains_vector_v1, chains_dict)
    v2_atoms_list = parse_chain_selection(args.chains_vector_v2, chains_dict)
    
    if not v1_atoms_list or not v2_atoms_list:
        print("ERROR: Failed to create atom groups for diffusion analysis")
        exit(1)
    
    v1_atoms = mda.AtomGroup(v1_atoms_list)
    v2_atoms = mda.AtomGroup(v2_atoms_list)
    
    print(f"v1 atoms: {len(v1_atoms)} atoms")
    print(f"v2 atoms: {len(v2_atoms)} atoms")
    
    diffusion_results = {}
    diffusion_summary = []
    
    for i, (tpr, xtc) in enumerate(zip(args.tpr_files, args.xtc_files)):
        replica_name = f"rep{i+1}"
        print(f"\n  Processing {replica_name}...")
        
        diffusion_results[replica_name] = {}
        
        # Compute diffusion for v1
        try:
            print(f"    Computing D_rot for v1...")
            diff_v1 = compute_rotational_diffusion_from_trajectory(
                tpr, xtc, args.time_start_ps, args.time_end_ps, v1_atoms
            )
            diffusion_results[replica_name]['v1'] = diff_v1
            print(f"    v1: D_rot = {diff_v1['D_rot_mus']:.3f} ± {diff_v1['D_rot_error']/1e6:.3f} μs⁻¹, R²={diff_v1['r_squared']:.4f}")
        except Exception as e:
            print(f"    v1 ERROR: {e}")
            import traceback
            traceback.print_exc()
        
        # Compute diffusion for v2
        try:
            print(f"    Computing D_rot for v2...")
            diff_v2 = compute_rotational_diffusion_from_trajectory(
                tpr, xtc, args.time_start_ps, args.time_end_ps, v2_atoms
            )
            diffusion_results[replica_name]['v2'] = diff_v2
            print(f"    v2: D_rot = {diff_v2['D_rot_mus']:.3f} ± {diff_v2['D_rot_error']/1e6:.3f} μs⁻¹, R²={diff_v2['r_squared']:.4f}")
        except Exception as e:
            print(f"    v2 ERROR: {e}")
            import traceback
            traceback.print_exc()
        
        # Store summary
        if 'v1' in diffusion_results[replica_name]:
            diffusion_summary.append({
                'replica': replica_name,
                'system': 'v1',
                'D_rot_mus': diffusion_results[replica_name]['v1']['D_rot_mus'],
                'D_rot_error_mus': diffusion_results[replica_name]['v1']['D_rot_error'] / 1e6,
                'D_rot_ns': diffusion_results[replica_name]['v1']['D_rot_ns'],
                'r_squared': diffusion_results[replica_name]['v1']['r_squared'],
                'dt_ps': diffusion_results[replica_name]['v1']['dt_ps'],
                'n_frames': diffusion_results[replica_name]['v1']['n_frames']
            })
        
        if 'v2' in diffusion_results[replica_name]:
            diffusion_summary.append({
                'replica': replica_name,
                'system': 'v2',
                'D_rot_mus': diffusion_results[replica_name]['v2']['D_rot_mus'],
                'D_rot_error_mus': diffusion_results[replica_name]['v2']['D_rot_error'] / 1e6,
                'D_rot_ns': diffusion_results[replica_name]['v2']['D_rot_ns'],
                'r_squared': diffusion_results[replica_name]['v2']['r_squared'],
                'dt_ps': diffusion_results[replica_name]['v2']['dt_ps'],
                'n_frames': diffusion_results[replica_name]['v2']['n_frames']
            })
    
    # Save diffusion summary
    if diffusion_summary:
        diffusion_file = os.path.join(args.output_dir, "TSV", "diffusion_summary.tsv")
        with open(diffusion_file, "w") as f:
            writer = csv.DictWriter(f, fieldnames=diffusion_summary[0].keys(), delimiter="\t")
            writer.writeheader()
            writer.writerows(diffusion_summary)
    
    # Generate report
    report = f"""
Vector Analysis Statistical Report
==================================

Temperature: {TEMP_K} K
RT = {KB_T * AVOGADRO:.0f} J/mol  (the scale to read rotational energies against)
1 kDa·nm²/ns = {KDA_NM2_PER_NS:.3e} kg·m²/s

Units Conversion:
- Energy: J → J/mol
- Angular Velocity: rad/s → rad/ns
- Torque: N·m → pN·nm
- Angular Momentum: kg·m²/s → kDa·nm²/ns

Theta Angle Analysis:
====================
"""
    
    for row in summary_rows:
        report += f"\n{row['replica']}:\n"
        report += f"  θ mean = {row['theta_mean_deg']:.2f} ± {row['theta_std_deg']:.2f} degrees\n"
        report += f"  dθ/dt mean = {row['dtheta_dt_mean_rad_ns']:.3f} rad/ns\n"
        report += f"  v1 Energy = {row['v1_E_mean_J_mol']:.4g} J/mol\n"
        report += f"  v1 Angular Momentum = {row['v1_L_mod_mean_kDa_nm2_ns']:.4g} kDa·nm²/ns\n"
        report += f"  v1 Angular Velocity = {row['v1_omega_mod_mean_rad_ns']:.4g} rad/ns\n"
        report += f"  v2 Energy = {row['v2_E_mean_J_mol']:.4g} J/mol\n"
        report += f"  v2 Angular Momentum = {row['v2_L_mod_mean_kDa_nm2_ns']:.4g} kDa·nm²/ns\n"
        report += f"  v2 Angular Velocity = {row['v2_omega_mod_mean_rad_ns']:.4g} rad/ns\n"
    
    report += "\nRotational Diffusion Results (Angular MSD Method):\n"
    report += "==================================================\n"
    
    for row in diffusion_summary:
        report += f"\n{row['replica']} - {row['system']}:\n"
        report += f"  D_rot = {row['D_rot_mus']:.3f} ± {row['D_rot_error_mus']:.3f} μs⁻¹\n"
        report += f"  R² = {row['r_squared']:.4f}\n"
    
    report_file = os.path.join(args.output_dir, "report.txt")
    with open(report_file, "w") as f:
        f.write(report)
    
    # Generate figures
    plotter = VectorAnalysisPlotter(args.output_dir, results_data)
    plotter.plot_time_series()
    plotter.plot_distributions()
    plotter.plot_angular_msd(diffusion_results)
    plotter.plot_diffusion_summary(diffusion_results)
    plotter.plot_combined()
    
    print("\n[SUCCESS] All done.")
    print(f"\nOutput structure:")
    print(f"  {args.output_dir}/")
    print(f"    ├── TSV/")
    print(f"    │   ├── rep*_timeseries.tsv")
    print(f"    │   ├── summary.tsv")
    print(f"    │   └── diffusion_summary.tsv")
    print(f"    ├── FIGURES/")
    print(f"    │   ├── TIME_SERIES/")
    print(f"    │   ├── PROB_DISTR/")
    print(f"    │   ├── DIFFUSION/")
    print(f"    │   ├── COMBINED/")
    print(f"    └── report.txt")

if __name__ == "__main__":
    main()

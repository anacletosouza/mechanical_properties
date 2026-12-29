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
import sys
import warnings
warnings.filterwarnings('ignore', category=UserWarning)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.ticker  # noqa: E402
from _plain_axes import (plain_axes, common_range, bin_width_for,  # noqa: E402
                         distribution_curve, distribution_ylabel, fmt_plain,
                         drop_initial_zero, inertia_tensor, series_style,
                         setup_rc, style_axes, plot_timeseries, plot_distribution,
                         add_mean, figure_legend, finish, plot_msd, write_msd_tsv,
                         fit_window)

# Distributions are drawn as frames per bin unless --normalize is given.
NORMALIZE = False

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
    """Atomic masses in amu; atoms without a mass in the topology get the
    mass of their element. Only those atoms are visited one by one."""
    m = np.asarray(ag.masses, dtype=float).copy()
    missing = np.where((m == 0) | np.isnan(m))[0]
    for i in missing:
        atom = ag[int(i)]
        try:
            el = atom.element.strip() if atom.element else atom.name[0]
        except Exception:
            el = atom.name[0]
        m[i] = element_masses.get(el, 12.0)
    return m

# ==============================
# DETECT CHAINS
# ==============================

def parse_chain_lengths(spec):
    """'fix=A:1273,B:1273,C:1273' (or 'A:1273,...') -> [('A', 1273), ...], in order."""
    if not spec:
        return None
    if spec.startswith("fix="):
        spec = spec[4:]
    out = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        cid, n = part.split(":")
        out.append((cid.strip(), int(n)))
    return out


def detect_chains(u, chain_lengths=None):
    """One AtomGroup per chain.

    With `chain_lengths` the protein residues are cut into chains of the given lengths, in the
    order they appear in the structure. Without it the chains are read from the structure: a block
    of protein residues and the non-protein block that follows it (the glycans of that chain) make
    one chain. That block pattern holds for an all-atom model built chain by chain; it does not
    hold for a model whose protein chains are written as one block and whose glycans follow at the
    end, which is what a coarse-grained Martini system usually looks like. Give --chain_lengths
    for those, and for any structure whose chains the blocks do not separate.
    """
    protein_resids = set(u.select_atoms("protein").residues.resids)

    if chain_lengths:
        prot = [r for r in u.residues if r.resid in protein_resids]
        total = sum(n for _, n in chain_lengths)
        if total != len(prot):
            raise SystemExit(
                f"--chain_lengths adds up to {total} residues and the structure has {len(prot)} "
                f"protein residues. Give one length per chain, in the order of the structure.")
        chains, i = [], 0
        for _, n in chain_lengths:
            chains.append(sum([r.atoms for r in prot[i:i + n]]))
            i += n
        return chains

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
            
            if chain_id not in chains_dict:
                raise SystemExit(
                    f"chain {chain_id} is not in this structure: it has "
                    f"{len(chains_dict)} chain(s) ({', '.join(sorted(chains_dict))}). Give "
                    f"--chain_lengths (e.g. 'A:1273,B:1273,C:1273') when the chains cannot be "
                    f"read from the order of the residues.")
            chain_atoms = chains_dict[chain_id]

            chain_resids = [r.resid for r in chain_atoms.residues]
            if not chain_resids:
                raise SystemExit(f"chain {chain_id} holds no residue")

            min_resid = min(chain_resids)

            global_start = min_resid + start_res - 1
            global_end = min_resid + end_res - 1

            n_before = len(selected_atoms)
            for residue in chain_atoms.residues:
                if global_start <= residue.resid <= global_end:
                    selected_atoms.extend(residue.atoms)
            if len(selected_atoms) == n_before:
                raise SystemExit(
                    f"{chain_id}:{start_res}:{end_res} selected no atom: chain {chain_id} runs "
                    f"from 1 to {len(chain_resids)} residues.")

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

    I = inertia_tensor(r, masses)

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
    
    I = inertia_tensor(r, masses)
    
    omega = np.linalg.lstsq(I, L, rcond=None)[0]
    E = 0.5 * np.dot(L, omega)
    
    return L, omega, E

def compute_intrinsic_quantities(atom_group, prev_pos, current_pos, masses, dt_ps):
    """Compute intrinsic rotational quantities on human-readable scales (0.01 to 1000)"""
    L, omega, E = compute_intrinsic_rotation(atom_group, prev_pos, current_pos, masses, dt_ps)
    
    tau = np.zeros(3)
    
    # L in kDa*nm^2/ns, omega in rad/ns, E in J/mol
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
    """Compute torque as dL/dt in pN·nm (from L in kDa·nm²/ns and times in ps)"""
    dt_ns = np.mean(np.diff(times)) * 1e-3
    # 1 kDa·nm²/ns² = 1.66053906660e-24 N·m = 1.66053906660e-3 pN·nm
    conv_to_pN_nm = KDA_NM2_PER_NS2 * 1e21
    if len(Lx) > 2:
        tau_x = np.gradient(Lx, dt_ns) * conv_to_pN_nm
        tau_y = np.gradient(Ly, dt_ns) * conv_to_pN_nm
        tau_z = np.gradient(Lz, dt_ns) * conv_to_pN_nm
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
     chains_vector_v1, chains_vector_v2, pivot_v1, pivot_v2, complement_theta,
     chain_lengths) = args_tuple

    u = mda.Universe(tpr, xtc)
    dt_ps = u.trajectory.dt
    
    if dt_ps == 0:
        raise ValueError(f"dt_ps is zero — trajectory issue in {tpr}")
    
    print(f"  dt_ps = {dt_ps}")
    
    chains = detect_chains(u, chain_lengths)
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
    
    # masses do not change along the trajectory: read them once
    masses_v1 = get_masses(v1_atoms)
    masses_v2 = get_masses(v2_atoms)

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
    n_fit = fit_window(len(t_seconds))
    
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
        'D_rot_ns': D_rot * 1e-9,   # s^-1 -> ns^-1
        'r_squared': r2,
        'n_fit': fit_window(len(lags_ps)),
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
    """Figures of the vector analysis.

    Every value is drawn as written to the TSV files, on its microscopic
    unit (no normalisation by the mean, kB*T or hbar), with plain tick
    labels and no power of ten. Distributions are frames per bin unless
    --normalize is given. Replicas take the Okabe-Ito palette and one line
    style each (see _plain_axes.py).
    """

    QUANTITIES = [('E_rot', 'Rotational energy', 'J/mol'),
                  ('L_mod', 'Angular momentum', 'kDa·nm²/ns'),
                  ('omega_mod', 'Angular velocity', 'rad/ns'),
                  ('tau_mod', 'Torque', 'pN·nm')]

    def __init__(self, output_dir, results_data, label=""):
        self.output_dir = Path(output_dir)
        self.results_data = results_data
        self.label = label

        self.figures_dir = self.output_dir / "FIGURES"
        self.timeseries_dir = self.figures_dir / "TIME_SERIES"
        self.prob_distr_dir = self.figures_dir / "PROB_DISTR"
        self.diffusion_dir = self.figures_dir / "DIFFUSION"
        self.combined_dir = self.figures_dir / "COMBINED"
        for d in (self.timeseries_dir, self.prob_distr_dir,
                  self.diffusion_dir, self.combined_dir):
            d.mkdir(parents=True, exist_ok=True)
        setup_rc()

    # -------------------------------------------------------------- data
    def _series(self, var):
        """(label, times_ns, values) per replica; the placeholder 0 of the
        first frame is left out of the rotational quantities."""
        out = []
        for rep, data in self.results_data.items():
            if var not in data:
                continue
            t = np.asarray(data[var]['times'], dtype=float) / 1000.0  # ps -> ns
            v = np.asarray(data[var]['values'], dtype=float)
            if var != 'theta_deg':
                t, v = drop_initial_zero(t, v)
            out.append((rep, t, v))
        return out

    def _title(self, text):
        return f"{self.label} · {text}" if self.label else text

    def _paths(self, folder, stem):
        return [folder / f"{stem}.{ext}" for ext in ('png', 'svg')]

    # ------------------------------------------------------------- plots
    def _one(self, var, name, unit, title):
        series = self._series(var)
        if not series:
            return
        ylabel = f"{name} ({unit})"

        fig, ax = plt.subplots(figsize=(10, 5.5))
        plot_timeseries(ax, series, ylabel)
        figure_legend(fig, ax)
        finish(fig, self._title(title), self._paths(self.timeseries_dir, f"{var}_timeseries"))

        fig, ax = plt.subplots(figsize=(8, 5.5))
        m = plot_distribution(ax, [(r, v) for r, _, v in series], name, unit, NORMALIZE)
        add_mean(ax, m, unit)
        figure_legend(fig, ax)
        finish(fig, self._title(title), self._paths(self.prob_distr_dir, f"{var}_distribution"))

        fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 6))
        plot_timeseries(a1, series, ylabel)
        a1.set_title("Time series")
        m = plot_distribution(a2, [(r, v) for r, _, v in series], name, unit, NORMALIZE)
        a2.set_title("Distribution")
        add_mean(a2, m, unit)
        figure_legend(fig, a2)
        finish(fig, self._title(title), self._paths(self.combined_dir, f"combined_{var}"))

    def plot_all(self):
        print("\n" + "=" * 60)
        print("Generating time series, distribution and combined plots")
        print("=" * 60)
        for prefix in ('v1', 'v2'):
            for q, name, unit in self.QUANTITIES:
                self._one(f"{prefix}_{q}", name, unit,
                          f"vector {prefix} — {name.lower()}")
        self._one('theta_deg', 'θ', '°', 'angle between vectors')

    def plot_angular_msd(self, diffusion_results):
        print("\n" + "=" * 60)
        print("Generating Angular MSD Plots")
        print("=" * 60)
        for system in ('v1', 'v2'):
            entries = []
            for rep, diff_data in diffusion_results.items():
                if system not in diff_data:
                    continue
                d = diff_data[system]
                n_fit = d.get('n_fit', fit_window(len(d['lags_ps'])))
                lags_s = d['lags_ps'][:n_fit] * PS_TO_S
                entries.append(dict(
                    label=rep, lags_ns=d['lags_ps'] / 1000.0, msd=d['msd'],
                    msd_err=d['msd_std'], fit_ns=d['lags_ps'][:n_fit] / 1000.0,
                    fit_values=2 * d['D_rot'] * lags_s,
                    D_mus=d['D_rot_mus'], r2=d['r_squared']))
            if not entries:
                continue
            write_msd_tsv(self.output_dir / "TSV" / f"angular_msd_{system}.tsv", entries)
            fig, ax = plt.subplots(figsize=(9, 6.5))
            plot_msd(ax, entries)
            finish(fig, self._title(f"vector {system} — angular MSD"),
                   self._paths(self.diffusion_dir, f"angular_msd_{system}"))

    def plot_diffusion_summary(self, diffusion_results):
        print("\n" + "=" * 60)
        print("Generating Diffusion Summary Plot")
        print("=" * 60)
        reps = list(diffusion_results.keys())
        if not reps:
            return
        x = np.arange(len(reps))
        width = 0.38
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.5))
        for j, system in enumerate(('v1', 'v2')):
            c, _ = series_style(j)
            D = [diffusion_results[r][system]['D_rot_mus'] if system in diffusion_results[r] else np.nan for r in reps]
            E = [diffusion_results[r][system]['D_rot_error'] / 1e6 if system in diffusion_results[r] else 0 for r in reps]
            R = [diffusion_results[r][system]['r_squared'] if system in diffusion_results[r] else np.nan for r in reps]
            hatch = None if j == 0 else '//'
            a1.bar(x + (j - 0.5) * width, D, width, yerr=E, capsize=4, color=c,
                   edgecolor='black', linewidth=1.0, hatch=hatch, label=f"vector {system}")
            a2.bar(x + (j - 0.5) * width, R, width, color=c, edgecolor='black',
                   linewidth=1.0, hatch=hatch, label=f"vector {system}")
        for a in (a1, a2):
            a.set_xticks(x)
            a.set_xticklabels(reps)
            a.set_xlabel("Replica")
            style_axes(a)
            a.xaxis.set_major_locator(matplotlib.ticker.FixedLocator(x))
            a.xaxis.set_major_formatter(matplotlib.ticker.FixedFormatter(reps))
        a1.set_ylabel("Rotational diffusion coefficient (µs⁻¹)")
        a1.set_title("Error bars: standard error of the fit")
        a2.set_ylabel("R² of the linear fit")
        a2.set_ylim(0, 1)
        a2.set_title("Quality of the linear fit")
        figure_legend(fig, a1, ncol=2)
        finish(fig, self._title("rotational diffusion"),
               self._paths(self.diffusion_dir, "diffusion_summary"))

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

    parser.add_argument("--chain_lengths", type=str, default=None,
                       help="Protein residues per chain, in the order of the structure: "
                            "'A:1273,B:1273,C:1273'. Without it the chains are read from the "
                            "order of the residues (a protein block and the glycans that follow "
                            "it), which does not separate the chains of a system written as one "
                            "protein block followed by all the glycans, as a coarse-grained "
                            "Martini system usually is")
    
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
    parser.add_argument("--backbone_name", default=None,
                        help="atom name of the backbone site, one per residue (default: CA "
                             "if the structure has it, else BB for a Martini coarse-grained model)")

    parser.add_argument("--label", default=None,
                       help="Text that opens every figure title (default: the "
                            "last two folders of --output_dir, e.g. 'WT · theta1_vTM_v1')")
    parser.add_argument("--normalize", action="store_true",
                       help="Draw distributions as probability densities (area = 1). "
                            "By default they are NOT normalised: the y axis is the "
                            "number of frames per bin of the stated width.")
    
    args = parser.parse_args()

    global NORMALIZE
    NORMALIZE = args.normalize
    if args.label is None:
        parts = Path(os.path.abspath(args.output_dir)).parts[-2:]
        args.label = " · ".join(parts)
    
    os.makedirs(args.output_dir, exist_ok=True)
    
    # Create jobs
    jobs = []
    for i, (tpr, xtc) in enumerate(zip(args.tpr_files, args.xtc_files), start=1):
        jobs.append((tpr, xtc, args.time_start_ps, args.time_end_ps, i, args.output_dir,
                    args.chains_vector_v1, args.chains_vector_v2, 
                    args.pivot_v1, args.pivot_v2, args.complement_theta,
                    parse_chain_lengths(args.chain_lengths)))
    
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
        
        # The first frame has no previous frame: its rotational quantities are
        # a placeholder 0 and are left out of torque, statistics and plots.
        rot = data[1:] if (len(data) > 1 and data["v1_L_mod"][0] == 0
                           and data["v2_L_mod"][0] == 0) else data
        
        # Torque (pN*nm) for v1 and v2, from dL/dt
        tau_mean = {}
        for prefix in ['v1', 'v2']:
            times = rot["time_ps"]
            tau_x, tau_y, tau_z, tau_mod = compute_torque(
                times, rot[f'{prefix}_Lx'], rot[f'{prefix}_Ly'], rot[f'{prefix}_Lz'])
            # times keep a leading placeholder slot so that the plotter's
            # drop of the first frame removes nothing real
            results_data[replica_name][f'{prefix}_tau_mod'] = {
                'times': np.concatenate([[data["time_ps"][0]], times]) if rot is not data else times,
                'values': np.concatenate([[0.0], tau_mod]) if rot is not data else tau_mod}
            tau_mean[prefix] = (np.mean(tau_mod), np.std(tau_mod))
        
        row = {
            "replica": replica_name,
            "theta_mean_deg": np.mean(data["theta_deg"]),
            "theta_std_deg": np.std(data["theta_deg"]),
            "dtheta_dt_mean_rad_ns": np.mean(rot["dtheta_dt_rad_per_ns"]),
        }
        for prefix in ['v1', 'v2']:
            row.update({
                f"{prefix}_E_mean_J_mol": np.mean(rot[f"{prefix}_E_rot"]),
                f"{prefix}_E_sd_J_mol": np.std(rot[f"{prefix}_E_rot"]),
                f"{prefix}_L_mod_mean_kDa_nm2_ns": np.mean(rot[f"{prefix}_L_mod"]),
                f"{prefix}_L_mod_sd_kDa_nm2_ns": np.std(rot[f"{prefix}_L_mod"]),
                f"{prefix}_omega_mod_mean_rad_ns": np.mean(rot[f"{prefix}_omega_mod"]),
                f"{prefix}_omega_mod_sd_rad_ns": np.std(rot[f"{prefix}_omega_mod"]),
                f"{prefix}_tau_mean_pN_nm": tau_mean[prefix][0],
                f"{prefix}_tau_sd_pN_nm": tau_mean[prefix][1],
            })
        summary_rows.append(row)
    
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
    chains = detect_chains(ref_u, parse_chain_lengths(args.chain_lengths))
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
        report += f"  dθ/dt mean = {fmt_plain(row['dtheta_dt_mean_rad_ns'])} rad/ns\n"
        for prefix in ('v1', 'v2'):
            report += (f"  {prefix} Energy = {fmt_plain(row[prefix + '_E_mean_J_mol'])} ± "
                       f"{fmt_plain(row[prefix + '_E_sd_J_mol'])} J/mol\n")
            report += (f"  {prefix} Angular Momentum = {fmt_plain(row[prefix + '_L_mod_mean_kDa_nm2_ns'])} ± "
                       f"{fmt_plain(row[prefix + '_L_mod_sd_kDa_nm2_ns'])} kDa·nm²/ns\n")
            report += (f"  {prefix} Angular Velocity = {fmt_plain(row[prefix + '_omega_mod_mean_rad_ns'])} ± "
                       f"{fmt_plain(row[prefix + '_omega_mod_sd_rad_ns'])} rad/ns\n")
            report += (f"  {prefix} Torque = {fmt_plain(row[prefix + '_tau_mean_pN_nm'])} ± "
                       f"{fmt_plain(row[prefix + '_tau_sd_pN_nm'])} pN·nm\n")
    
    report += "\nRotational Diffusion Results (Angular MSD Method):\n"
    report += "==================================================\n"
    
    for row in diffusion_summary:
        report += f"\n{row['replica']} - {row['system']}:\n"
        report += f"  D_rot = {fmt_plain(row['D_rot_mus'])} ± {fmt_plain(row['D_rot_error_mus'])} μs⁻¹\n"
        report += f"  R² = {row['r_squared']:.4f}\n"
    
    report_file = os.path.join(args.output_dir, "report.txt")
    with open(report_file, "w") as f:
        f.write(report)
    
    # Generate figures
    plotter = VectorAnalysisPlotter(args.output_dir, results_data, label=args.label)
    plotter.plot_all()
    plotter.plot_angular_msd(diffusion_results)
    plotter.plot_diffusion_summary(diffusion_results)
    
    print("\n[SUCCESS] All done.")
    print(f"\nOutput structure:")
    print(f"  {args.output_dir}/")
    print(f"    ├── TSV/")
    print(f"    │   ├── rep*_timeseries.tsv")
    print(f"    │   ├── summary.tsv")
    print(f"    │   ├── diffusion_summary.tsv")
    print(f"    │   └── angular_msd_v1.tsv, angular_msd_v2.tsv")
    print(f"    ├── FIGURES/")
    print(f"    │   ├── TIME_SERIES/")
    print(f"    │   ├── PROB_DISTR/")
    print(f"    │   ├── DIFFUSION/")
    print(f"    │   ├── COMBINED/")
    print(f"    └── report.txt")

if __name__ == "__main__":
    main()

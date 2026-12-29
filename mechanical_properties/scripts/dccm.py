#!/usr/bin/env python3

"""
python3 /home/anacleto/projects/github/mechanical_properties/mechanical_properties/scripts/dccm.py   --tpr_files ../wt_rep1_analysis/glycoprotein.tpr   --xtc_files ../wt_rep1_analysis/md_center_fit.xtc   --residue_selection "A:RBD=319:541,NTD=13:303;B:HR1=910:984,HR2=1131:1162;C:NTD=13:303,FP=788:806,HR2=1131:1162"   --input_len_chain "fix=A:1273,B:1273,C:1273"   --start_number_res "fix=A:1,B:1,C:1"   --start_time_ps 10000   --end_time_ps 500000   --pymol_threshold 0   --top_projected_corr_max 1000   --no_display_pymol   --output correlation_results --select_anti_corr_only
"""

import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import align
import argparse
import sys
import re
import warnings
import matplotlib.pyplot as plt

import os as _os
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _selection import protein_backbone_selection  # noqa: E402
from _plain_axes import series_style, OKABE_ITO, PlainFormatter  # noqa: E402
from pathlib import Path
from collections import defaultdict
import pickle
import tempfile
import os

warnings.filterwarnings('ignore')

# Try to import PyMOL
try:
    import pymol
    from pymol import cmd as pymol_cmd
    PYMOL_AVAILABLE = True
except ImportError:
    PYMOL_AVAILABLE = False
    print("Warning: PyMOL not available. Visualization features disabled.")

class CorrelationAnalyzer:
    """
    Correlation analysis for MD simulations with domain-specific residue selection
    Handles linearized topology (single chain with concatenated residues)
    Uses distance-based DCCM (fluctuations from average structure)
    """
    
    def __init__(self, args):
        self.args = args
        self.results = {}
        
        self.validate_inputs()
        
        # Setup file paths
        self.tpr_files = [str(Path(f).resolve()) for f in args.tpr_files]
        self.xtc_files = [str(Path(f).resolve()) for f in args.xtc_files]
        
        # Parse chain lengths (REQUIRED for offset calculation)
        self.chain_lengths = self.parse_chain_lengths(args.input_len_chain)
        
        # Parse start numbers for each chain
        self.start_numbers = self.parse_start_numbers(args.start_number_res)
        
        # Parse residue selection (per-chain domains)
        self.residue_selections = self.parse_residue_selection(args.residue_selection)
        
        # Compute chain offsets for converting (chain, resid) -> absolute resid
        self.chain_offsets = self.compute_chain_offsets_from_lengths()
        
        # Ligand name (optional)
        self.ligand_name = args.ligand_name
        
        # Time range
        self.start_time_ps = args.start_time_ps or 0
        self.end_time_ps = args.end_time_ps or float('inf')
        
        # Reference time for alignment
        self.time_ref_ps = args.time_ref_ps or 0
        
        # PyMOL options
        self.no_display_pymol = args.no_display_pymol
        self.pymol_threshold = args.pymol_threshold
        self.pymol_output = args.pymol_output
        
        # Top correlation filtering options
        self.top_projected_corr_percent = args.top_projected_corr_percent
        self.top_projected_corr_max = args.top_projected_corr_max
        
        # Sign-based filtering options
        self.select_corr_only = args.select_corr_only
        self.select_anti_corr_only = args.select_anti_corr_only
        
        # Validate sign-based filters (cannot have both)
        if self.select_corr_only and self.select_anti_corr_only:
            sys.exit("ERROR: Cannot use both --select_corr_only and --select_anti_corr_only simultaneously")
        
        # Setup output directories
        self.setup_output_dirs()
        
        self.print_configuration()
    
    def validate_inputs(self):
        if len(self.args.tpr_files) != len(self.args.xtc_files):
            sys.exit("Error: number of TPR and XTC files must match")
    
    def setup_output_dirs(self):
        self.output = Path(self.args.output).resolve()
        self.tsv_dir = self.output / "TSV"
        self.figures_dir = self.output / "FIGURES"
        self.pkl_dir = self.output / "PICKLE"
        self.pymol_dir = self.output / "PYMOL"
        
        self.tsv_dir.mkdir(parents=True, exist_ok=True)
        self.figures_dir.mkdir(parents=True, exist_ok=True)
        self.pkl_dir.mkdir(parents=True, exist_ok=True)
        self.pymol_dir.mkdir(parents=True, exist_ok=True)
    
    def parse_chain_lengths(self, s):
        """
        Parse chain lengths: fix=A:1273,B:1273,C:1273
        These are REQUIRED for converting chain-based selections to absolute residue numbers
        """
        if not s:
            sys.exit("ERROR: --input_len_chain is required for linearized topology")
        
        if s.startswith("fix="):
            s = s[4:]
        
        matches = re.findall(r'([A-Za-z0-9_]+):(\d+)', s)
        chain_lengths = {k: int(v) for k, v in matches}
        
        if not chain_lengths:
            sys.exit(f"ERROR: Invalid chain length format: {s}")
        
        return chain_lengths
    
    def parse_start_numbers(self, s):
        """
        Parse start numbers for each chain: fix=A:1,B:34,C:1
        These define the starting residue number for each chain in PyMOL visualization
        """
        if not s:
            # Default: start from 1 for all chains
            return {chain: 1 for chain in self.chain_lengths.keys()}
        
        if s.startswith("fix="):
            s = s[4:]
        
        matches = re.findall(r'([A-Za-z0-9_]+):(\d+)', s)
        start_numbers = {k: int(v) for k, v in matches}
        
        # Fill missing chains with default 1
        for chain in self.chain_lengths.keys():
            if chain not in start_numbers:
                start_numbers[chain] = 1
        
        return start_numbers
    
    def parse_residue_selection(self, s):
        """
        Parse residue selection for correlation analysis
        Format: "A:RBD=319:541,NTD=13:303;B:HR1=910:984,HR2=1131:1162;C:NTD=13:303,FP=788:806,HR2=1131:1162"
        """
        if not s:
            sys.exit("ERROR: --residue_selection is required")
        
        result = {}
        chains = s.split(";")
        
        for block in chains:
            if ":" not in block:
                continue
            
            chain, rest = block.split(":", 1)
            chain = chain.strip()
            
            domains = {}
            for part in rest.split(","):
                if "=" in part:
                    name, rng = part.split("=")
                    domains[name.strip()] = rng.strip()
            
            result[chain] = domains
        
        return result
    
    def compute_chain_offsets_from_lengths(self):
        """
        Compute absolute residue offsets for each chain
        Example: Chain A: offset 0, Chain B: offset 1273, Chain C: offset 2546
        This converts (chain, local_resid) -> absolute_resid
        """
        offsets = {}
        cumulative = 0
        
        for chain, length in self.chain_lengths.items():
            offsets[chain] = cumulative
            cumulative += length
        
        print(f"\nComputed chain offsets (for linearized topology):")
        for chain, offset in offsets.items():
            print(f"  Chain {chain}: offset {offset} (residues {offset+1}-{offset+self.chain_lengths[chain]})")
        
        print(f"\nStart numbers for PyMOL visualization:")
        for chain, start in self.start_numbers.items():
            print(f"  Chain {chain}: start at {start}")
        
        return offsets
    
    def convert_to_absolute_residues(self):
        """
        Convert chain-based residue selections to absolute residue numbers
        Returns list of absolute residue numbers to analyze
        """
        if not self.residue_selections:
            sys.exit("ERROR: No residue selections provided!")
        
        absolute_residues = []
        domain_info = {}
        
        for chain, domains in self.residue_selections.items():
            # Check if chain exists in our offsets
            if chain not in self.chain_offsets:
                available_chains = ', '.join(self.chain_offsets.keys())
                sys.exit(f"ERROR: Chain '{chain}' not found in --input_len_chain. Available: {available_chains}")
            
            offset = self.chain_offsets[chain]
            
            for domain_name, res_range in domains.items():
                if ":" not in res_range:
                    continue
                
                start, end = map(int, res_range.split(":"))
                
                # Convert to absolute residue numbers
                abs_start = offset + start
                abs_end = offset + end
                
                print(f"  Converting {chain}:{domain_name} [{start}-{end}] -> absolute [{abs_start}-{abs_end}]")
                
                for resid in range(abs_start, abs_end + 1):
                    absolute_residues.append(resid)
                    domain_info[resid] = {
                        'chain': chain,
                        'domain': domain_name,
                        'local_resid': resid - offset
                    }
        
        return sorted(set(absolute_residues)), domain_info
    
    def get_selected_atom_indices(self, universe, absolute_residues):
        """
        Get indices of CA atoms for selected absolute residue numbers
        Returns list of atom indices and list of residue labels
        """
        # Get all protein CA atoms
        sel = protein_backbone_selection(universe, getattr(self.args, "backbone_name", None))
        self.bb_name = sel.split()[-1]
        protein_ca = universe.select_atoms(sel)
        
        # Build mapping from absolute resid to atom index
        # KEY FIX: Use only residue number (no chain ID) since system is linearized
        resid_to_index = {}
        for atom in protein_ca:
            resid = atom.residue.resid
            resid_to_index[resid] = atom.index
        
        # Filter to requested residues
        selected_indices = []
        selected_labels = []
        missing_residues = []
        
        for resid in absolute_residues:
            if resid in resid_to_index:
                selected_indices.append(resid_to_index[resid])
                # Get domain info for labeling
                if resid in self.domain_info:
                    info = self.domain_info[resid]
                    label = f"{info['chain']}:{info['local_resid']}({info['domain']})"
                else:
                    label = f"res{resid}"
                selected_labels.append(label)
            else:
                missing_residues.append(resid)
        
        # Report missing residues (but don't fail if only a few are missing)
        if missing_residues:
            print(f"  Warning: {len(missing_residues)} residues not found in structure")
            if len(missing_residues) <= 10:
                print(f"    Missing: {missing_residues}")
            else:
                print(f"    First 10 missing: {missing_residues[:10]}")
        
        if not selected_indices:
            print("\nERROR: No selected residues found in the structure!")
            print(f"Available residues in structure: {min(resid_to_index.keys())} - {max(resid_to_index.keys())}")
            print(f"Total CA atoms: {len(protein_ca)}")
            print(f"Requested residues: {absolute_residues[:20]}...")
            return None, None
        
        print(f"  Successfully mapped {len(selected_indices)}/{len(absolute_residues)} residues")
        
        return selected_indices, selected_labels
    
    def extract_coordinates(self, universe, atom_indices):
        """
        Extract coordinates for selected atoms across all frames within time range
        """
        coordinates = []
        frame_times = []
        
        print(f"  Extracting coordinates from trajectory...")
        print(f"  Time range: {self.start_time_ps} - {self.end_time_ps} ps")
        
        # Count total frames for progress reporting
        total_frames = len(universe.trajectory)
        frames_processed = 0
        
        for ts in universe.trajectory:
            # Check time range
            if ts.time < self.start_time_ps:
                continue
            if self.end_time_ps != float('inf') and ts.time > self.end_time_ps:
                break
            
            coordinates.append(universe.atoms[atom_indices].positions.copy())
            frame_times.append(ts.time)
            frames_processed += 1
            
            # Progress indicator
            if frames_processed % 100 == 0:
                print(f"    Processed {frames_processed} frames...", end='\r')
        
        print(f"    Processed {frames_processed} frames total")
        
        if not coordinates:
            print(f"  ERROR: No frames selected within time range")
            return None, None
        
        return np.array(coordinates), np.array(frame_times)
    
    def calculate_distance_dccm(self, coordinates):
        """
        Calculate Distance-based Dynamic Cross-Correlation Matrix (DCCM)
        
        Uses fluctuations in distance from the average structure:
        d_i(t) = ||r_i(t) - r_i(avg)||
        
        Then computes: C_ij = corr(d_i, d_j)
        
        Parameters:
        -----------
        coordinates : np.ndarray, shape (n_frames, n_residues, 3)
            Cartesian coordinates of C-alpha atoms for each residue and frame
        
        Returns:
        --------
        dccm : np.ndarray, shape (n_residues, n_residues)
            Distance-based correlation matrix
        """
        n_frames, n_residues = coordinates.shape[0], coordinates.shape[1]
        
        print(f"  Calculating distance-based DCCM for {n_residues} residues...")
        
        # Reference = average structure (most stable reference)
        print("    Computing average structure...")
        ref_structure = np.mean(coordinates, axis=0)  # shape: (n_residues, 3)
        
        # Calculate distances from each residue to its reference position for each frame
        print("    Computing distances to reference...")
        distances = np.zeros((n_frames, n_residues))
        
        # Vectorized calculation
        for i in range(n_residues):
            diff = coordinates[:, i, :] - ref_structure[i]  # (n_frames, 3)
            distances[:, i] = np.linalg.norm(diff, axis=1)
        
        # Remove mean to get fluctuations
        print("    Computing fluctuations...")
        mean_distances = np.mean(distances, axis=0)
        fluctuations = distances - mean_distances
        
        # Calculate correlation matrix
        print("    Computing correlation matrix...")
        dccm = np.corrcoef(fluctuations, rowvar=False)
        
        # Replace NaN with 0 (occurs when residue has zero variance)
        dccm = np.nan_to_num(dccm)
        
        print(f"    DCCM shape: {dccm.shape}")
        print(f"    Mean correlation: {np.mean(dccm[np.triu_indices_from(dccm, k=1)]):.4f}")
        
        return dccm
    
    def filter_top_correlations(self, dcc_matrix, residue_labels):
        """
        Filter correlations based on top percent or max number of bonds
        
        Returns:
        --------
        list of tuples: (idx_i, idx_j, corr_value, label_i, label_j, chain1, resid1, chain2, resid2)
        """
        n_residues = len(residue_labels)
        
        # Get all unique pairs with absolute correlation above threshold
        pairs = []
        corr_count = 0
        anti_corr_count = 0
        
        for i in range(n_residues):
            for j in range(i + 1, n_residues):
                corr_value = dcc_matrix[i, j]
                abs_corr = abs(corr_value)
                
                # Apply sign-based filtering FIRST
                if self.select_corr_only and corr_value <= 0:
                    continue
                if self.select_anti_corr_only and corr_value >= 0:
                    continue
                
                # Then apply threshold filter
                if abs_corr >= self.pymol_threshold:
                    # Parse labels
                    label_i = residue_labels[i]
                    label_j = residue_labels[j]
                    
                    # Parse chain and resid from label (format: "A:319(RBD)")
                    match_i = re.match(r'([A-Z]):(\d+)\(([^)]+)\)', label_i)
                    match_j = re.match(r'([A-Z]):(\d+)\(([^)]+)\)', label_j)
                    
                    if match_i and match_j:
                        chain_i = match_i.group(1)
                        resid_i = int(match_i.group(2))
                        chain_j = match_j.group(1)
                        resid_j = int(match_j.group(2))
                        
                        pairs.append({
                            'idx_i': i,
                            'idx_j': j,
                            'corr_value': corr_value,
                            'label_i': label_i,
                            'label_j': label_j,
                            'chain_i': chain_i,
                            'resid_i': resid_i,
                            'chain_j': chain_j,
                            'resid_j': resid_j,
                            'abs_corr': abs_corr
                        })
                        
                        if corr_value > 0:
                            corr_count += 1
                        else:
                            anti_corr_count += 1
        
        if not pairs:
            if self.select_corr_only:
                print(f"    No positive correlations found above threshold {self.pymol_threshold}")
            elif self.select_anti_corr_only:
                print(f"    No negative correlations found above threshold {self.pymol_threshold}")
            else:
                print(f"    No correlations found above threshold {self.pymol_threshold}")
            return []
        
        # Print filtering statistics
        if self.select_corr_only:
            print(f"    Selected {corr_count} positive correlations (|r| >= {self.pymol_threshold})")
        elif self.select_anti_corr_only:
            print(f"    Selected {anti_corr_count} negative correlations (|r| >= {self.pymol_threshold})")
        else:
            print(f"    Total correlations above threshold {self.pymol_threshold}: {len(pairs)} (pos={corr_count}, neg={anti_corr_count})")
        
        # Sort by absolute correlation value (descending)
        pairs.sort(key=lambda x: x['abs_corr'], reverse=True)
        
        # Apply filtering based on top_projected_corr_max (priority) or top_projected_corr_percent
        if self.top_projected_corr_max is not None and self.top_projected_corr_max > 0:
            # Take top N pairs
            filtered_pairs = pairs[:self.top_projected_corr_max]
            print(f"    Filtered to top {self.top_projected_corr_max} correlations (from {len(pairs)} total)")
            
        elif self.top_projected_corr_percent is not None and self.top_projected_corr_percent > 0:
            # Take top percent
            n_top = max(1, int(len(pairs) * self.top_projected_corr_percent / 100))
            filtered_pairs = pairs[:n_top]
            print(f"    Filtered to top {self.top_projected_corr_percent}% ({n_top} of {len(pairs)} correlations)")
            
        else:
            # No filtering - use all pairs above threshold
            filtered_pairs = pairs
            print(f"    Using all {len(pairs)} correlations above threshold {self.pymol_threshold}")
        
        return filtered_pairs
    
    def extract_structure_at_time(self, tpr_file, xtc_file, target_time_ps, output_pdb):
        """
        Extract a PDB structure at a specific time point from trajectory
        """
        print(f"\n  Extracting structure at {target_time_ps} ps...")
        
        u = mda.Universe(tpr_file, xtc_file)
        
        # Find the frame closest to target_time_ps
        closest_frame = None
        min_time_diff = float('inf')
        
        for i, ts in enumerate(u.trajectory):
            time_diff = abs(ts.time - target_time_ps)
            if time_diff < min_time_diff:
                min_time_diff = time_diff
                closest_frame = i
            if ts.time > target_time_ps:
                break
        
        if closest_frame is None:
            print(f"    ERROR: Could not find frame near {target_time_ps} ps")
            return None
        
        # Extract and save the structure
        u.trajectory[closest_frame]
        protein = u.select_atoms("protein")
        
        # Save with original residue numbers
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            protein.write(output_pdb)
        
        print(f"    Extracted frame {closest_frame} at {u.trajectory[closest_frame].time:.1f} ps")
        print(f"    Saved to: {output_pdb}")
        
        return output_pdb
    
    def renumber_residues_for_pymol(self, input_pdb, output_pdb):
        """
        Renumber residues in PDB for PyMOL visualization
        Uses absolute residue numbers to map to chain and new residue numbers
        
        The input PDB has all residues in chain X with absolute numbers 1-4223
        We need to:
        1. Map absolute residue to correct chain based on offsets
        2. Renumber sequentially within each chain based on start_number_res
        """
        print(f"  Renumbering residues for PyMOL visualization...")
        
        # Build absolute range for each chain
        chain_absolute_ranges = {}
        for chain, offset in self.chain_offsets.items():
            start_abs = offset + 1
            end_abs = offset + self.chain_lengths[chain]
            chain_absolute_ranges[chain] = (start_abs, end_abs)
            print(f"    Chain {chain}: absolute residues {start_abs}-{end_abs} -> PyMOL residues {self.start_numbers[chain]}-{self.start_numbers[chain] + self.chain_lengths[chain] - 1}")
        
        # Read and modify PDB
        with open(input_pdb, 'r') as f:
            lines = f.readlines()
        
        modified_count = 0
        with open(output_pdb, 'w') as f:
            for line in lines:
                if line.startswith(('ATOM', 'HETATM')):
                    # Extract absolute residue number (PDB columns 22-26)
                    try:
                        abs_resid = int(line[22:26].strip())
                    except ValueError:
                        # If can't parse, keep original
                        f.write(line)
                        continue
                    
                    # Find which chain this residue belongs to
                    target_chain = None
                    new_resid = abs_resid
                    
                    for chain, (start_abs, end_abs) in chain_absolute_ranges.items():
                        if start_abs <= abs_resid <= end_abs:
                            target_chain = chain
                            # Calculate new residue number based on start_number for this chain
                            offset = self.chain_offsets[chain]
                            local_resid = abs_resid - offset
                            start_num = self.start_numbers.get(chain, 1)
                            new_resid = start_num + local_resid - 1
                            break
                    
                    if target_chain:
                        # Modify the line: change chain ID and residue number
                        new_line = (
                            line[:21] +                    # Keep up to chain column
                            target_chain +                 # New chain ID (A, B, or C)
                            f"{new_resid:4d}" +           # New residue number (right-aligned, 4 digits)
                            line[26:]                      # Keep the rest of the line
                        )
                        f.write(new_line)
                        modified_count += 1
                    else:
                        # Keep original for residues not in any chain (should not happen)
                        f.write(line)
                else:
                    f.write(line)
        
        print(f"    Renumbered {modified_count} residues")
        print(f"    Saved renumbered PDB to: {output_pdb}")
        return output_pdb
    
    def create_pymol_visualization(self, sim_name, dcc_matrix, residue_labels, pdb_file):
        """
        Create PyMOL visualization with correlation bonds
        Only shows bonds for selected residues, with optional filtering
        
        CORRECTED VERSION:
        - Uses bond() instead of distance()
        - Colors the bond selections directly
        - No domain coloring (clean ocean theme)
        """
        if not PYMOL_AVAILABLE:
            print("  PyMOL not available. Skipping visualization.")
            return
        
        print(f"\n  Creating PyMOL visualization for {sim_name}...")
        
        # Filter correlations based on top percent or max
        filtered_pairs = self.filter_top_correlations(dcc_matrix, residue_labels)
        
        if not filtered_pairs:
            print(f"    No correlations to display after filtering")
            return
        
        # Launch PyMOL
        if self.no_display_pymol:
            pymol.finish_launching(['pymol', '-c'])  # Command line mode
        else:
            pymol.finish_launching()
        
        # Load structure
        pymol_cmd.load(pdb_file)
        
        from pymol.cgo import CYLINDER

        # Define ocean color (cyan-green)
        pymol_cmd.set_color("ocean", [0.0, 0.7, 0.7])
        
        # Clean visualization
        pymol_cmd.hide("everything")
        pymol_cmd.show("cartoon")
        pymol_cmd.hide("spheres", "all")  
        pymol_cmd.color("ocean", "all")
        
        # Create bonds for filtered pairs
        from pymol.cgo import CYLINDER

        cgo_obj = []

        for pair in filtered_pairs:
            chain1 = pair['chain_i']
            resid1 = pair['resid_i']
            chain2 = pair['chain_j']
            resid2 = pair['resid_j']
            corr_value = pair['corr_value']

            bb = getattr(self, "bb_name", "CA")
            sel1 = f"chain {chain1} and resi {resid1} and name {bb}"
            sel2 = f"chain {chain2} and resi {resid2} and name {bb}"

            # pegar coordenadas
            try:
                coord1 = pymol_cmd.get_atom_coords(sel1)
                coord2 = pymol_cmd.get_atom_coords(sel2)
            except:
                continue

            # definir cor
            if corr_value > 0:
                color = [1.0, 0.0, 0.0]  # vermelho
            else:
                color = [0.0, 0.0, 1.0]  # azul

            # cilindro (linha)
            cgo_obj.extend([
                CYLINDER,
                coord1[0], coord1[1], coord1[2],
                coord2[0], coord2[1], coord2[2],
                0.2,  # espessura
                *color,
                *color
            ])

        # carregar tudo de uma vez
        if cgo_obj:
            pymol_cmd.load_cgo(cgo_obj, "correlations")
        
        # Show CA atoms as spheres for better visibility
        # Collect all unique residues from filtered pairs
        all_residues = set()
        for pair in filtered_pairs:
            all_residues.add((pair['chain_i'], pair['resid_i']))
            all_residues.add((pair['chain_j'], pair['resid_j']))
        
        for chain, resid in all_residues:
            selection = f"chain {chain} and resi {resid} and name {getattr(self, 'bb_name', 'CA')}"
            #pymol_cmd.show("spheres", selection)
            #pymol_cmd.set("sphere_scale", 0.25, selection)
            # Color spheres gray to not distract from bonds
            #pymol_cmd.color("grey", selection)
        
        # Set nice visualization parameters
        pymol_cmd.bg_color("white")
        pymol_cmd.set("ray_opaque_background", "off")
        pymol_cmd.set("antialias", 2)
        pymol_cmd.set("depth_cue", 0)
        
        # Save session
        pse_file = self.pymol_dir / f"{sim_name}_correlation_network.pse"
        pymol_cmd.save(str(pse_file))
        print(f"    Saved PyMOL session: {pse_file}")
        
        if not self.no_display_pymol:
            print("    PyMOL window open for interactive visualization")
            print("    Close PyMOL window to continue script execution")
        
        # Save image if in no-display mode
        #if self.no_display_pymol:
            #png_file = self.pymol_dir / f"{sim_name}_correlation_network.png"
            #pymol_cmd.png(str(png_file), width=1920, height=1080, dpi=300, ray=1)
            #print(f"    Saved image: {png_file}")
            #pymol_cmd.quit()
    
    def analyze_simulation(self, tpr_file, xtc_file, sim_name):
        """
        Analyze a single simulation
        """
        print(f"\n{'='*60}")
        print(f"Analyzing: {sim_name}")
        print(f"TPR: {tpr_file}")
        print(f"XTC: {xtc_file}")
        print(f"{'='*60}")
        
        # Load universe
        u = mda.Universe(tpr_file, xtc_file, guess_bonds=False)
        print(f"Loaded: {len(u.trajectory)} frames, {len(u.atoms)} atoms")
        
        # Convert selections to absolute residue numbers
        absolute_residues, self.domain_info = self.convert_to_absolute_residues()
        
        if not absolute_residues:
            print(f"ERROR: No residues selected for simulation {sim_name}")
            return None
        
        # Get atom indices for selected residues
        atom_indices, residue_labels = self.get_selected_atom_indices(u, absolute_residues)
        
        if atom_indices is None or len(atom_indices) == 0:
            return None
        
        # Extract coordinates
        coordinates, frame_times = self.extract_coordinates(u, atom_indices)
        
        if coordinates is None:
            return None
        
        print(f"  Coordinates shape: {coordinates.shape}")
        
        # Calculate distance-based DCCM
        dcc_matrix = self.calculate_distance_dccm(coordinates)
        
        # For compatibility, also store as correlation_matrix
        correlation_matrix = dcc_matrix.copy()
        
        # Extract structure at start_time_ps
        temp_pdb = self.pymol_dir / f"{sim_name}_temp_structure.pdb"
        extracted_pdb = self.extract_structure_at_time(tpr_file, xtc_file, self.start_time_ps, str(temp_pdb))
        
        if extracted_pdb:
            # Renumber residues for better visualization
            renumbered_pdb = self.pymol_dir / f"{sim_name}_renumbered_structure.pdb"
            final_pdb = self.renumber_residues_for_pymol(str(extracted_pdb), str(renumbered_pdb))
            
            # Create PyMOL visualization
            self.create_pymol_visualization(sim_name, dcc_matrix, residue_labels, final_pdb)
        
        return {
            'sim_name': sim_name,
            'correlation_matrix': correlation_matrix,
            'dcc_matrix': dcc_matrix,
            'residues': residue_labels,
            'frame_times': frame_times,
            'coordinates': coordinates,
            'n_frames': len(frame_times),
            'n_residues': len(residue_labels),
            'chain_offsets': self.chain_offsets,
            'domain_info': self.domain_info
        }
    
    def analyze_all_simulations(self):
        """
        Analyze all simulations
        """
        print("\n" + "="*60)
        print("STARTING CORRELATION ANALYSIS")
        print("="*60)
        
        for i, (tpr, xtc) in enumerate(zip(self.tpr_files, self.xtc_files)):
            sim_name = f"sim{i+1}"
            result = self.analyze_simulation(tpr, xtc, sim_name)
            if result:
                self.results[result['sim_name']] = result
        
        print(f"\nSuccessfully analyzed {len(self.results)} simulations")
        return self.results
    
    def save_results(self):
        """
        Save correlation results to files
        """
        print("\n" + "="*60)
        print("SAVING RESULTS")
        print("="*60)
        
        for sim_name, data in self.results.items():
            # Save correlation matrix
            corr_file = self.tsv_dir / f"{sim_name}_correlation_matrix.tsv"
            df_corr = pd.DataFrame(data['correlation_matrix'], 
                                   index=data['residues'], 
                                   columns=data['residues'])
            df_corr.to_csv(corr_file, sep='\t', float_format='%.4f')
            print(f"Saved: {corr_file}")
            
            # Save DCC matrix
            dcc_file = self.tsv_dir / f"{sim_name}_dcc_matrix.tsv"
            df_dcc = pd.DataFrame(data['dcc_matrix'], 
                                  index=data['residues'], 
                                  columns=data['residues'])
            df_dcc.to_csv(dcc_file, sep='\t', float_format='%.4f')
            print(f"Saved: {dcc_file}")
            
            # Save as pickle
            pickle_file = self.pkl_dir / f"{sim_name}_correlation_data.pkl"
            with open(pickle_file, 'wb') as f:
                pickle.dump(data, f)
            print(f"Saved: {pickle_file}")
    
    def plot_correlation_matrix(self, correlation_matrix, residues, title, output_file):
        """
        Plot correlation matrix as heatmap
        """
        fig, ax = plt.subplots(figsize=(20, 18))
        
        # Create custom colormap
        from matplotlib.colors import LinearSegmentedColormap
        cmap = LinearSegmentedColormap.from_list("blue_white_red", 
                                                  ["#0072B2", "#9CC9E6", "#FFFFFF", "#F2B38F", "#D55E00"])
        
        im = ax.imshow(correlation_matrix, cmap=cmap, vmin=-1, vmax=1, aspect='auto')
        
        # Add colorbar
        cbar = plt.colorbar(im, ax=ax, shrink=0.8)
        cbar.set_label('Correlation', fontsize=14, fontweight='bold')
        cbar.ax.tick_params(labelsize=12)
        
        # Set labels
        ax.set_xlabel('Residues', fontsize=14, fontweight='bold')
        ax.set_ylabel('Residues', fontsize=14, fontweight='bold')
        ax.set_title(title, fontsize=16, fontweight='bold')
        
        # Set ticks (show every ~20th residue)
        n_residues = len(residues)
        tick_step = max(1, n_residues // 30)
        tick_indices = list(range(0, n_residues, tick_step))
        
        ax.set_xticks(tick_indices)
        ax.set_yticks(tick_indices)
        ax.set_xticklabels([residues[i] for i in tick_indices], rotation=90, fontsize=6)
        ax.set_yticklabels([residues[i] for i in tick_indices], fontsize=6)
        
        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        plt.close()
        print(f"Saved plot: {output_file}")
    
    def generate_plots(self):
        """
        Generate correlation matrix plots
        """
        print("\n" + "="*60)
        print("GENERATING PLOTS")
        print("="*60)
        
        for sim_name, data in self.results.items():
            # Plot correlation matrix
            corr_plot = self.figures_dir / f"{sim_name}_correlation_matrix.png"
            self.plot_correlation_matrix(
                data['correlation_matrix'],
                data['residues'],
                f"{sim_name} - Distance-based DCCM",
                corr_plot
            )
            
            # Plot DCC matrix (same as correlation matrix for distance-based method)
            dcc_plot = self.figures_dir / f"{sim_name}_dcc_matrix.png"
            self.plot_correlation_matrix(
                data['dcc_matrix'],
                data['residues'],
                f"{sim_name} - Distance-based DCCM",
                dcc_plot
            )
            
            # Generate average correlation per residue
            avg_corr = np.mean(data['correlation_matrix'], axis=1)
            
            fig, ax = plt.subplots(figsize=(14, 8))
            
            # Color bars by chain
            colors = []
            for residue in data['residues']:
                if residue.startswith('A:'):
                    colors.append(OKABE_ITO[0])
                elif residue.startswith('B:'):
                    colors.append(OKABE_ITO[1])
                elif residue.startswith('C:'):
                    colors.append(OKABE_ITO[3])
                else:
                    colors.append('gray')
            
            ax.bar(range(len(avg_corr)), avg_corr, color=colors, alpha=0.7, edgecolor='black', linewidth=0.5)
            ax.set_xlabel('Residue Index', fontsize=14, fontweight='bold')
            ax.set_ylabel('Average Correlation', fontsize=14, fontweight='bold')
            ax.set_title(f'{sim_name} - Average Correlation per Residue (Distance-based DCCM)', 
                        fontsize=16, fontweight='bold')
            ax.grid(True, alpha=0.3, linestyle='--')
            
            # Add legend for chains
            from matplotlib.patches import Patch
            legend_elements = [
                Patch(facecolor=OKABE_ITO[0], alpha=0.7, label='Chain A'),
                Patch(facecolor=OKABE_ITO[1], alpha=0.7, label='Chain B'),
                Patch(facecolor=OKABE_ITO[3], alpha=0.7, label='Chain C')
            ]
            ax.legend(handles=legend_elements, loc='upper right', fontsize=12)
            
            # Add residue labels on x-axis (show every ~20th residue)
            n_residues = len(data['residues'])
            tick_step = max(1, n_residues // 20)
            tick_indices = list(range(0, n_residues, tick_step))
            ax.set_xticks(tick_indices)
            ax.set_xticklabels([data['residues'][i] for i in tick_indices], rotation=45, ha='right', fontsize=8)
            
            plt.tight_layout()
            avg_plot = self.figures_dir / f"{sim_name}_avg_correlation.png"
            plt.savefig(avg_plot, dpi=300, bbox_inches='tight')
            plt.close()
            print(f"Saved plot: {avg_plot}")
    
    def print_configuration(self):
        """Print analysis configuration"""
        print(f"\n{'='*60}")
        print("CORRELATION ANALYSIS CONFIGURATION")
        print(f"{'='*60}")
        print(f"TPR files: {self.tpr_files}")
        print(f"XTC files: {self.xtc_files}")
        print(f"Chain lengths: {self.chain_lengths}")
        print(f"Chain offsets: {self.chain_offsets}")
        print(f"Start numbers: {self.start_numbers}")
        print(f"Residue selections: {self.residue_selections}")
        print(f"Ligand name: {self.ligand_name if self.ligand_name else 'Not used'}")
        print(f"Time range: {self.start_time_ps} - {self.end_time_ps} ps")
        print(f"Reference time for alignment: {self.time_ref_ps} ps")
        print(f"PyMOL threshold: {self.pymol_threshold}")
        print(f"Top correlations percent: {self.top_projected_corr_percent if self.top_projected_corr_percent else 'None'}")
        print(f"Top correlations max: {self.top_projected_corr_max if self.top_projected_corr_max else 'None'}")
        print(f"Select positive correlations only: {self.select_corr_only}")
        print(f"Select negative correlations only: {self.select_anti_corr_only}")
        print(f"PyMOL display: {'Disabled' if self.no_display_pymol else 'Enabled'}")
        print(f"Output directory: {self.output}")
        print(f"{'='*60}\n")
    
    def print_summary(self):
        """
        Print summary statistics
        """
        print("\n" + "="*60)
        print("CORRELATION ANALYSIS SUMMARY")
        print("="*60)
        
        for sim_name, data in self.results.items():
            print(f"\n{sim_name}:")
            print(f"  Number of frames: {data['n_frames']}")
            print(f"  Number of residues: {data['n_residues']}")
            
            corr_matrix = data['correlation_matrix']
            
            # Get upper triangle values (excluding diagonal)
            triu_indices = np.triu_indices_from(corr_matrix, k=1)
            correlations = corr_matrix[triu_indices]
            
            print(f"  Distance-based DCCM statistics:")
            print(f"    Mean correlation: {np.mean(correlations):.4f}")
            print(f"    Std correlation: {np.std(correlations):.4f}")
            print(f"    Range: [{np.min(correlations):.4f}, {np.max(correlations):.4f}]")
            
            # Find most correlated pairs
            max_idx = np.argmax(correlations)
            min_idx = np.argmin(correlations)
            
            i, j = triu_indices[0][max_idx], triu_indices[1][max_idx]
            print(f"  Most correlated pair: {data['residues'][i]} - {data['residues'][j]} (r={correlations[max_idx]:.4f})")
            
            i, j = triu_indices[0][min_idx], triu_indices[1][min_idx]
            print(f"  Most anti-correlated pair: {data['residues'][i]} - {data['residues'][j]} (r={correlations[min_idx]:.4f})")
            
            # Count pairs above threshold
            for threshold in [0.5, 0.7, 0.9]:
                high_corr = np.sum(np.abs(correlations) >= threshold)
                pct = 100 * high_corr / len(correlations) if len(correlations) > 0 else 0
                print(f"  Pairs with |r| >= {threshold}: {high_corr} ({pct:.1f}%)")
    
    def run(self):
        """
        Main execution function
        """
        # Analyze simulations
        self.analyze_all_simulations()
        
        if not self.results:
            print("ERROR: No simulations were successfully analyzed!")
            return
        
        # Save results
        self.save_results()
        
        # Generate plots
        self.generate_plots()
        
        # Print summary
        self.print_summary()
        
        print("\n" + "="*60)
        print("ANALYSIS COMPLETE!")
        print(f"Results saved to: {self.output}")
        print(f"  TSV files: {self.tsv_dir}")
        print(f"  Figures: {self.figures_dir}")
        print(f"  Pickle files: {self.pkl_dir}")
        print(f"  PyMOL files: {self.pymol_dir}")
        print("="*60)


def main():
    parser = argparse.ArgumentParser(
        description='Distance-based DCCM Analysis for MD Simulations with PyMOL Visualization',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
IMPORTANT NOTES:
  This script calculates DISTANCE-BASED Dynamic Cross-Correlation (DCCM):
    - For each residue: d_i(t) = distance from average structure
    - Correlation: C_ij = corr(d_i, d_j)
  
  This method captures correlated expansion/contraction motions.
  
  The script handles LINEARIZED topologies where:
    - All chains are concatenated into a single segment
    - Residue numbering is continuous (e.g., 1-4223 for trimeric spike)
    - Chain IDs are NOT encoded in the structure
  
  PyMOL VISUALIZATION:
    - Extracts structure at start_time_ps
    - Renumbers residues based on offsets and start numbers
    - Creates REAL bonds for correlations above threshold
    - Red bonds = positive correlation, Blue bonds = negative correlation
    - Protein shown in ocean color (cyan-green)
    - CA atoms shown as spheres only for residues with correlations
  
  CORRELATION FILTERING:
    - --pymol_threshold: minimum absolute correlation value (default: 0.8)
    - --top_projected_corr_percent: show only top X% correlations (default: None)
    - --top_projected_corr_max: show only top X correlations (default: None)
    - --select_corr_only: show only positive correlations (r > 0)
    - --select_anti_corr_only: show only negative correlations (r < 0)
    - If both are None, shows all correlations above threshold
    - If both are set, --top_projected_corr_max takes priority
    - Cannot use --select_corr_only and --select_anti_corr_only together

Examples:
  # Show only positive correlations (top 5%)
  python3 dccm.py --tpr_files sim.tpr --xtc_files sim.xtc \\
           --input_len_chain "fix=A:1273,B:1273,C:1273" \\
           --start_number_res "fix=A:1,B:34,C:1" \\
           --residue_selection "A:RBD=319:541,NTD=13:303" \\
           --start_time_ps 10000 \\
           --select_corr_only \\
           --top_projected_corr_percent 5 \\
           --output correlation_results

  # Show only negative correlations (top 100)
  python3 dccm.py --tpr_files sim.tpr --xtc_files sim.xtc \\
           --input_len_chain "fix=A:1273,B:1273,C:1273" \\
           --start_number_res "fix=A:1,B:34,C:1" \\
           --residue_selection "A:RBD=319:541,NTD=13:303" \\
           --start_time_ps 10000 \\
           --select_anti_corr_only \\
           --top_projected_corr_max 100 \\
           --output correlation_results
        """
    )
    
    # Required arguments
    parser.add_argument("--tpr_files", nargs="+", required=True,
                        help='TPR topology files')
    parser.add_argument("--xtc_files", nargs="+", required=True,
                        help='XTC trajectory files')
    parser.add_argument("--residue_selection", type=str, required=True,
                        help='Per-chain domains for correlation analysis')
    parser.add_argument("--input_len_chain", type=str, required=True,
                        help='Chain lengths: fix=A:1273,B:1273,C:1273 (REQUIRED for offset calculation)')
    parser.add_argument("--start_number_res", type=str, required=True,
                        help='Start numbers for each chain: fix=A:1,B:34,C:1 (REQUIRED for PyMOL renumbering)')
    
    # Optional arguments
    parser.add_argument("--ligand_name", type=str,
                        help='Ligand name for center of mass calculation (e.g., LIG)')
    parser.add_argument("--start_time_ps", type=float, default=0,
                        help='Start time in picoseconds (default: 0)')
    parser.add_argument("--end_time_ps", type=float,
                        help='End time in picoseconds (default: last frame)')
    parser.add_argument("--time_ref_ps", type=float, default=0,
                        help='Reference time for alignment in picoseconds (default: 0)')
    parser.add_argument("--backbone_name", default=None,
                        help="atom name of the backbone site, one per residue "
                        "(default: CA if the structure has it, else BB for a Martini "
                        "coarse-grained model)")
    parser.add_argument("--output", default="correlation_results",
                        help='Output directory (default: correlation_results)')
    
    # PyMOL visualization arguments
    parser.add_argument("--pymol_threshold", type=float, default=0.8,
                        help='Correlation threshold for PyMOL bonds (default: 0.8)')
    parser.add_argument("--no_display_pymol", action='store_true',
                        help='Do not display PyMOL window (save session only)')
    parser.add_argument("--pymol_output", type=str, default="pymol_visualization",
                        help='PyMOL output prefix (default: pymol_visualization)')
    
    # Top correlation filtering arguments
    parser.add_argument("--top_projected_corr_percent", type=float, default=None,
                        help='Show only top X percent of correlations (default: None)')
    parser.add_argument("--top_projected_corr_max", type=int, default=None,
                        help='Show only top X correlations (default: None)')
    
    # Sign-based filtering arguments
    parser.add_argument("--select_corr_only", action='store_true',
                        help='Show only positive correlations (r > 0)')
    parser.add_argument("--select_anti_corr_only", action='store_true',
                        help='Show only negative correlations (r < 0)')
    
    args = parser.parse_args()
    
    # Check if PyMOL is available when visualization is requested
    if not PYMOL_AVAILABLE and not args.no_display_pymol:
        print("Warning: PyMOL not available. Running without visualization.")
        args.no_display_pymol = True
    
    # Validate top correlation arguments
    if args.top_projected_corr_percent is not None and (args.top_projected_corr_percent <= 0 or args.top_projected_corr_percent > 100):
        print("Warning: --top_projected_corr_percent must be between 0 and 100. Disabling filter.")
        args.top_projected_corr_percent = None
    
    if args.top_projected_corr_max is not None and args.top_projected_corr_max <= 0:
        print("Warning: --top_projected_corr_max must be positive. Disabling filter.")
        args.top_projected_corr_max = None
    
    # Validate sign-based filters
    if args.select_corr_only and args.select_anti_corr_only:
        print("ERROR: Cannot use both --select_corr_only and --select_anti_corr_only simultaneously")
        sys.exit(1)
    
    # Run analysis
    analyzer = CorrelationAnalyzer(args)
    analyzer.run()


if __name__ == "__main__":
    main()

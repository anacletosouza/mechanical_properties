#!/usr/bin/env python3

import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import rms, align
from pathlib import Path
import argparse
import sys
import re
import warnings
warnings.filterwarnings('ignore')

import matplotlib.pyplot as plt

import os as _os
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _selection import backbone_selection, protein_backbone_selection  # noqa: E402
from _plain_axes import series_style, OKABE_ITO, PlainFormatter  # noqa: E402
from matplotlib.ticker import AutoMinorLocator
from scipy import stats


class RMSFAnalyzer:

    def __init__(self, args):
        self.args = args
        self.results = {}
        self.per_residue_data = {}  # Store per-residue RMSF values

        self.validate_inputs()

        self.tpr_files = [str(Path(f).resolve()) for f in args.tpr_files]
        self.xtc_files = [str(Path(f).resolve()) for f in args.xtc_files]

        self.setup_output_dirs()

        # Parse chain lengths (kept for compatibility but not used for offset)
        self.chain_lengths = self.parse_chain_lengths(getattr(args, "input_len_chain", None))
        
        # Parse residue selection (per-chain domains)
        self.residue_selections = self.parse_residue_selection(args.residue_selection)
        
        # Parse atom selections for backbone (default: CA for RMSF)
        self.atom_selections = self.parse_atom_selections(args.atom_selection)

    def validate_inputs(self):
        if len(self.args.tpr_files) != len(self.args.xtc_files):
            sys.exit("Error: number of TPR and XTC files must match")

    def setup_output_dirs(self):
        self.output = Path(self.args.output).resolve()
        self.tsv_dir = self.output / "TSV"
        self.figures_dir = self.output / "FIGURES"
        
        # Create main directories
        self.tsv_dir.mkdir(parents=True, exist_ok=True)
        self.figures_dir.mkdir(parents=True, exist_ok=True)
        
        # Create subdirectories for figures
        self.between_chains_dir = self.figures_dir / "BETWEEN_CHAINS"
        self.between_simulations_dir = self.figures_dir / "BETWEEN_SIMULATIONS"
        self.others_dir = self.figures_dir / "OTHERS"
        
        self.between_chains_dir.mkdir(parents=True, exist_ok=True)
        self.between_simulations_dir.mkdir(parents=True, exist_ok=True)
        self.others_dir.mkdir(parents=True, exist_ok=True)
        
        print(f"Output directory: {self.output}")
        print(f"  TSV files: {self.tsv_dir}")
        print(f"  Figures:")
        print(f"    BETWEEN_CHAINS: {self.between_chains_dir}")
        print(f"    BETWEEN_SIMULATIONS: {self.between_simulations_dir}")
        print(f"    OTHERS: {self.others_dir}")

    # ============================================================
    # Parse chain lengths (kept for compatibility)
    # ============================================================
    def parse_chain_lengths(self, s):
        if not s:
            return None

        if s.startswith("fix="):
            s = s[4:]

        matches = re.findall(r'([A-Za-z0-9_]+):(\d+)', s)
        chain_lengths = {k: int(v) for k, v in matches}

        print(f"Chain lengths: {chain_lengths}")
        return chain_lengths

    # ============================================================
    # Parse residue selection by chain
    # Example: "A:RBD=319:541,NTD=13:303;B:FP=788:806"
    # ============================================================
    def parse_residue_selection(self, s):
        if not s:
            return {}

        result = {}

        # separa por cadeia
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

        print(f"Residue selections (per chain): {result}")
        return result

    def parse_atom_selections(self, s):
        if not s:
            return {}  # resolved from the structure: CA (all-atom) or BB (coarse-grained)

        if s.startswith("fix="):
            s = s[4:]

        matches = re.findall(r'([A-Za-z0-9_]+)="([^"]+)"', s)
        return {k: v for k, v in matches}

    def build_base_selection(self, u):
        # one site per residue: the given selection, else CA (all-atom) or BB (Martini)
        if "backbone" in self.atom_selections:
            return self.atom_selections["backbone"]
        return backbone_selection(u, getattr(self.args, "backbone_name", None))

    # ============================================================
    # Build chain offsets (kept but NOT used for selection)
    # ============================================================
    def build_chain_offsets(self, chain_lengths):
        offsets = {}
        current = 0

        for chain, length in chain_lengths.items():
            offsets[chain] = current
            current += length

        print(f"Chain offsets: {offsets}")
        return offsets

    # ============================================================
    # Get domain info (using local numbering only)
    # ============================================================
    def get_global_domains(self):
        """Return dictionary with domain info using local numbering"""
        if not self.residue_selections:
            return {}
        
        global_domains = {}
        
        for chain, domains in self.residue_selections.items():
            for domain, res_range in domains.items():
                local_start, local_end = map(int, res_range.split(":"))
                
                key = f"{chain}_{domain}"
                global_domains[key] = {
                    'chain': chain,
                    'domain': domain,
                    'local_start': local_start,
                    'local_end': local_end
                }
        
        return global_domains

    def analyze(self):
        """Calculate per-residue RMSF for all simulations"""
        
        for i, (tpr, xtc) in enumerate(zip(self.tpr_files, self.xtc_files)):

            name = f"sim{i+1}"
            print(f"\n{'='*60}")
            print(f"=== {name} ===")
            print(f"{'='*60}")

            u = mda.Universe(tpr, xtc, guess_bonds=False)
            print(f"  Loaded: {len(u.trajectory)} frames, {len(u.atoms)} atoms")

            # ============================================================
            # KEY FIX 1: Align trajectory to remove global motion
            # ============================================================
            print("  Aligning trajectory to protein CA...")
            align.AlignTraj(u, u, select=protein_backbone_selection(u, getattr(self.args, "backbone_name", None)),
                            in_memory=True).run()
            print("  Alignment complete")
            
            # ============================================================
            # KEY FIX 2: Get sequential indices for protein CA atoms
            # ============================================================
            protein_ca = u.select_atoms(protein_backbone_selection(u, getattr(self.args, "backbone_name", None)))
            n_residues_total = len(protein_ca.residues)
            seq_ids = np.arange(1, n_residues_total + 1)
            
            chain_offsets = {}
            current = 0

            for chain, length in self.chain_lengths.items():
                chain_offsets[chain] = current
                current += length
            
            print(f"  Protein CA atoms: {len(protein_ca)}")
            print(f"  Sequential residue IDs: {seq_ids[0]} to {seq_ids[-1]}")
            
            base_sel = self.build_base_selection(u)
            print(f"  Base selection: {base_sel}")

            # Get domain definitions (using local numbering only)
            domain_info_dict = self.get_global_domains()
            
            if not domain_info_dict:
                print("  ERROR: No valid domains found! Check residue selections.")
                continue
            
            # Store RMSF results for this simulation
            self.per_residue_data[name] = {}
            self.results[name] = {}
            
            # Process each domain
            for domain_key, domain_info in domain_info_dict.items():
                print(f"\n  Processing {domain_key}")
                
                local_start = domain_info['local_start']
                local_end = domain_info['local_end']
                chain = domain_info['chain']
                
                # ============================================================
                # KEY FIX 3: Select domain using sequential indices
                # ============================================================
                offset = chain_offsets[chain]

                global_start = offset + local_start
                global_end = offset + local_end

                idx = np.where((seq_ids >= global_start) & (seq_ids <= global_end))[0]

                domain_atoms = protein_ca[idx]
                
                n_residues_actual = len(domain_atoms)
                n_residues_expected = local_end - local_start + 1
                
                print(f"    Expected residues: {n_residues_expected}, Found: {n_residues_actual}")
                
                if n_residues_actual == 0:
                    print(f"    ⚠️ No residues found for {domain_key}")
                    continue
                
                print(f"    Selected {len(domain_atoms)} CA atoms")
                
                # Prepare array to store coordinates for all frames
                n_frames = len(u.trajectory)
                coordinates = np.zeros((n_frames, n_residues_actual, 3))
                
                # Collect coordinates for all frames (after start_time)
                frame_idx = 0
                
                for ts in u.trajectory:
                    if self.args.start_time_ps and ts.time < self.args.start_time_ps:
                        continue
                    
                    # ============================================================
                    # KEY FIX 4: Direct indexing without resid lookup
                    # ============================================================
                    coordinates[frame_idx, :] = domain_atoms.positions
                    
                    frame_idx += 1
                
                # Trim to actual number of frames
                coordinates = coordinates[:frame_idx]
                n_valid_frames = frame_idx
                
                if n_valid_frames < 2:
                    print(f"    ⚠️ Insufficient frames for analysis (only {n_valid_frames} frames)")
                    continue
                
                print(f"    Analyzing {n_valid_frames} frames")
                
                # Calculate mean structure (average coordinates)
                mean_coords = np.mean(coordinates, axis=0)
                
                # Calculate RMSF for each residue
                rmsf_values = np.zeros(n_residues_actual)
                for j in range(n_residues_actual):
                    # Fluctuations around mean
                    fluctuations = coordinates[:, j] - mean_coords[j]
                    # RMSF = sqrt(mean of squared fluctuations)
                    rmsf_values[j] = np.sqrt(np.mean(np.sum(fluctuations**2, axis=1)))
                
                # Create local residue numbers (sequential within domain)
                local_residues = np.arange(local_start, local_start + n_residues_actual)
                
                # Store results
                self.results[name][domain_key] = {
                    'rmsf': rmsf_values,
                    'local_residues': local_residues,
                    'chain': chain,
                    'domain': domain_info['domain']
                }
                
                # Also store in per_residue_data for easy access
                self.per_residue_data[name][domain_key] = {
                    'local_resid': local_residues,
                    'rmsf_Angstrom': rmsf_values,
                    'chain': chain,
                    'domain': domain_info['domain']
                }
                
                print(f"    RMSF mean: {np.mean(rmsf_values):.2f} ± {np.std(rmsf_values):.2f} Å")
                print(f"    RMSF range: [{np.min(rmsf_values):.2f}, {np.max(rmsf_values):.2f}] Å")
        
        print("\nAnalysis complete")

    # ============================================================
    # SAVE TSV files
    # ============================================================

    def save(self):
        """Save RMSF results to TSV files"""
        print("\n" + "="*60)
        print("Saving TSV files")
        print("="*60)

        if not self.per_residue_data:
            print("No results to save!")
            return

        # Save per-simulation per-domain files
        for sim, domains in self.per_residue_data.items():
            for domain_key, data in domains.items():
                local_resid = data['local_resid']
                rmsf_vals = data['rmsf_Angstrom']
                
                df = pd.DataFrame({
                    'Local_Residue': local_resid,
                    'Chain': [data['chain']] * len(local_resid),
                    'Domain': [data['domain']] * len(local_resid),
                    'RMSF_Angstrom': rmsf_vals
                })
                
                safe_sim = sim.replace('/', '_')
                safe_domain = domain_key.replace('/', '_').replace(' ', '_')
                out_file = self.tsv_dir / f"{safe_sim}_{safe_domain}_rmsf.tsv"
                df.to_csv(out_file, sep="\t", index=False, float_format='%.3f')
                print(f"Saved: {out_file}")

        # Save summary statistics
        summary_data = []
        for sim, domains in self.per_residue_data.items():
            for domain_key, data in domains.items():
                rmsf_vals = data['rmsf_Angstrom']
                summary_data.append({
                    'Simulation': sim,
                    'Domain': domain_key,
                    'Chain': data['chain'],
                    'Mean_RMSF_Angstrom': f"{np.mean(rmsf_vals):.3f}",
                    'Std_RMSF_Angstrom': f"{np.std(rmsf_vals):.3f}",
                    'Min_RMSF_Angstrom': f"{np.min(rmsf_vals):.3f}",
                    'Max_RMSF_Angstrom': f"{np.max(rmsf_vals):.3f}",
                    'Median_RMSF_Angstrom': f"{np.median(rmsf_vals):.3f}",
                    'N_Residues': len(rmsf_vals)
                })
        
        if summary_data:
            df_stats = pd.DataFrame(summary_data)
            out_stats = self.tsv_dir / "rmsf_statistics.tsv"
            df_stats.to_csv(out_stats, sep="\t", index=False)
            print(f"Saved: {out_stats}")

        # Create combined file with all simulations and domains
        all_data = []
        for sim, domains in self.per_residue_data.items():
            for domain_key, data in domains.items():
                local_resid = data['local_resid']
                rmsf_vals = data['rmsf_Angstrom']
                
                for idx in range(len(local_resid)):
                    all_data.append({
                        'Simulation': sim,
                        'Domain': domain_key,
                        'Chain': data['chain'],
                        'Local_Residue': local_resid[idx],
                        'RMSF_Angstrom': rmsf_vals[idx]
                    })
        
        if all_data:
            df_all = pd.DataFrame(all_data)
            out_all = self.tsv_dir / "rmsf_all_data.tsv"
            df_all.to_csv(out_all, sep="\t", index=False, float_format='%.3f')
            print(f"Saved: {out_all}")

    # ============================================================
    # PLOTTING - BETWEEN CHAINS
    # ============================================================
    
    def plot_between_chains(self):
        """Compare same domain across different chains within each simulation"""
        print("\n" + "="*60)
        print("Generating Between-Chains Comparison Plots")
        print("="*60)
        
        if not self.per_residue_data:
            print("No results to plot!")
            return
        
        # For each simulation, plot each domain comparing all chains
        for sim, sim_data in self.per_residue_data.items():
            # Group data by domain name for this simulation
            domain_groups = {}
            for domain_key, data in sim_data.items():
                domain_name = data['domain']
                if domain_name not in domain_groups:
                    domain_groups[domain_name] = []
                domain_groups[domain_name].append(data)
            
            # For each domain that appears in multiple chains
            for domain_name, chain_data_list in domain_groups.items():
                if len(chain_data_list) > 1:
                    fig, ax = plt.subplots(figsize=(14, 6))
                    
                    colors = [series_style(i)[0] for i in range(len(chain_data_list))]
                    
                    for idx, data in enumerate(chain_data_list):
                        local_resid = data['local_resid']
                        rmsf_values = data['rmsf_Angstrom']
                        chain = data['chain']
                        
                        ax.plot(local_resid, rmsf_values, 
                               label=f'Chain {chain}', color=colors[idx], ls=series_style(idx)[1],
                               linewidth=1.5, alpha=0.7,
                               marker='o', markersize=3, markevery=max(1, len(local_resid)//50))
                    
                    ax.set_xlabel(f'Residue Number ({domain_name})', fontsize=16, fontweight='bold')
                    ax.set_ylabel('RMSF (Å)', fontsize=16, fontweight='bold')
                    ax.tick_params(axis='both', labelsize=16)
                    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
                    ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
                    ax.set_title(f'{sim}: {domain_name} - Comparison Across Chains', fontsize=16, fontweight='bold')
                    ax.legend(loc='best', fontsize=14, framealpha=0.9)
                    ax.grid(False) #grid(True, alpha=0.3, linestyle='--')
                    #ax.xaxis.set_minor_locator(AutoMinorLocator())
                    #ax.yaxis.set_minor_locator(AutoMinorLocator())
                    
                    plt.tight_layout()
                    
                    for fmt in ['png', 'svg']:
                        safe_sim = sim.replace('/', '_')
                        output_file = self.between_chains_dir / f"{safe_sim}_{domain_name}_between_chains.{fmt}"
                        plt.savefig(output_file, dpi=500, bbox_inches='tight')
                        print(f"Saved: {output_file}")
                    
                    plt.close()
                    
                    # Also create subplot version with mean ± std across chains
                    if len(chain_data_list) >= 2:
                        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
                        
                        rmsf_matrix = []
                        ref_residues = chain_data_list[0]['local_resid']
                        
                        for data in chain_data_list:
                            rmsf_values = data['rmsf_Angstrom']
                            local_resid = data['local_resid']
                            chain = data['chain']
                            
                            if len(local_resid) != len(ref_residues):
                                rmsf_values = np.interp(ref_residues, local_resid, rmsf_values)
                            
                            rmsf_matrix.append(rmsf_values)
                            ax1.plot(ref_residues, rmsf_values, 
                                    label=f'Chain {chain}', linewidth=1.5, alpha=0.7)
                        
                        rmsf_matrix = np.array(rmsf_matrix)
                        mean_rmsf = np.mean(rmsf_matrix, axis=0)
                        std_rmsf = np.std(rmsf_matrix, axis=0)
                        
                        ax2.plot(ref_residues, mean_rmsf, 'k-', linewidth=2, label='Mean')
                        ax2.fill_between(ref_residues, mean_rmsf - std_rmsf, mean_rmsf + std_rmsf, 
                                        alpha=0.3, color='gray', label='±1 Std Dev')
                        
                        for ax in [ax1, ax2]:
                            ax.set_xlabel(f'Residue Number ({domain_name})', fontsize=16, fontweight='bold')
                            ax.set_ylabel('RMSF (Å)', fontsize=16, fontweight='bold')
                            ax.tick_params(axis='both', labelsize=16)
                            ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
                            ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
                            ax.grid(False)#True, alpha=0.3, linestyle='--')
                            #ax.xaxis.set_minor_locator(AutoMinorLocator())
                            #ax.yaxis.set_minor_locator(AutoMinorLocator())
                        
                        ax1.set_title(f'Individual Chains', fontsize=16, fontweight='bold')
                        ax1.legend(loc='best', fontsize=14, framealpha=0.9)
                        ax2.set_title(f'Mean ± Std Dev Across Chains', fontsize=16, fontweight='bold')
                        ax2.legend(loc='best', fontsize=14, framealpha=0.9)
                        
                        plt.suptitle(f'{sim}: {domain_name} - RMSF Comparison Across Chains', fontsize=14, fontweight='bold')
                        plt.tight_layout()
                        
                        for fmt in ['png', 'svg']:
                            safe_sim = sim.replace('/', '_')
                            output_file = self.between_chains_dir / f"{safe_sim}_{domain_name}_between_chains_stats.{fmt}"
                            plt.savefig(output_file, dpi=500, bbox_inches='tight')
                            print(f"Saved: {output_file}")
                        
                        plt.close()

    # ============================================================
    # PLOTTING - BETWEEN SIMULATIONS
    # ============================================================
    
    def plot_between_simulations(self):
        """Compare same domain and chain across different simulations"""
        print("\n" + "="*60)
        print("Generating Between-Simulations Comparison Plots")
        print("="*60)
        
        if len(self.per_residue_data) < 2:
            print("Need at least 2 simulations for between-simulations comparison")
            return
        
        # Group data by (chain, domain) across simulations
        domain_groups = {}
        for sim, sim_data in self.per_residue_data.items():
            for domain_key, data in sim_data.items():
                chain = data['chain']
                domain_name = data['domain']
                key = f"{chain}_{domain_name}"
                
                if key not in domain_groups:
                    domain_groups[key] = {}
                domain_groups[key][sim] = data
        
        for key, sim_data_dict in domain_groups.items():
            if len(sim_data_dict) > 1:
                chain, domain_name = key.split('_', 1)
                
                fig, ax = plt.subplots(figsize=(14, 6))
                colors = [series_style(i)[0] for i in range(len(sim_data_dict))]
                
                for idx, (sim, data) in enumerate(sim_data_dict.items()):
                    local_resid = data['local_resid']
                    rmsf_values = data['rmsf_Angstrom']
                    
                    ax.plot(local_resid, rmsf_values, 
                           label=sim, color=colors[idx], ls=series_style(idx)[1],
                           linewidth=1.5, alpha=0.7,
                           marker='o', markersize=3, markevery=max(1, len(local_resid)//50))
                
                ax.set_xlabel(f'Residue Number (Chain {chain}, {domain_name})', fontsize=16, fontweight='bold')
                ax.set_ylabel('RMSF (Å)', fontsize=16, fontweight='bold')
                ax.tick_params(axis='both', labelsize=16)
                ax.set_title(f'{domain_name} (Chain {chain}) - Comparison Across Simulations', fontsize=16, fontweight='bold')
                ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
                ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
                ax.legend(loc='best', fontsize=14, framealpha=0.9)
                ax.grid(False)#True, alpha=0.3, linestyle='--')
                #ax.xaxis.set_minor_locator(AutoMinorLocator())
                #ax.yaxis.set_minor_locator(AutoMinorLocator())
                
                plt.tight_layout()
                
                for fmt in ['png', 'svg']:
                    safe_key = key.replace('/', '_').replace(' ', '_')
                    output_file = self.between_simulations_dir / f"{safe_key}_between_simulations.{fmt}"
                    plt.savefig(output_file, dpi=500, bbox_inches='tight')
                    print(f"Saved: {output_file}")
                
                plt.close()
                
                # Also create subplot version with mean ± std across simulations
                if len(sim_data_dict) >= 2:
                    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))
                    
                    rmsf_matrix = []
                    ref_residues = list(sim_data_dict.values())[0]['local_resid']
                    
                    for sim, data in sim_data_dict.items():
                        rmsf_values = data['rmsf_Angstrom']
                        local_resid = data['local_resid']
                        
                        if len(local_resid) != len(ref_residues):
                            rmsf_values = np.interp(ref_residues, local_resid, rmsf_values)
                        
                        rmsf_matrix.append(rmsf_values)
                        ax1.plot(ref_residues, rmsf_values, label=sim, linewidth=1.5, alpha=0.7)
                    
                    rmsf_matrix = np.array(rmsf_matrix)
                    mean_rmsf = np.mean(rmsf_matrix, axis=0)
                    std_rmsf = np.std(rmsf_matrix, axis=0)
                    
                    ax2.plot(ref_residues, mean_rmsf, 'k-', linewidth=2, label='Mean')
                    ax2.fill_between(ref_residues, mean_rmsf - std_rmsf, mean_rmsf + std_rmsf, 
                                    alpha=0.3, color='gray', label='±1 Std Dev')
                    
                    for ax in [ax1, ax2]:
                        ax.set_xlabel(f'Residue Number (Chain {chain}, {domain_name})', fontsize=16, fontweight='bold')
                        ax.set_ylabel('RMSF (Å)', fontsize=16, fontweight='bold')
                        ax.tick_params(axis='both', labelsize=16)
                        ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
                        ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
                        ax.grid(False)#True, alpha=0.3, linestyle='--')
                        #ax.xaxis.set_minor_locator(AutoMinorLocator())
                        #ax.yaxis.set_minor_locator(AutoMinorLocator())
                    
                    ax1.set_title(f'Individual Simulations', fontsize=16, fontweight='bold')
                    ax1.legend(loc='best', fontsize=14, framealpha=0.9)
                    ax2.set_title(f'Mean ± Std Dev Across Simulations', fontsize=16, fontweight='bold')
                    ax2.legend(loc='best', fontsize=14, framealpha=0.9)
                    
                    plt.suptitle(f'{domain_name} (Chain {chain}) - RMSF Comparison Across Simulations', fontsize=16, fontweight='bold')
                    plt.tight_layout()
                    
                    for fmt in ['png', 'svg']:
                        safe_key = key.replace('/', '_').replace(' ', '_')
                        output_file = self.between_simulations_dir / f"{safe_key}_between_simulations_stats.{fmt}"
                        plt.savefig(output_file, dpi=500, bbox_inches='tight')
                        print(f"Saved: {output_file}")
                    
                    plt.close()

    # ============================================================
    # PLOTTING - OTHERS
    # ============================================================
    
    def plot_rmsf_per_domain(self):
        """Plot RMSF per residue for each domain (individual per simulation)"""
        print("\n" + "="*60)
        print("Generating Individual RMSF Plots (per simulation per domain)")
        print("="*60)
        
        if not self.per_residue_data:
            print("No results to plot!")
            return
        
        # Plot each simulation separately (all domains in one figure)
        for sim, sim_data in self.per_residue_data.items():
            n_domains = len(sim_data)
            if n_domains == 0:
                continue
            
            n_cols = min(2, n_domains)
            n_rows = (n_domains + n_cols - 1) // n_cols
            
            fig, axes = plt.subplots(n_rows, n_cols, figsize=(7*n_cols, 5*n_rows))
            if n_domains == 1:
                axes = [axes]
            else:
                axes = axes.flatten()
            
            for idx, (domain, data) in enumerate(sim_data.items()):
                local_resid = data['local_resid']
                rmsf_values = data['rmsf_Angstrom']
                chain = data['chain']
                domain_name = data['domain']
                
                axes[idx].plot(local_resid, rmsf_values, linewidth=2, color=OKABE_ITO[0])
                axes[idx].fill_between(local_resid, 0, rmsf_values, alpha=0.2, color=OKABE_ITO[0])
                axes[idx].set_xlabel(f'Residue Number (Chain {chain})', fontsize=16)
                axes[idx].xaxis.set_major_locator(plt.MaxNLocator(integer=True))
                axes[idx].yaxis.set_major_locator(plt.MaxNLocator(integer=True))
                axes[idx].set_ylabel('RMSF (Å)', fontsize=16)
                axes[idx].tick_params(axis='both', labelsize=16)
                axes[idx].set_title(f'{chain}_{domain_name}', fontsize=16, fontweight='bold')
                axes[idx].grid(False)#True, alpha=0.3, linestyle='--')
                #axes[idx].xaxis.set_minor_locator(AutoMinorLocator())
                #axes[idx].yaxis.set_minor_locator(AutoMinorLocator())
            
            for idx in range(len(sim_data), len(axes)):
                axes[idx].set_visible(False)
            
            plt.suptitle(f'RMSF Analysis - {sim}', fontsize=16, fontweight='bold')
            plt.tight_layout()
            
            for fmt in ['png', 'svg']:
                safe_sim = sim.replace('/', '_')
                output_file = self.others_dir / f'{safe_sim}_rmsf_all_domains.{fmt}'
                plt.savefig(output_file, dpi=500, bbox_inches='tight')
                print(f"Saved: {output_file}")
            
            plt.close()
        
        # Also plot each domain separately (all simulations together)
        all_domains = set()
        for sim_data in self.per_residue_data.values():
            all_domains.update(sim_data.keys())
        
        colors = [series_style(i)[0] for i in range(len(self.per_residue_data))]
        
        for domain in sorted(all_domains):
            fig, ax = plt.subplots(figsize=(14, 6))
            
            has_data = False
            for idx, (sim, sim_data) in enumerate(self.per_residue_data.items()):
                if domain in sim_data:
                    data = sim_data[domain]
                    local_resid = data['local_resid']
                    rmsf_values = data['rmsf_Angstrom']
                    
                    ax.plot(local_resid, rmsf_values, 
                           label=sim, color=colors[idx], ls=series_style(idx)[1], 
                           linewidth=1.5, alpha=0.7,
                           marker='o', markersize=3, markevery=max(1, len(local_resid)//50))
                    has_data = True
            
            if not has_data:
                continue
            
            sample_data = next(iter(self.per_residue_data.values()))[domain]
            chain = sample_data['chain']
            domain_name = sample_data['domain']
            
            ax.set_xlabel(f'Residue Number (Chain {chain}, {domain_name})', fontsize=16, fontweight='bold')
            ax.set_ylabel('RMSF (Å)', fontsize=16, fontweight='bold')
            ax.set_title(f'Per-Residue RMSF - {domain}', fontsize=16, fontweight='bold')
            ax.tick_params(axis='both', labelsize=16)
            ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
            ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
            ax.legend(loc='best', fontsize=14, framealpha=0.9)
            ax.grid(False)#True, alpha=0.3, linestyle='--')
            #ax.xaxis.set_minor_locator(AutoMinorLocator())
            #ax.yaxis.set_minor_locator(AutoMinorLocator())
            
            plt.tight_layout()
            
            for fmt in ['png', 'svg']:
                safe_domain = str(domain).replace('/', '_').replace(' ', '_')
                output_file = self.others_dir / f'rmsf_{safe_domain}.{fmt}'
                plt.savefig(output_file, dpi=500, bbox_inches='tight')
                print(f"Saved: {output_file}")
            
            plt.close()

    def print_summary_statistics(self):
        """Print summary statistics to console"""
        print("\n" + "="*60)
        print("RMSF SUMMARY STATISTICS (Angstroms)")
        print("="*60)
        
        if not self.per_residue_data:
            print("No results to display!")
            return
        
        for sim, sim_data in self.per_residue_data.items():
            print(f"\n{sim}:")
            for domain, data in sim_data.items():
                rmsf_vals = data['rmsf_Angstrom']
                print(f"  {domain}:")
                print(f"    Mean RMSF: {np.mean(rmsf_vals):.3f} ± {np.std(rmsf_vals):.3f} Å")
                print(f"    Median RMSF: {np.median(rmsf_vals):.3f} Å")
                print(f"    Range: [{np.min(rmsf_vals):.3f}, {np.max(rmsf_vals):.3f}] Å")
                
                max_idx = np.argmax(rmsf_vals)
                min_idx = np.argmin(rmsf_vals)
                print(f"    Most flexible: Residue {data['local_resid'][max_idx]} ({rmsf_vals[max_idx]:.3f} Å)")
                print(f"    Most rigid: Residue {data['local_resid'][min_idx]} ({rmsf_vals[min_idx]:.3f} Å)")

    # ============================================================
    # RUN
    # ============================================================

    def run(self):
        print("\n" + "="*60)
        print("MDAnalysis RMSF Analysis (Per-Residue Fluctuations)")
        print("="*60)
        
        self.analyze()
        self.save()
        
        self.plot_between_chains()
        self.plot_between_simulations()
        self.plot_rmsf_per_domain()
        
        self.print_summary_statistics()
        
        print("\n" + "="*60)
        print("Analysis Complete!")
        print(f"Results saved to: {self.output}")
        print(f"  TSV files: {self.tsv_dir}")
        print(f"  Figures:")
        print(f"    BETWEEN_CHAINS: {self.between_chains_dir}")
        print(f"    BETWEEN_SIMULATIONS: {self.between_simulations_dir}")
        print(f"    OTHERS: {self.others_dir}")
        print("="*60)


def main():
    parser = argparse.ArgumentParser(description='RMSF Analysis - Per-residue fluctuations with per-chain domain support')

    parser.add_argument("--tpr_files", nargs="+", required=True,
                        help='TPR topology files')
    parser.add_argument("--xtc_files", nargs="+", required=True,
                        help='XTC trajectory files')
    
    parser.add_argument("--input_len_chain", type=str,
                        help='Chain lengths: fix=A:1273,B:1273,C:1273 (kept for compatibility)')
    
    parser.add_argument("--residue_selection", type=str, required=True,
                        help='Per-chain domains: "A:RBD=319:541,NTD=13:303;B:FP=788:806,HR1=910:984"')
    
    parser.add_argument("--atom_selection", type=str, default=None,
                        help='Atom selection for RMSF (default: name CA for an all-atom model, '
                             'name BB for a Martini coarse-grained one)')
    
    parser.add_argument("--start_time_ps", type=float,
                        help='Start time in picoseconds')
    parser.add_argument("--backbone_name", default=None,
                        help="atom name of the backbone site, one per residue "
                        "(default: CA if the structure has it, else BB for a Martini "
                        "coarse-grained model)")
    parser.add_argument("--output", default="rmsf_results",
                        help='Output directory')

    args = parser.parse_args()

    RMSFAnalyzer(args).run()


if __name__ == "__main__":
    main()

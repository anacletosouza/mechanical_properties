#!/usr/bin/env python3

import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import align
from pathlib import Path
import argparse
import sys
import re
import os
import warnings
warnings.filterwarnings('ignore')

import os as _os
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _selection import protein_backbone_selection  # noqa: E402

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from sklearn.decomposition import PCA


class PCAAnalyzer:

    def __init__(self, args):
        self.args = args
        self.results = {}
        self.pca_results = {}
        
        self.validate_inputs()
        
        self.tpr_files = [str(Path(f).resolve()) for f in args.tpr_files]
        self.xtc_files = [str(Path(f).resolve()) for f in args.xtc_files]
        
        # Temperature for free energy calculation (Kelvin)
        self.temperature = args.temperature
        self.kb = 0.0019872041  # Boltzmann constant in kcal/(mol·K)
        self.rt = self.kb * self.temperature
        
        # Number of bins for 2D histogram
        self.bins = args.bins
        
        # Parse chain lengths
        self.chain_lengths = self.parse_chain_lengths(getattr(args, "input_len_chain", None))
        
        # Parse residue selection (per-chain domains)
        self.residue_selections = self.parse_residue_selection(args.residue_selection)
        
        self.setup_output_dirs()
    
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
        self.global_dir = self.figures_dir / "GLOBAL"
        self.per_chain_dir = self.figures_dir / "PER_CHAIN"
        self.per_simulation_dir = self.figures_dir / "PER_SIMULATION"
        self.per_domain_dir = self.figures_dir / "PER_DOMAIN"
        
        self.global_dir.mkdir(parents=True, exist_ok=True)
        self.per_chain_dir.mkdir(parents=True, exist_ok=True)
        self.per_simulation_dir.mkdir(parents=True, exist_ok=True)
        self.per_domain_dir.mkdir(parents=True, exist_ok=True)
        
        print(f"Output directory: {self.output}")
        print(f"  TSV files: {self.tsv_dir}")
        print(f"  Figures:")
        print(f"    GLOBAL: {self.global_dir}")
        print(f"    PER_CHAIN: {self.per_chain_dir}")
        print(f"    PER_SIMULATION: {self.per_simulation_dir}")
        print(f"    PER_DOMAIN: {self.per_domain_dir}")
    
    def parse_chain_lengths(self, s):
        if not s:
            return None
        
        if s.startswith("fix="):
            s = s[4:]
        
        matches = re.findall(r'([A-Za-z0-9_]+):(\d+)', s)
        chain_lengths = {k: int(v) for k, v in matches}
        
        print(f"Chain lengths: {chain_lengths}")
        return chain_lengths
    
    def parse_residue_selection(self, s):
        if not s:
            return {}
        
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
        
        print(f"Residue selections (per chain): {result}")
        return result
    
    def build_chain_offsets(self, chain_lengths):
        offsets = {}
        current = 0
        
        for chain, length in chain_lengths.items():
            offsets[chain] = current
            current += length
        
        print(f"Chain offsets: {offsets}")
        return offsets
    
    def get_domain_info(self):
        """Return dictionary with domain info using local numbering"""
        if not self.residue_selections:
            return {}
        
        domain_info = {}
        
        for chain, domains in self.residue_selections.items():
            for domain, res_range in domains.items():
                local_start, local_end = map(int, res_range.split(":"))
                
                key = f"{chain}_{domain}"
                domain_info[key] = {
                    'chain': chain,
                    'domain': domain,
                    'local_start': local_start,
                    'local_end': local_end
                }
        
        return domain_info
    
    def extract_coordinates_by_indices(self, u, residue_indices, start_time=0):
        """Extract coordinates for specific residue indices across trajectory"""
        # Get all protein CA atoms
        protein_ca = u.select_atoms(protein_backbone_selection(u, getattr(self.args, "backbone_name", None)))
        
        # Get sequential residue IDs (1-based)
        seq_ids = np.arange(1, len(protein_ca.residues) + 1)
        
        # Find indices of residues we want
        idx = np.where(np.isin(seq_ids, residue_indices))[0]
        
        if len(idx) == 0:
            return np.array([]), np.array([])
        
        selected_atoms = protein_ca[idx]
        
        coordinates_list = []
        times = []
        
        for ts in u.trajectory:
            if ts.time < start_time:
                continue
            
            coords = selected_atoms.positions.copy()
            coordinates_list.append(coords.flatten())
            times.append(ts.time)
        
        if len(coordinates_list) < 2:
            return np.array([]), np.array([])
        
        coordinates = np.array(coordinates_list)
        times = np.array(times)
        
        return coordinates, times
    
    def perform_pca(self, coordinates):
        """Perform PCA on coordinate data"""
        # Center the data
        mean_coords = np.mean(coordinates, axis=0)
        centered_coords = coordinates - mean_coords
        
        # Perform PCA
        pca = PCA()
        pca.fit(centered_coords)
        
        # Get scores (projected coordinates)
        scores = pca.transform(centered_coords)
        
        # Calculate explained variance
        explained_variance = pca.explained_variance_ratio_
        eigenvalues = pca.explained_variance_
        cumulative_variance = np.cumsum(explained_variance)
        
        return pca, scores, explained_variance, eigenvalues, cumulative_variance, mean_coords
    
    def calculate_free_energy(self, scores, nbins=50):
        """Calculate free energy landscape from PC scores"""
        pc1 = scores[:, 0]
        pc2 = scores[:, 1]
        
        hist, xedges, yedges = np.histogram2d(pc1, pc2, bins=nbins, density=True)
        free_energy = -np.log(hist + 1e-10)
        free_energy -= np.nanmin(free_energy)
        
        # Convert to kcal/mol using RT
        RT = 0.0019872041 * self.temperature
        free_energy_kcal = free_energy * RT
        
        return free_energy_kcal.T, xedges, yedges
    
    def map_free_energy_to_points(self, pc1, pc2, free_energy, xedges, yedges):
        """Map free energy values back to individual points"""
        x_indices = np.digitize(pc1, xedges) - 1
        y_indices = np.digitize(pc2, yedges) - 1
        
        x_indices = np.clip(x_indices, 0, free_energy.shape[0] - 1)
        y_indices = np.clip(y_indices, 0, free_energy.shape[1] - 1)
        
        point_free_energy = free_energy[x_indices, y_indices]
        
        return point_free_energy
    
    def plot_pca_graphs(self, scores, explained_variance, eigenvalues, output_dir, title_prefix=""):
        """Plot PCA projections with free energy and cumulative variance"""
        os.makedirs(output_dir, exist_ok=True)
        plt.rcParams['font.size'] = 14
        plt.rcParams['axes.labelsize'] = 14
        plt.rcParams['xtick.labelsize'] = 12
        plt.rcParams['ytick.labelsize'] = 12
        
        cmap = LinearSegmentedColormap.from_list("blue_white_red", ["blue", "lightblue", "white", "lightcoral", "red"])
        
        fig, axs = plt.subplots(2, 2, figsize=(12, 10))
        
        # Calculate free energy
        free_energy, xedges, yedges = self.calculate_free_energy(scores, nbins=self.bins)
        pc1 = scores[:, 0]
        pc2 = scores[:, 1]
        pc3 = scores[:, 2]
        point_free_energy = self.map_free_energy_to_points(pc1, pc2, free_energy, xedges, yedges)
        
        # PC1 vs PC2
        scatter = axs[0, 0].scatter(pc1, pc2, c=point_free_energy, cmap=cmap, s=50, edgecolors='black', alpha=0.7)
        axs[0, 0].set_xlabel(f'PC1 ({explained_variance[0] * 100:.2f}%)')
        axs[0, 0].set_ylabel(f'PC2 ({explained_variance[1] * 100:.2f}%)')
        axs[0, 0].set_title(f'{title_prefix}PC1 vs PC2 (Free Energy)' if title_prefix else 'PC1 vs PC2 (Free Energy)')
        fig.colorbar(scatter, ax=axs[0, 0], label='Free Energy (kcal/mol)')
        
        # PC1 vs PC3
        scatter = axs[0, 1].scatter(pc1, pc3, c=point_free_energy, cmap=cmap, s=50, edgecolors='black', alpha=0.7)
        axs[0, 1].set_xlabel(f'PC1 ({explained_variance[0] * 100:.2f}%)')
        axs[0, 1].set_ylabel(f'PC3 ({explained_variance[2] * 100:.2f}%)')
        axs[0, 1].set_title(f'{title_prefix}PC1 vs PC3 (Free Energy)' if title_prefix else 'PC1 vs PC3 (Free Energy)')
        fig.colorbar(scatter, ax=axs[0, 1], label='Free Energy (kcal/mol)')
        
        # PC2 vs PC3
        scatter = axs[1, 0].scatter(pc2, pc3, c=point_free_energy, cmap=cmap, s=50, edgecolors='black', alpha=0.7)
        axs[1, 0].set_xlabel(f'PC2 ({explained_variance[1] * 100:.2f}%)')
        axs[1, 0].set_ylabel(f'PC3 ({explained_variance[2] * 100:.2f}%)')
        axs[1, 0].set_title(f'{title_prefix}PC2 vs PC3 (Free Energy)' if title_prefix else 'PC2 vs PC3 (Free Energy)')
        fig.colorbar(scatter, ax=axs[1, 0], label='Free Energy (kcal/mol)')
        
        # Cumulative variance
        n_components = min(20, len(explained_variance))
        cumulative_variance = np.cumsum(explained_variance[:n_components]) * 100
        
        xticks = [1, 2, 5, 10, 20]
        xtick_labels = ['1', '2', '5', '10', '20']
        
        axs[1, 1].plot(range(1, n_components + 1), cumulative_variance, 'o-', color='black', linewidth=2)
        axs[1, 1].set_xlabel('Number of Principal Components')
        axs[1, 1].set_ylabel('Cumulative Explained Variance (%)')
        axs[1, 1].set_title('Cumulative Explained Variance')
        axs[1, 1].set_xticks(xticks)
        axs[1, 1].set_xticklabels(xtick_labels)
        axs[1, 1].grid(True, linestyle='--', alpha=0.7)
        
        plt.tight_layout()
        
        # Save figure
        safe_title = title_prefix.replace(' ', '_').replace(':', '').replace('(', '').replace(')', '') if title_prefix else "PCA_projection"
        for fmt in ['png', 'svg']:
            output_file = os.path.join(output_dir, f'{safe_title}_PCA_projection_FEL.{fmt}')
            plt.savefig(output_file, format=fmt, transparent=True, dpi=500)
            print(f"  Saved: {output_file}")
        
        plt.close()
        
        return free_energy, pc1, pc2, pc3, point_free_energy
    
    def plot_fel_vs_time(self, times, free_energy_points, output_dir, title_prefix=""):
        """Plot free energy landscape vs time"""
        plt.figure(figsize=(12, 6))
        
        # Convert time to ns for better readability
        times_ns = times / 1000
        
        plt.plot(times_ns, free_energy_points, 'b-', linewidth=2)
        plt.xlabel('Time (ns)', fontsize=14)
        plt.ylabel('Free Energy (kcal/mol)', fontsize=14)
        plt.title(f'{title_prefix}Free Energy Landscape vs Time' if title_prefix else 'Free Energy Landscape vs Time', fontsize=16)
        plt.xticks(fontsize=12)
        plt.yticks(fontsize=12)
        plt.grid(True, linestyle='--', alpha=0.7)
        plt.tight_layout()
        
        safe_title = title_prefix.replace(' ', '_').replace(':', '').replace('(', '').replace(')', '') if title_prefix else "FEL"
        for fmt in ['png', 'svg']:
            output_file = os.path.join(output_dir, f'{safe_title}_FEL_vs_time.{fmt}')
            plt.savefig(output_file, format=fmt, transparent=True, dpi=500)
            print(f"  Saved: {output_file}")
        
        plt.close()
    
    def plot_fel_histogram(self, free_energy_points, output_dir, title_prefix=""):
        """Plot histogram of free energy values"""
        plt.figure(figsize=(12, 6))
        plt.hist(free_energy_points, bins=50, color='blue', edgecolor='black', alpha=0.7)
        plt.xlabel('Free Energy (kcal/mol)', fontsize=14)
        plt.ylabel('Frequency', fontsize=14)
        plt.title(f'{title_prefix}Free Energy Landscape Histogram' if title_prefix else 'Free Energy Landscape Histogram', fontsize=16)
        plt.xticks(fontsize=12)
        plt.yticks(fontsize=12)
        plt.grid(True, linestyle='--', alpha=0.7)
        plt.tight_layout()
        
        safe_title = title_prefix.replace(' ', '_').replace(':', '').replace('(', '').replace(')', '') if title_prefix else "FEL"
        for fmt in ['png', 'svg']:
            output_file = os.path.join(output_dir, f'{safe_title}_FEL_histogram.{fmt}')
            plt.savefig(output_file, format=fmt, transparent=True, dpi=500)
            print(f"  Saved: {output_file}")
        
        plt.close()
    
    def analyze_global(self):
        """Global PCA analysis across all chains and simulations combined"""
        print("\n" + "="*60)
        print("GLOBAL PCA ANALYSIS (All chains, all simulations)")
        print("="*60)
        
        all_coordinates = []
        all_times = []
        
        # Build sequential residue indices for all chains combined
        total_residues = sum(self.chain_lengths.values()) if self.chain_lengths else 0
        all_residue_indices = np.arange(1, total_residues + 1)
        
        print(f"Total residues across all chains: {total_residues}")
        
        for sim_idx, (tpr, xtc) in enumerate(zip(self.tpr_files, self.xtc_files)):
            sim_name = f"sim{sim_idx+1}"
            print(f"\nProcessing {sim_name} for global analysis...")
            
            u = mda.Universe(tpr, xtc, guess_bonds=False)
            
            # Align trajectory
            print("  Aligning trajectory to protein CA...")
            align.AlignTraj(u, u, select=protein_backbone_selection(
                u, getattr(self.args, "backbone_name", None)), in_memory=True).run()
            
            # Extract coordinates for all residues using sequential indices
            coordinates, times = self.extract_coordinates_by_indices(u, all_residue_indices, self.args.start_time_ps)
            
            if len(coordinates) > 0:
                all_coordinates.append(coordinates)
                all_times.append(times)
                print(f"  Extracted {len(times)} frames")
        
        if not all_coordinates:
            print("No data available for global PCA")
            return
        
        # Combine all coordinates
        combined_coords = np.vstack(all_coordinates)
        combined_times = np.concatenate(all_times)
        
        print(f"\nGlobal analysis: {combined_coords.shape[0]} frames total")
        print(f"  Coordinate dimensions: {combined_coords.shape[1]} (atoms × 3)")
        
        # Perform PCA
        pca, scores, explained_var, eigenvalues, cumulative_var, mean_coords = self.perform_pca(combined_coords)
        
        # Print variance explained
        print(f"\nGlobal PCA - Explained variance:")
        for i, var in enumerate(explained_var[:10], 1):
            print(f"  PC{i}: {var*100:.2f}%")
        print(f"  Cumulative (PC1-PC3): {cumulative_var[2]*100:.2f}%")
        
        # Plot PCA graphs
        free_energy_grid, pc1, pc2, pc3, point_free_energy = self.plot_pca_graphs(
            scores, explained_var, eigenvalues, self.global_dir, title_prefix="Global_"
        )
        
        # Plot FEL vs time
        self.plot_fel_vs_time(combined_times, point_free_energy, self.global_dir, title_prefix="Global_")
        
        # Plot FEL histogram
        self.plot_fel_histogram(point_free_energy, self.global_dir, title_prefix="Global_")
        
        # Store results
        self.pca_results['global'] = {
            'scores': scores,
            'explained_variance': explained_var,
            'eigenvalues': eigenvalues,
            'cumulative_variance': cumulative_var,
            'times': combined_times,
            'pc1': pc1,
            'pc2': pc2,
            'pc3': pc3,
            'free_energy_points': point_free_energy,
            'free_energy_grid': free_energy_grid,
            'n_frames': len(scores)
        }
        
        # Save TSV files
        self.save_pca_results('global', scores, explained_var, eigenvalues, combined_times, 
                              pc1, pc2, pc3, point_free_energy)
    
    def analyze_per_simulation(self):
        """PCA analysis per simulation (combining all chains)"""
        print("\n" + "="*60)
        print("PER-SIMULATION PCA ANALYSIS")
        print("="*60)
        
        # Build sequential residue indices for all chains combined
        total_residues = sum(self.chain_lengths.values()) if self.chain_lengths else 0
        all_residue_indices = np.arange(1, total_residues + 1)
        
        for sim_idx, (tpr, xtc) in enumerate(zip(self.tpr_files, self.xtc_files)):
            sim_name = f"sim{sim_idx+1}"
            print(f"\nProcessing {sim_name}...")
            
            u = mda.Universe(tpr, xtc, guess_bonds=False)
            
            # Align trajectory
            print("  Aligning trajectory to protein CA...")
            align.AlignTraj(u, u, select=protein_backbone_selection(
                u, getattr(self.args, "backbone_name", None)), in_memory=True).run()
            
            # Extract coordinates
            coordinates, times = self.extract_coordinates_by_indices(u, all_residue_indices, self.args.start_time_ps)
            
            if len(coordinates) < 2:
                print(f"  Insufficient frames for {sim_name}")
                continue
            
            print(f"  Frames: {len(times)}, Coordinate dimensions: {coordinates.shape[1]}")
            
            # Perform PCA
            pca, scores, explained_var, eigenvalues, cumulative_var, mean_coords = self.perform_pca(coordinates)
            
            print(f"  Explained variance: PC1={explained_var[0]*100:.2f}%, PC2={explained_var[1]*100:.2f}%, PC3={explained_var[2]*100:.2f}%")
            
            # Create simulation-specific directory
            sim_dir = self.per_simulation_dir / sim_name
            sim_dir.mkdir(parents=True, exist_ok=True)
            
            # Plot PCA graphs
            free_energy_grid, pc1, pc2, pc3, point_free_energy = self.plot_pca_graphs(
                scores, explained_var, eigenvalues, sim_dir, title_prefix=f"{sim_name}_"
            )
            
            # Plot FEL vs time
            self.plot_fel_vs_time(times, point_free_energy, sim_dir, title_prefix=f"{sim_name}_")
            
            # Plot FEL histogram
            self.plot_fel_histogram(point_free_energy, sim_dir, title_prefix=f"{sim_name}_")
            
            # Store results
            self.pca_results[f'sim_{sim_name}'] = {
                'scores': scores,
                'explained_variance': explained_var,
                'eigenvalues': eigenvalues,
                'cumulative_variance': cumulative_var,
                'times': times,
                'pc1': pc1,
                'pc2': pc2,
                'pc3': pc3,
                'free_energy_points': point_free_energy,
                'free_energy_grid': free_energy_grid,
                'n_frames': len(scores)
            }
            
            # Save TSV
            self.save_pca_results(f'sim_{sim_name}', scores, explained_var, eigenvalues, times, 
                                  pc1, pc2, pc3, point_free_energy)
    
    def analyze_per_chain(self):
        """PCA analysis per chain using sequential residue offsets"""
        print("\n" + "="*60)
        print("PER-CHAIN PCA ANALYSIS")
        print("="*60)
        
        if not self.chain_lengths:
            print("Chain lengths not provided, cannot perform per-chain analysis")
            return
        
        chain_offsets = self.build_chain_offsets(self.chain_lengths)
        
        for chain, offset in chain_offsets.items():
            print(f"\nProcessing Chain {chain}...")
            
            # Get residue indices for this chain using sequential numbering
            chain_length = self.chain_lengths[chain]
            residue_start = offset + 1
            residue_end = offset + chain_length
            chain_residue_indices = np.arange(residue_start, residue_end + 1)
            
            print(f"  Chain {chain} residues: {residue_start} to {residue_end} ({len(chain_residue_indices)} residues)")
            
            all_coordinates = []
            all_times = []
            
            for sim_idx, (tpr, xtc) in enumerate(zip(self.tpr_files, self.xtc_files)):
                sim_name = f"sim{sim_idx+1}"
                print(f"  Loading {sim_name}...")
                
                u = mda.Universe(tpr, xtc, guess_bonds=False)
                
                # Align trajectory
                print(f"    Aligning trajectory...")
                align.AlignTraj(u, u, select=protein_backbone_selection(
                u, getattr(self.args, "backbone_name", None)), in_memory=True).run()
                
                # Extract coordinates for this chain using sequential indices
                coordinates, times = self.extract_coordinates_by_indices(u, chain_residue_indices, self.args.start_time_ps)
                
                if len(coordinates) > 0:
                    all_coordinates.append(coordinates)
                    all_times.append(times)
                    print(f"    Extracted {len(times)} frames")
                else:
                    print(f"    No residues found for chain {chain}")
            
            if not all_coordinates:
                print(f"  No data available for Chain {chain}")
                continue
            
            combined_coords = np.vstack(all_coordinates)
            combined_times = np.concatenate(all_times)
            
            print(f"  Total frames: {len(combined_coords)}")
            print(f"  Coordinate dimensions: {combined_coords.shape[1]}")
            
            # Perform PCA
            pca, scores, explained_var, eigenvalues, cumulative_var, mean_coords = self.perform_pca(combined_coords)
            
            print(f"  Explained variance: PC1={explained_var[0]*100:.2f}%, PC2={explained_var[1]*100:.2f}%, PC3={explained_var[2]*100:.2f}%")
            
            # Create chain-specific directory
            chain_dir = self.per_chain_dir / f"Chain_{chain}"
            chain_dir.mkdir(parents=True, exist_ok=True)
            
            # Plot PCA graphs
            free_energy_grid, pc1, pc2, pc3, point_free_energy = self.plot_pca_graphs(
                scores, explained_var, eigenvalues, chain_dir, title_prefix=f"Chain_{chain}_"
            )
            
            # Plot FEL vs time
            self.plot_fel_vs_time(combined_times, point_free_energy, chain_dir, title_prefix=f"Chain_{chain}_")
            
            # Plot FEL histogram
            self.plot_fel_histogram(point_free_energy, chain_dir, title_prefix=f"Chain_{chain}_")
            
            # Store results
            self.pca_results[f'chain_{chain}'] = {
                'scores': scores,
                'explained_variance': explained_var,
                'eigenvalues': eigenvalues,
                'cumulative_variance': cumulative_var,
                'times': combined_times,
                'pc1': pc1,
                'pc2': pc2,
                'pc3': pc3,
                'free_energy_points': point_free_energy,
                'free_energy_grid': free_energy_grid,
                'n_frames': len(scores)
            }
            
            # Save TSV
            self.save_pca_results(f'chain_{chain}', scores, explained_var, eigenvalues, combined_times,
                                  pc1, pc2, pc3, point_free_energy)
    
    def analyze_per_domain(self):
        """PCA analysis per domain using sequential residue offsets"""
        print("\n" + "="*60)
        print("PER-DOMAIN PCA ANALYSIS")
        print("="*60)
        
        if not self.residue_selections or not self.chain_lengths:
            print("Residue selections or chain lengths not provided")
            return
        
        domain_info = self.get_domain_info()
        chain_offsets = self.build_chain_offsets(self.chain_lengths)
        
        for domain_key, info in domain_info.items():
            chain = info['chain']
            domain = info['domain']
            local_start = info['local_start']
            local_end = info['local_end']
            
            print(f"\nProcessing {domain_key}...")
            
            # Calculate global residue indices using offset
            offset = chain_offsets.get(chain, 0)
            global_start = offset + local_start
            global_end = offset + local_end
            domain_residue_indices = np.arange(global_start, global_end + 1)
            
            print(f"  Chain {chain}, Domain {domain}: local {local_start}-{local_end} -> global {global_start}-{global_end}")
            print(f"  Number of residues: {len(domain_residue_indices)}")
            
            all_coordinates = []
            all_times = []
            
            for sim_idx, (tpr, xtc) in enumerate(zip(self.tpr_files, self.xtc_files)):
                sim_name = f"sim{sim_idx+1}"
                print(f"  Loading {sim_name}...")
                
                u = mda.Universe(tpr, xtc, guess_bonds=False)
                
                # Align trajectory
                print(f"    Aligning trajectory...")
                align.AlignTraj(u, u, select=protein_backbone_selection(
                u, getattr(self.args, "backbone_name", None)), in_memory=True).run()
                
                # Extract coordinates for this domain using sequential indices
                coordinates, times = self.extract_coordinates_by_indices(u, domain_residue_indices, self.args.start_time_ps)
                
                if len(coordinates) > 0:
                    all_coordinates.append(coordinates)
                    all_times.append(times)
                    print(f"    Extracted {len(times)} frames")
                else:
                    print(f"    No residues found for domain {domain_key}")
            
            if not all_coordinates:
                print(f"  No data available for {domain_key}")
                continue
            
            combined_coords = np.vstack(all_coordinates)
            combined_times = np.concatenate(all_times)
            
            print(f"  Total frames: {len(combined_coords)}")
            print(f"  Coordinate dimensions: {combined_coords.shape[1]}")
            
            # Perform PCA
            pca, scores, explained_var, eigenvalues, cumulative_var, mean_coords = self.perform_pca(combined_coords)
            
            print(f"  Explained variance: PC1={explained_var[0]*100:.2f}%, PC2={explained_var[1]*100:.2f}%, PC3={explained_var[2]*100:.2f}%")
            
            # Create domain-specific directory
            domain_dir = self.per_domain_dir / domain_key
            domain_dir.mkdir(parents=True, exist_ok=True)
            
            # Plot PCA graphs
            free_energy_grid, pc1, pc2, pc3, point_free_energy = self.plot_pca_graphs(
                scores, explained_var, eigenvalues, domain_dir, title_prefix=f"{domain_key}_"
            )
            
            # Plot FEL vs time
            self.plot_fel_vs_time(combined_times, point_free_energy, domain_dir, title_prefix=f"{domain_key}_")
            
            # Plot FEL histogram
            self.plot_fel_histogram(point_free_energy, domain_dir, title_prefix=f"{domain_key}_")
            
            # Store results
            self.pca_results[f'domain_{domain_key}'] = {
                'scores': scores,
                'explained_variance': explained_var,
                'eigenvalues': eigenvalues,
                'cumulative_variance': cumulative_var,
                'times': combined_times,
                'pc1': pc1,
                'pc2': pc2,
                'pc3': pc3,
                'free_energy_points': point_free_energy,
                'free_energy_grid': free_energy_grid,
                'n_frames': len(scores)
            }
            
            # Save TSV
            self.save_pca_results(f'domain_{domain_key}', scores, explained_var, eigenvalues, combined_times,
                                  pc1, pc2, pc3, point_free_energy)
    
    def save_pca_results(self, prefix, scores, explained_var, eigenvalues, times, pc1, pc2, pc3, free_energy_points):
        """Save PCA scores and related data to TSV files"""
        
        # Save scores over time
        n_frames = len(times)
        df_scores = pd.DataFrame({
            'Time_ps': times[:n_frames],
            'PC1': pc1[:n_frames],
            'PC2': pc2[:n_frames],
            'PC3': pc3[:n_frames],
            'Free_Energy_kcal_mol': free_energy_points[:n_frames]
        })
        
        # Add more PCs if available
        for i in range(3, min(10, scores.shape[1])):
            df_scores[f'PC{i+1}'] = scores[:n_frames, i]
        
        scores_file = self.tsv_dir / f"{prefix}_pca_scores.tsv"
        df_scores.to_csv(scores_file, sep="\t", index=False, float_format='%.6f')
        print(f"Saved: {scores_file}")
        
        # Save explained variance
        df_var = pd.DataFrame({
            'PC': [f'PC{i+1}' for i in range(len(explained_var))],
            'Explained_Variance_Ratio': explained_var,
            'Explained_Variance_Percent': explained_var * 100,
            'Cumulative_Variance_Percent': np.cumsum(explained_var) * 100,
            'Eigenvalues': eigenvalues
        })
        
        var_file = self.tsv_dir / f"{prefix}_explained_variance.tsv"
        df_var.to_csv(var_file, sep="\t", index=False, float_format='%.6f')
        print(f"Saved: {var_file}")
    
    def run(self):
        print("\n" + "="*60)
        print("MDAnalysis PCA Analysis with Free Energy Landscape")
        print("="*60)
        print(f"Temperature: {self.temperature} K")
        print(f"RT: {self.rt:.4f} kcal/mol")
        print(f"Bins for 2D histogram: {self.bins}")
        print(f"Start time: {self.args.start_time_ps} ps")
        print("="*60)
        
        self.analyze_global()
        self.analyze_per_simulation()
        self.analyze_per_chain()
        self.analyze_per_domain()
        
        print("\n" + "="*60)
        print("Analysis Complete!")
        print(f"Results saved to: {self.output}")
        print(f"  TSV files: {self.tsv_dir}")
        print(f"  Figures:")
        print(f"    GLOBAL: {self.global_dir}")
        print(f"    PER_CHAIN: {self.per_chain_dir}")
        print(f"    PER_SIMULATION: {self.per_simulation_dir}")
        print(f"    PER_DOMAIN: {self.per_domain_dir}")
        print("="*60)


def main():
    parser = argparse.ArgumentParser(description='PCA Analysis - Free Energy Landscape from MD trajectories')
    
    parser.add_argument("--tpr_files", nargs="+", required=True,
                        help='TPR topology files')
    parser.add_argument("--xtc_files", nargs="+", required=True,
                        help='XTC trajectory files')
    
    parser.add_argument("--input_len_chain", type=str, required=True,
                        help='Chain lengths: fix=A:1273,B:1273,C:1273')
    
    parser.add_argument("--residue_selection", type=str, required=True,
                        help='Per-chain domains: "A:RBD=319:541,NTD=13:303;B:FP=788:806,HR1=910:984"')
    
    parser.add_argument("--start_time_ps", type=float, required=True,
                        help='Start time in picoseconds')
    
    parser.add_argument("--temperature", type=float, default=310,
                        help='Temperature in Kelvin for free energy calculation (default: 310)')
    
    parser.add_argument("--bins", type=int, default=50,
                        help='Number of bins for 2D histogram (default: 50)')
    
    parser.add_argument("--backbone_name", default=None,
    
                        help="atom name of the backbone site, one per residue "
    
                        "(default: CA if the structure has it, else BB for a Martini "
    
                        "coarse-grained model)")
    
    parser.add_argument("--output", default="pca_results",
                        help='Output directory')
    
    args = parser.parse_args()
    
    PCAAnalyzer(args).run()


if __name__ == "__main__":
    main()

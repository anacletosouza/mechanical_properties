#!/usr/bin/env python3

"""
python3 /home/anacleto/projects/github/mechanical_properties/mechanical_properties/scripts/rmsd_analysis.py    --tpr_files ../wt_rep1_analysis/glycoprotein.tpr ../wt_rep2_analysis/glycoprotein.tpr ../wt_rep3_analysis/glycoprotein.tpr   --xtc_files ../wt_rep1_analysis/md_center_fit.xtc ../wt_rep2_analysis/md_center_fit.xtc ../wt_rep3_analysis/md_center_fit.xtc --input_len_chain "fix=A:1273,B:1273,C:1273" --residue_selection "A:RBD=319:541,NTD=13:303,FP=788:806,HR1=910:984,HR2=1131:1162;B:RBD=319:541,NTD=13:303,FP=788:806,HR1=910:984,HR2=1131:1162;C:RBD=319:541,NTD=13:303,FP=788:806,HR1=910:984,HR2=1131:1162"  --start_time_ps 400000 --output rmsd_convergence_analysis_wt_from400ns
"""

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

# Distributions are drawn as frames per bin of this width (not normalised).
RMSD_BIN_A = 0.1
from matplotlib.ticker import AutoMinorLocator
from scipy import stats


class RMSDAnalyzer:

    def __init__(self, args):
        self.args = args
        self.results = {}

        self.validate_inputs()

        self.tpr_files = [str(Path(f).resolve()) for f in args.tpr_files]
        self.xtc_files = [str(Path(f).resolve()) for f in args.xtc_files]

        self.setup_output_dirs()

        # Parse chain lengths
        self.chain_lengths = self.parse_chain_lengths(getattr(args, "input_len_chain", None))
        
        # Parse atom selections
        self.atom_selections = self.parse_atom_selections(args.chains)
        
        # Parse residue selection (updated for per-chain domains)
        self.residue_selections = self.parse_residue_selection(args.residue_selection)

    def validate_inputs(self):
        if len(self.args.tpr_files) != len(self.args.xtc_files):
            sys.exit("Error: number of TPR and XTC files must match")

    def setup_output_dirs(self):
        self.output = Path(self.args.output).resolve()
        self.tsv_dir = self.output / "TSV"
        self.figures_dir = self.output / "FIGURES"
        self.tsv_dir.mkdir(parents=True, exist_ok=True)
        self.figures_dir.mkdir(parents=True, exist_ok=True)
        print(f"Output directory: {self.output}")
        print(f"  TSV files: {self.tsv_dir}")
        print(f"  Figures: {self.figures_dir}")

    # ============================================================
    # Parse chain lengths (fix=A:1273,B:1273,C:1273)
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
            return {}

        if s.startswith("fix="):
            s = s[4:]

        matches = re.findall(r'([A-Za-z0-9_]+)="([^"]+)"', s)
        return {k: v for k, v in matches}

    def build_base_selection(self, u):
        # CA for an all-atom model, BB for a Martini coarse-grained one
        return backbone_selection(u, getattr(self.args, "backbone_name", None))

    # ============================================================
    # Build chain offsets based on lengths
    # ============================================================
    def build_chain_offsets(self, chain_lengths):
        offsets = {}
        current = 0

        for chain, length in chain_lengths.items():
            offsets[chain] = current
            current += length

        print(f"Chain offsets: {offsets}")
        return offsets

    def analyze(self):

        for i, (tpr, xtc) in enumerate(zip(self.tpr_files, self.xtc_files)):

            name = f"sim{i+1}"
            print(f"\n{'='*60}")
            print(f"=== {name} ===")
            print(f"{'='*60}")

            u = mda.Universe(tpr, xtc, guess_bonds=False)
            print(f"  Loaded: {len(u.trajectory)} frames, {len(u.atoms)} atoms")

            # ============================================================
            # Align trajectory to remove global motion
            # ============================================================
            print("  Aligning trajectory to protein CA...")
            align.AlignTraj(u, u, select=protein_backbone_selection(u, getattr(self.args, "backbone_name", None)),
                            in_memory=True).run()
            print("  Alignment complete")
            
            # ============================================================
            # Get sequential indices for protein CA atoms
            # ============================================================
            protein_ca = u.select_atoms(protein_backbone_selection(u, getattr(self.args, "backbone_name", None)))
            n_residues_total = len(protein_ca.residues)
            seq_ids = np.arange(1, n_residues_total + 1)
            
            print(f"  Protein CA atoms: {len(protein_ca)}")
            print(f"  Sequential residue IDs: {seq_ids[0]} to {seq_ids[-1]}")
            
            base_sel = self.build_base_selection(u)
            print(f"  Base selection: {base_sel}")

            region_selections = {}
            region_atoms_dict = {}

            # ============================================================
            # Build region selections using sequential indices
            # ============================================================
            if self.chain_lengths and self.residue_selections:
                
                offsets = self.build_chain_offsets(self.chain_lengths)

                for chain, domains in self.residue_selections.items():

                    if chain not in offsets:
                        print(f"  ⚠️ Chain '{chain}' not in chain_lengths → skipping")
                        continue

                    offset = offsets[chain]

                    for domain, res_range in domains.items():
                        local_start, local_end = map(int, res_range.split(":"))
                        
                        # Calculate sequential range
                        seq_start = local_start + offset
                        seq_end = local_end + offset
                        
                        # Find indices in protein_ca that fall within this range
                        idx = np.where((seq_ids >= seq_start) & (seq_ids <= seq_end))[0]
                        
                        if len(idx) > 0:
                            key = f"{chain}_{domain}"
                            # Store the atom group directly
                            region_atoms_dict[key] = protein_ca[idx]
                            print(f"  {key}: {len(region_atoms_dict[key])} atoms (sequential {seq_start}-{seq_end})")
                        else:
                            print(f"  ⚠️ Empty: {chain}_{domain} (sequential {seq_start}-{seq_end})")
            else:
                print("  No chain lengths provided, using original selection logic")
                for region, res_range in self.residue_selections.items():
                    sel = f"({base_sel}) and (resid {res_range})"
                    n_atoms = len(u.select_atoms(sel))
                    if n_atoms > 0:
                        region_selections[region] = sel
                        print(f"  Region '{region}': {n_atoms} atoms")

            if region_atoms_dict:
                total_atoms = sum(len(atoms) for atoms in region_atoms_dict.values())
                print(f"  Global selection: {total_atoms} atoms")

            self.results[name] = {}

            # ---------------------------
            # PER REGION
            # ---------------------------
            for region, region_atoms in region_atoms_dict.items():
                print(f"\n  Calculating RMSD for {region}")

                # Reference at first frame
                u.trajectory[0]
                ref_coords = region_atoms.positions.copy()

                times = []
                rmsds = []

                for ts in u.trajectory:

                    if self.args.start_time_ps and ts.time < self.args.start_time_ps:
                        continue

                    mobile = region_atoms.positions

                    r = rms.rmsd(
                        mobile,
                        ref_coords,
                        superposition=True
                    )

                    times.append(ts.time)
                    # MDAnalysis positions are already in Angstrom, and rms.rmsd
                    # returns the same unit as its input, so no conversion is applied.
                    rmsds.append(r)

                self.results[name][region] = (np.array(times), np.array(rmsds))

                print(f"    RMSD mean: {np.mean(rmsds):.2f} Å")

            # ---------------------------
            # GLOBAL (per-chain average)
            # ---------------------------
            if region_atoms_dict:
                print("\n  Calculating GLOBAL RMSD (average of per-chain RMSDs)")

                # Group selections by chain
                chain_groups = {}
                for key, region_atoms in region_atoms_dict.items():
                    chain = key.split("_")[0]
                    if chain not in chain_groups:
                        chain_groups[chain] = []
                    chain_groups[chain].append(region_atoms)

                times = []
                rmsds = []

                # Store reference coordinates for each chain
                u.trajectory[0]
                ref_coords_by_chain = {}
                ref_atoms_by_chain = {}
                
                for chain, atom_list in chain_groups.items():
                    # Combine all atom groups for this chain
                    if len(atom_list) == 1:
                        combined_atoms = atom_list[0]
                    else:
                        # Merge multiple atom groups
                        all_indices = []
                        for atoms in atom_list:
                            all_indices.extend(atoms.indices)
                        combined_atoms = u.atoms[np.unique(all_indices)]
                    
                    ref_atoms_by_chain[chain] = combined_atoms
                    ref_coords_by_chain[chain] = combined_atoms.positions.copy()

                for ts in u.trajectory:

                    if self.args.start_time_ps and ts.time < self.args.start_time_ps:
                        continue

                    chain_rmsds = []

                    for chain, combined_atoms in ref_atoms_by_chain.items():
                        mobile = combined_atoms.positions
                        ref = ref_coords_by_chain[chain]

                        r = rms.rmsd(mobile, ref, superposition=True)
                        # Already in Angstrom (see note above).
                        chain_rmsds.append(r)

                    # Average of per-chain RMSDs
                    avg_rmsd = np.mean(chain_rmsds)

                    times.append(ts.time)
                    rmsds.append(avg_rmsd)

                self.results[name]["GLOBAL"] = (np.array(times), np.array(rmsds))
                print(f"    GLOBAL RMSD mean: {np.mean(rmsds):.2f} Å")

        print("\nAnalysis complete")

    # ============================================================
    # SAVE TSV (aligned)
    # ============================================================

    def save(self):

        print("\n" + "="*60)
        print("Saving TSV files")
        print("="*60)

        if not self.results:
            print("No results to save!")
            return

        # Create aligned data for all simulations
        ref_sim = list(self.results.keys())[0]
        ref_key = list(self.results[ref_sim].keys())[0]
        ref_time = self.results[ref_sim][ref_key][0]

        data = {"Time_ps": ref_time}

        for sim, regions in self.results.items():
            for region, (t, r) in regions.items():
                col = f"{sim}_{region}_RMSD_Angstrom"
                data[col] = np.interp(ref_time, t, r)

        df_all = pd.DataFrame(data)
        out_all = self.tsv_dir / "rmsd_all_simulations.tsv"
        df_all.to_csv(out_all, sep="\t", index=False, float_format='%.3f')
        print(f"Saved: {out_all}")

        # Save individual simulation files
        for sim, regions in self.results.items():
            sim_data = {}
            first_region = list(regions.keys())[0]
            sim_data["Time_ps"] = regions[first_region][0]
            
            for region, (t, r) in regions.items():
                if not np.array_equal(t, sim_data["Time_ps"]):
                    sim_data[f"{region}_RMSD_Angstrom"] = np.interp(sim_data["Time_ps"], t, r)
                else:
                    sim_data[f"{region}_RMSD_Angstrom"] = r
            
            df_sim = pd.DataFrame(sim_data)
            out_sim = self.tsv_dir / f"{sim}_rmsd.tsv"
            df_sim.to_csv(out_sim, sep="\t", index=False, float_format='%.3f')
            print(f"Saved: {out_sim}")

        # Save summary statistics
        summary_data = []
        for sim, regions in self.results.items():
            for region, (t, r) in regions.items():
                summary_data.append({
                    'Simulation': sim,
                    'Region': region,
                    'Mean_RMSD_Angstrom': f"{np.mean(r):.2f}",
                    'Std_RMSD_Angstrom': f"{np.std(r):.2f}",
                    'Min_RMSD_Angstrom': f"{np.min(r):.2f}",
                    'Max_RMSD_Angstrom': f"{np.max(r):.2f}",
                    'Median_RMSD_Angstrom': f"{np.median(r):.2f}",
                    'Frames': len(r)
                })
        
        if summary_data:
            df_stats = pd.DataFrame(summary_data)
            out_stats = self.tsv_dir / "rmsd_statistics.tsv"
            df_stats.to_csv(out_stats, sep="\t", index=False)
            print(f"Saved: {out_stats}")

    # ============================================================
    # FIGURES (unchanged, keeping original layout)
    # ============================================================

    def plot_time_series(self):
        """Generate time series plots for all regions"""
        print("\n" + "="*60)
        print("Generating Time Series Plots")
        print("="*60)
        
        if not self.results:
            print("No results to plot!")
            return
        
        all_regions = set()
        for sim_data in self.results.values():
            all_regions.update(sim_data.keys())
        
        colors = [series_style(i)[0] for i in range(len(self.results))]
        
        for region in sorted(all_regions):
            fig, ax = plt.subplots(figsize=(12, 6))
            
            has_data = False
            for idx, (sim, sim_data) in enumerate(self.results.items()):
                if region in sim_data:
                    times_ns = sim_data[region][0] / 1000
                    rmsd_values = sim_data[region][1]
                    ax.plot(times_ns, rmsd_values, 
                           label=sim, color=colors[idx], ls=series_style(idx)[1], 
                           linewidth=1.5, alpha=0.7)
                    has_data = True
            
            if not has_data:
                continue
                
            ax.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
            ax.set_ylabel('RMSD (Å)', fontsize=16, fontweight='bold')
            ax.tick_params(axis='both', labelsize=16)
            ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
            ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
            ax.set_title(f'RMSD Time Series - {region}', fontsize=16, fontweight='bold')
            ax.legend(loc='best', fontsize=14, framealpha=0.9)
            ax.grid(False)#True, alpha=0.3, linestyle='--')
            #ax.xaxis.set_minor_locator(AutoMinorLocator())
            #ax.yaxis.set_minor_locator(AutoMinorLocator())
            
            plt.tight_layout()
            
            for fmt in ['png', 'svg']:
                safe_region = str(region).replace('/', '_').replace(' ', '_')
                output_file = self.figures_dir / f'rmsd_timeseries_{safe_region}.{fmt}'
                plt.savefig(output_file, dpi=500, bbox_inches='tight')
                print(f"Saved: {output_file}")
            
            plt.close()
        
        for sim, sim_data in self.results.items():
            n_regions = len(sim_data)
            if n_regions == 0:
                continue
            
            n_cols = min(2, n_regions)
            n_rows = (n_regions + n_cols - 1) // n_cols
            
            fig, axes = plt.subplots(n_rows, n_cols, figsize=(6*n_cols, 5*n_rows))
            if n_regions == 1:
                axes = [axes]
            else:
                axes = axes.flatten()
            
            region_colors = [series_style(i)[0] for i in range(n_regions)]
            
            for idx, (region, (times, rmsd_values)) in enumerate(sim_data.items()):
                times_ns = times / 1000
                axes[idx].plot(times_ns, rmsd_values, color=region_colors[idx], linewidth=2)
                axes[idx].set_xlabel('Time (ns)', fontsize=16)
                axes[idx].set_ylabel('RMSD (Å)', fontsize=16)
                axes[idx].tick_params(axis='both', labelsize=16)
                axes[idx].set_title(str(region), fontsize=16, fontweight='bold')
                axes[idx].xaxis.set_major_locator(plt.MaxNLocator(integer=True))
                axes[idx].yaxis.set_major_locator(plt.MaxNLocator(integer=True))
                axes[idx].grid(False)#True, alpha=0.3, linestyle='--')
                #axes[idx].xaxis.set_minor_locator(AutoMinorLocator())
                #axes[idx].yaxis.set_minor_locator(AutoMinorLocator())
            
            for idx in range(len(sim_data), len(axes)):
                axes[idx].set_visible(False)
            
            plt.suptitle(f'RMSD Time Series - {sim}', fontsize=16, fontweight='bold')
            plt.tight_layout()
            
            for fmt in ['png', 'svg']:
                output_file = self.figures_dir / f'{sim}_timeseries_all_regions.{fmt}'
                plt.savefig(output_file, dpi=500, bbox_inches='tight')
                print(f"Saved: {output_file}")
            
            plt.close()

    def plot_distributions(self):
        """Generate probability distribution plots for all regions"""
        print("\n" + "="*60)
        print("Generating Distribution Plots")
        print("="*60)
        
        if not self.results:
            print("No results to plot!")
            return
        
        all_regions = set()
        for sim_data in self.results.values():
            all_regions.update(sim_data.keys())
        
        colors = [series_style(i)[0] for i in range(len(self.results))]
        
        for region in sorted(all_regions):
            fig, ax = plt.subplots(figsize=(10, 6))
            
            has_data = False
            for idx, (sim, sim_data) in enumerate(self.results.items()):
                if region in sim_data:
                    rmsd_values = sim_data[region][1]
                    if len(rmsd_values) > 1:
                        kde = stats.gaussian_kde(rmsd_values)
                        x_range = np.linspace(rmsd_values.min(), rmsd_values.max(), 200)
                        density = kde(x_range) * len(rmsd_values) * RMSD_BIN_A  # frames per bin, not normalised
                        ax.plot(x_range, density, label=sim, color=colors[idx], ls=series_style(idx)[1], linewidth=2)
                        has_data = True
            
            if not has_data:
                continue
                
            ax.set_xlabel('RMSD (Å)', fontsize=16, fontweight='bold')
            ax.set_ylabel(f'Frames per bin ({RMSD_BIN_A} Å)', fontsize=16, fontweight='bold')
            ax.tick_params(axis='both', labelsize=16)
            ax.set_title(f'RMSD Distribution - {region}', fontsize=16, fontweight='bold')
            ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
            ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
            ax.legend(loc='best', fontsize=14, framealpha=0.9)
            ax.grid(False)#True, alpha=0.3, linestyle='--')
            
            plt.tight_layout()
            
            for fmt in ['png', 'svg']:
                safe_region = str(region).replace('/', '_').replace(' ', '_')
                output_file = self.figures_dir / f'rmsd_distribution_{safe_region}.{fmt}'
                plt.savefig(output_file, dpi=500, bbox_inches='tight')
                print(f"Saved: {output_file}")
            
            plt.close()
        
        for sim, sim_data in self.results.items():
            n_regions = len(sim_data)
            if n_regions == 0:
                continue
            
            n_cols = min(2, n_regions)
            n_rows = (n_regions + n_cols - 1) // n_cols
            
            fig, axes = plt.subplots(n_rows, n_cols, figsize=(6*n_cols, 5*n_rows))
            if n_regions == 1:
                axes = [axes]
            else:
                axes = axes.flatten()
            
            region_colors = [series_style(i)[0] for i in range(n_regions)]
            
            for idx, (region, (_, rmsd_values)) in enumerate(sim_data.items()):
                if len(rmsd_values) > 1:
                    kde = stats.gaussian_kde(rmsd_values)
                    x_range = np.linspace(rmsd_values.min(), rmsd_values.max(), 200)
                    density = kde(x_range) * len(rmsd_values) * RMSD_BIN_A  # frames per bin, not normalised
                    axes[idx].plot(x_range, density, color=region_colors[idx], linewidth=2)
                    axes[idx].fill_between(x_range, density, alpha=0.2, color=region_colors[idx])
                axes[idx].set_xlabel('RMSD (Å)', fontsize=16)
                axes[idx].set_ylabel(f'Frames per bin ({RMSD_BIN_A} Å)', fontsize=16)
                axes[idx].tick_params(axis='both', labelsize=16)
                axes[idx].xaxis.set_major_locator(plt.MaxNLocator(integer=True))
                axes[idx].yaxis.set_major_locator(plt.MaxNLocator(integer=True))
                axes[idx].set_title(str(region), fontsize=14, fontweight='bold')
                axes[idx].grid(False)#True, alpha=0.3, linestyle='--')
            
            for idx in range(len(sim_data), len(axes)):
                axes[idx].set_visible(False)
            
            plt.suptitle(f'RMSD Distribution - {sim}', fontsize=16, fontweight='bold')
            plt.tight_layout()
            
            for fmt in ['png', 'svg']:
                output_file = self.figures_dir / f'{sim}_distribution_all_regions.{fmt}'
                plt.savefig(output_file, dpi=500, bbox_inches='tight')
                print(f"Saved: {output_file}")
            
            plt.close()

    def plot_combined(self):
        """Generate combined plots (time series + distribution) for each region"""
        print("\n" + "="*60)
        print("Generating Combined Plots")
        print("="*60)
        
        if not self.results:
            print("No results to plot!")
            return
        
        all_regions = set()
        for sim_data in self.results.values():
            all_regions.update(sim_data.keys())
        
        colors = [series_style(i)[0] for i in range(len(self.results))]
        
        for region in sorted(all_regions):
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
            
            has_data = False
            
            for idx, (sim, sim_data) in enumerate(self.results.items()):
                if region in sim_data:
                    times_ns = sim_data[region][0] / 1000
                    rmsd_values = sim_data[region][1]
                    ax1.plot(times_ns, rmsd_values, 
                            label=sim, color=colors[idx], ls=series_style(idx)[1], 
                            linewidth=1.5, alpha=0.7)
                    has_data = True
            
            if not has_data:
                plt.close()
                continue
            
            ax1.set_xlabel('Time (ns)', fontsize=16, fontweight='bold')
            ax1.set_ylabel('RMSD (Å)', fontsize=16, fontweight='bold')
            ax1.set_title(f'Time Series - {region}', fontsize=16, fontweight='bold')
            ax1.tick_params(axis='both', labelsize=16)
            ax1.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
            ax1.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
            ax1.legend(loc='best', fontsize=14, framealpha=0.9)
            ax1.grid(False)#True, alpha=0.3, linestyle='--')
            #ax1.xaxis.set_minor_locator(AutoMinorLocator())
            #ax1.yaxis.set_minor_locator(AutoMinorLocator())
            
            for idx, (sim, sim_data) in enumerate(self.results.items()):
                if region in sim_data:
                    rmsd_values = sim_data[region][1]
                    if len(rmsd_values) > 1:
                        kde = stats.gaussian_kde(rmsd_values)
                        x_range = np.linspace(rmsd_values.min(), rmsd_values.max(), 200)
                        density = kde(x_range) * len(rmsd_values) * RMSD_BIN_A  # frames per bin, not normalised
                        ax2.plot(x_range, density, label=sim, color=colors[idx], ls=series_style(idx)[1], linewidth=2)
                        
            ax2.set_xlabel('RMSD (Å)', fontsize=16, fontweight='bold')
            ax2.set_ylabel(f'Frames per bin ({RMSD_BIN_A} Å)', fontsize=16, fontweight='bold')
            ax2.set_title(f'Distribution - {region}', fontsize=16, fontweight='bold')
            ax2.tick_params(axis='both', labelsize=16)
            ax2.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
            ax2.yaxis.set_major_locator(plt.MaxNLocator(integer=True))            
            ax2.legend(loc='best', fontsize=14, framealpha=0.9)
            ax2.grid(False)#True, alpha=0.3, linestyle='--')
            
            plt.suptitle(f'RMSD Analysis - {region}', fontsize=14, fontweight='bold')
            plt.tight_layout()
            
            for fmt in ['png', 'svg']:
                safe_region = str(region).replace('/', '_').replace(' ', '_')
                output_file = self.figures_dir / f'rmsd_combined_{safe_region}.{fmt}'
                plt.savefig(output_file, dpi=500, bbox_inches='tight')
                print(f"Saved: {output_file}")
            
            plt.close()

    def print_summary_statistics(self):
        """Print summary statistics to console"""
        print("\n" + "="*60)
        print("RMSD SUMMARY STATISTICS (Angstroms)")
        print("="*60)
        
        if not self.results:
            print("No results to display!")
            return
        
        for sim, sim_data in self.results.items():
            print(f"\n{sim}:")
            for region, (_, rmsd_values) in sim_data.items():
                if len(rmsd_values) > 0:
                    print(f"  {region}:")
                    print(f"    Mean: {np.mean(rmsd_values):.2f} ± {np.std(rmsd_values):.2f} Å")
                    print(f"    Median: {np.median(rmsd_values):.2f} Å")
                    print(f"    Range: [{np.min(rmsd_values):.2f}, {np.max(rmsd_values):.2f}] Å")

    # ============================================================
    # RUN
    # ============================================================

    def run(self):
        print("\n" + "="*60)
        print("MDAnalysis RMSD Analysis")
        print("="*60)
        
        self.analyze()
        self.save()
        self.plot_time_series()
        self.plot_distributions()
        self.plot_combined()
        self.print_summary_statistics()
        
        print("\n" + "="*60)
        print("Analysis Complete!")
        print(f"Results saved to: {self.output}")
        print(f"  TSV files: {self.tsv_dir}")
        print(f"  Figures: {self.figures_dir}")
        print("="*60)


def main():
    parser = argparse.ArgumentParser(description='RMSD Analysis with per-chain domain support')

    parser.add_argument("--tpr_files", nargs="+", required=True,
                        help='TPR topology files')
    parser.add_argument("--xtc_files", nargs="+", required=True,
                        help='XTC trajectory files')
    
    parser.add_argument("--input_len_chain", type=str,
                        help='Chain lengths: fix=A:1273,B:1273,C:1273')
    
    parser.add_argument("--residue_selection", type=str,
                        help='Per-chain domains: "A:RBD=319:541,NTD=13:303;B:FP=788:806,HR1=910:984"')
    
    parser.add_argument("--chains", type=str,
                        help='Atom selections for chains (legacy)')
    parser.add_argument("--start_time_ps", type=float,
                        help='Start time in picoseconds')
    parser.add_argument("--backbone_name", default=None,
                        help="atom name of the backbone site, one per residue "
                        "(default: CA if the structure has it, else BB for a Martini "
                        "coarse-grained model)")
    parser.add_argument("--output", default="rmsd_results",
                        help='Output directory')

    args = parser.parse_args()

    RMSDAnalyzer(args).run()


if __name__ == "__main__":
    main()

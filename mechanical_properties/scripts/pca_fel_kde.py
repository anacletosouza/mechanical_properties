#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
import argparse
from pathlib import Path
import sys
import MDAnalysis as mda
from MDAnalysis.analysis import align
from sklearn.decomposition import PCA
import warnings
warnings.filterwarnings('ignore')

import os as _os
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from _selection import protein_backbone_selection  # noqa: E402

# =====================================================
# PCA-FEL-KDE ANALYZER
# =====================================================

class PCAFelKDE:
    """Principal Component Analysis and Free Energy Landscape from MD trajectories using KDE"""
    
    def __init__(self, args):
        self.args = args
        
        # Constants
        self.R = 0.0019872041  # kcal mol^-1 K^-1
        self.T = args.temperature
        self.rt = self.R * self.T
        
        # Data
        self.pc1 = None
        self.pc2 = None
        self.n_frames = 0
        self.times = None
        
        # PCA results
        self.scores = None
        self.explained_variance = None
        self.eigenvalues = None
        self.mean_coords = None
        
        # KDE results
        self.X = None
        self.Y = None
        self.G = None
        self.kde = None
        
        # Setup output
        self.setup_output()
    
    def setup_output(self):
        """Setup output directory"""
        self.output_dir = Path(self.args.output)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        print(f"Output directory: {self.output_dir}")
    
    def load_and_align_trajectory(self):
        """Load TPR and XTC files, align trajectory"""
        print(f"\nLoading topology: {self.args.tpr_file}")
        print(f"Loading trajectory: {self.args.xtc_file}")
        
        try:
            self.u = mda.Universe(self.args.tpr_file, self.args.xtc_file, guess_bonds=False)
        except Exception as e:
            print(f"Error loading files: {e}")
            sys.exit(1)
        
        # Select CA atoms
        self.ca_atoms = self.u.select_atoms(protein_backbone_selection(
            self.u, getattr(self.args, "backbone_name", None)))
        if len(self.ca_atoms) == 0:
            print("Error: no backbone site (CA or BB) found in protein")
            sys.exit(1)
        
        print(f"Selected {len(self.ca_atoms)} backbone sites for PCA")
        
        # Align trajectory if requested
        if self.args.align:
            print("Aligning trajectory to protein CA...")
            align.AlignTraj(self.u, self.u, select=protein_backbone_selection(
                self.u, getattr(self.args, "backbone_name", None)), in_memory=True).run()
        
        # Get time information
        self.total_frames = len(self.u.trajectory)
        print(f"Total frames in trajectory: {self.total_frames}")
    
    def extract_coordinates(self):
        """Extract coordinates from trajectory"""
        print("\nExtracting coordinates...")
        
        coordinates_list = []
        times_list = []
        
        start_frame = int(self.args.start_time_ps / self.u.trajectory[0].dt) if self.args.start_time_ps > 0 else 0
        end_frame = int(self.args.end_time_ps / self.u.trajectory[0].dt) if self.args.end_time_ps > 0 else self.total_frames
        
        if start_frame > 0:
            print(f"  Skipping first {start_frame} frames (t < {self.args.start_time_ps} ps)")
        
        if end_frame < self.total_frames:
            print(f"  Stopping at frame {end_frame} (t = {self.args.end_time_ps} ps)")
        
        for i, ts in enumerate(self.u.trajectory[start_frame:end_frame]):
            if i % 100 == 0:
                print(f"  Processing frame {i+1}/{end_frame-start_frame}...")
            
            coords = self.ca_atoms.positions.copy()
            coordinates_list.append(coords.flatten())
            times_list.append(ts.time)
        
        self.coordinates = np.array(coordinates_list)
        self.times = np.array(times_list)
        self.n_frames = len(self.coordinates)
        
        print(f"  Extracted {self.n_frames} frames")
        print(f"  Coordinate dimensions: {self.coordinates.shape[1]} ({len(self.ca_atoms)} atoms × 3)")
        print(f"  Time range: {self.times[0]:.1f} to {self.times[-1]:.1f} ps")
    
    def perform_pca(self):
        """Perform PCA on extracted coordinates"""
        print("\nPerforming PCA...")
        
        # Center the data
        self.mean_coords = np.mean(self.coordinates, axis=0)
        centered_coords = self.coordinates - self.mean_coords
        
        # Perform PCA
        pca = PCA(n_components=self.args.n_components)
        self.scores = pca.fit_transform(centered_coords)
        self.explained_variance = pca.explained_variance_ratio_
        self.eigenvalues = pca.explained_variance_
        self.cumulative_variance = np.cumsum(self.explained_variance)
        
        # Extract PC1 and PC2
        self.pc1 = self.scores[:, 0]
        self.pc2 = self.scores[:, 1]
        
        print(f"\nPCA Results:")
        print(f"  PC1: {self.explained_variance[0]*100:.2f}% of variance")
        print(f"  PC2: {self.explained_variance[1]*100:.2f}% of variance")
        print(f"  PC3: {self.explained_variance[2]*100:.2f}% of variance" if len(self.explained_variance) > 2 else "")
        print(f"  Cumulative (PC1-PC3): {self.cumulative_variance[2]*100:.2f}%" if len(self.cumulative_variance) > 2 else "")
        print(f"  PC1 range: [{self.pc1.min():.3f}, {self.pc1.max():.3f}]")
        print(f"  PC2 range: [{self.pc2.min():.3f}, {self.pc2.max():.3f}]")
    
    def save_pca_results(self):
        """Save PCA scores to TSV file"""
        print("\nSaving PCA results...")
        
        # Create DataFrame with scores
        n_pcs = min(self.args.n_components, self.scores.shape[1])
        df_scores = pd.DataFrame({
            'Time_ps': self.times[:self.n_frames],
            'PC1': self.scores[:self.n_frames, 0],
            'PC2': self.scores[:self.n_frames, 1],
            'PC3': self.scores[:self.n_frames, 2] if n_pcs > 2 else np.zeros(self.n_frames)
        })
        
        # Add additional PCs if available
        for i in range(3, n_pcs):
            df_scores[f'PC{i+1}'] = self.scores[:self.n_frames, i]
        
        # Save scores
        scores_file = self.output_dir / "pca_scores.tsv"
        df_scores.to_csv(scores_file, sep="\t", index=False, float_format='%.6f')
        print(f"  Saved: {scores_file}")
        
        # Save explained variance
        df_var = pd.DataFrame({
            'PC': [f'PC{i+1}' for i in range(len(self.explained_variance))],
            'Explained_Variance_Ratio': self.explained_variance,
            'Explained_Variance_Percent': self.explained_variance * 100,
            'Cumulative_Variance_Percent': self.cumulative_variance * 100,
            'Eigenvalues': self.eigenvalues
        })
        
        var_file = self.output_dir / "explained_variance.tsv"
        df_var.to_csv(var_file, sep="\t", index=False, float_format='%.6f')
        print(f"  Saved: {var_file}")
        
        # Save mean coordinates (for reconstruction)
        mean_file = self.output_dir / "mean_coordinates.npy"
        np.save(mean_file, self.mean_coords)
        print(f"  Saved: {mean_file}")
    
    def calculate_kde(self):
        """Calculate Gaussian KDE from PC scores"""
        print("\nCalculating KDE...")
        
        values = np.vstack([self.pc1, self.pc2])
        
        # Handle bandwidth method
        bw_method = self.args.bw_method
        if bw_method == "scott" or bw_method == "silverman":
            self.kde = gaussian_kde(values, bw_method=bw_method)
        else:
            try:
                bw = float(bw_method)
                self.kde = gaussian_kde(values, bw_method=bw)
            except:
                self.kde = gaussian_kde(values, bw_method="scott")
        
        print(f"  Bandwidth method: {self.args.bw_method}")
        print(f"  Bandwidth factor: {self.kde.covariance_factor():.4f}")
    
    def create_grid(self):
        """Create grid for FEL calculation"""
        print("\nCreating grid...")
        
        # Get grid limits - prioritize user-defined values over data limits
        if self.args.xmin is not None and self.args.xmax is not None:
            xmin, xmax = self.args.xmin, self.args.xmax
            print(f"  Using user-defined X limits: [{xmin}, {xmax}]")
        elif self.args.xmin is not None:
            xmin = self.args.xmin
            xmax = self.pc1.max()
            print(f"  Using user-defined X min: {xmin}, X max from data: {xmax}")
        elif self.args.xmax is not None:
            xmin = self.pc1.min()
            xmax = self.args.xmax
            print(f"  Using X min from data: {xmin}, user-defined X max: {xmax}")
        else:
            xmin, xmax = self.pc1.min(), self.pc1.max()
            print(f"  Using data limits for X: [{xmin:.3f}, {xmax:.3f}]")
        
        if self.args.ymin is not None and self.args.ymax is not None:
            ymin, ymax = self.args.ymin, self.args.ymax
            print(f"  Using user-defined Y limits: [{ymin}, {ymax}]")
        elif self.args.ymin is not None:
            ymin = self.args.ymin
            ymax = self.pc2.max()
            print(f"  Using user-defined Y min: {ymin}, Y max from data: {ymax}")
        elif self.args.ymax is not None:
            ymin = self.pc2.min()
            ymax = self.args.ymax
            print(f"  Using Y min from data: {ymin}, user-defined Y max: {ymax}")
        else:
            ymin, ymax = self.pc2.min(), self.pc2.max()
            print(f"  Using data limits for Y: [{ymin:.3f}, {ymax:.3f}]")
        
        # Add padding if requested (only if limits are not user-defined)
        if self.args.padding > 0:
            if self.args.xmin is None and self.args.xmax is None:
                x_pad = (xmax - xmin) * self.args.padding
                xmin -= x_pad
                xmax += x_pad
                print(f"  Applied X padding: {self.args.padding*100:.0f}% -> new range: [{xmin:.3f}, {xmax:.3f}]")
            
            if self.args.ymin is None and self.args.ymax is None:
                y_pad = (ymax - ymin) * self.args.padding
                ymin -= y_pad
                ymax += y_pad
                print(f"  Applied Y padding: {self.args.padding*100:.0f}% -> new range: [{ymin:.3f}, {ymax:.3f}]")
        
        # Create grid
        self.X, self.Y = np.mgrid[
            xmin:xmax:complex(0, self.args.grid_resolution),
            ymin:ymax:complex(0, self.args.grid_resolution)
        ]
        
        positions = np.vstack([self.X.ravel(), self.Y.ravel()])
        P = np.reshape(self.kde(positions), self.X.shape)
        
        print(f"  Grid size: {self.X.shape[0]} x {self.X.shape[1]}")
        
        return P
    
    def calculate_free_energy(self, P):
        """Calculate free energy from probability density"""
        print("\nCalculating free energy...")
        
        eps = self.args.epsilon
        G = -self.rt * np.log(P + eps)
        
        # Set minimum free energy to zero
        G -= G.min()
        
        print(f"  Free energy range: [{G.min():.2f}, {G.max():.2f}] kcal/mol")
        print(f"  RT factor: {self.rt:.4f} kcal/mol at {self.T} K")
        
        return G
    
    def setup_plot_style(self):
        """Setup matplotlib style"""
        plt.rcParams['font.size'] = self.args.font_size
        plt.rcParams['axes.labelsize'] = self.args.font_size
        plt.rcParams['axes.titlesize'] = self.args.font_size + 2
        plt.rcParams['xtick.labelsize'] = self.args.font_size - 2
        plt.rcParams['ytick.labelsize'] = self.args.font_size - 2
        plt.rcParams['legend.fontsize'] = self.args.font_size - 2
        plt.rcParams['figure.dpi'] = self.args.dpi
    
    def add_temporal_arrows(self, ax):
        """Add temporal direction arrows"""
        n_frames = self.n_frames
        num_arrows = min(self.args.num_arrows, n_frames - 1)
        
        idx = np.linspace(0, n_frames - 2, num_arrows, dtype=int)
        
        x_arrow = self.pc1[idx]
        y_arrow = self.pc2[idx]
        
        dx = self.pc1[idx + 1] - self.pc1[idx]
        dy = self.pc2[idx + 1] - self.pc2[idx]
        
        norm = np.sqrt(dx**2 + dy**2)
        norm[norm == 0] = 1
        dx /= norm
        dy /= norm
        
        arrow_length = self.args.arrow_length * max(
            self.X.max() - self.X.min(),
            self.Y.max() - self.Y.min()
        )
        
        ax.quiver(
            x_arrow, y_arrow,
            dx * arrow_length, dy * arrow_length,
            color=self.args.arrow_color,
            alpha=self.args.arrow_alpha,
            scale_units="xy",
            scale=1,
            width=self.args.arrow_width,
            headwidth=self.args.arrow_headwidth,
            headlength=self.args.arrow_headlength,
            headaxislength=self.args.arrow_headaxislength,
            zorder=5
        )
    
    def add_start_end_points(self, ax):
        """Add start and end trajectory points"""
        # Convert time to ns for labels if needed
        start_time_ns = self.times[0] / 1000.0
        end_time_ns = self.times[-1] / 1000.0
        
        # Start point
        ax.scatter(
            self.pc1[0], self.pc2[0],
            marker=self.args.start_marker,
            s=self.args.start_size,
            c=self.args.start_color,
            edgecolors=self.args.start_edgecolor,
            linewidths=self.args.marker_linewidth,
            zorder=10,
            label=f"{self.args.start_label} ({start_time_ns:.1f} ns)"
        )
        
        # End point
        ax.scatter(
            self.pc1[-1], self.pc2[-1],
            marker=self.args.end_marker,
            s=self.args.end_size,
            c=self.args.end_color,
            edgecolors=self.args.end_edgecolor,
            linewidths=self.args.marker_linewidth,
            zorder=10,
            label=f"{self.args.end_label} ({end_time_ns:.1f} ns)"
        )
    
    def add_time_markers(self, ax):
        """Add time markers at specified positions"""
        # Collect all times
        selected_times_ns = []
        
        if self.args.time_chosen_ns:
            selected_times_ns.extend(self.args.time_chosen_ns)
        
        if self.args.time_chosen_ps:
            selected_times_ns.extend([t / 1000.0 for t in self.args.time_chosen_ps])
        
        # Get time range in ns
        time_start_ns = self.times[0] / 1000.0
        time_end_ns = self.times[-1] / 1000.0
        
        for t_ns in selected_times_ns:
            if t_ns < time_start_ns or t_ns > time_end_ns:
                print(f"[WARNING] Time {t_ns} ns is outside trajectory range "
                      f"({time_start_ns:.1f}-{time_end_ns:.1f} ns)")
                continue
            
            # Find closest frame
            time_ps = t_ns * 1000.0
            frame = np.argmin(np.abs(self.times - time_ps))
            
            x = self.pc1[frame]
            y = self.pc2[frame]
            
            print(f"{t_ns} ns -> frame {frame} (time: {self.times[frame]:.1f} ps)")
            
            ax.scatter(
                x, y,
                marker=self.args.marker_marker,
                s=self.args.marker_size,
                c=self.args.marker_color,
                edgecolors=self.args.marker_edgecolor,
                linewidths=self.args.marker_linewidth,
                zorder=15
            )
            
            ax.annotate(
                f"{t_ns:g} ns",
                (x, y),
                xytext=tuple(self.args.annotation_offset),
                textcoords="offset points",
                fontsize=self.args.annotation_fontsize,
                fontweight=self.args.annotation_weight,
                color=self.args.annotation_color,
                bbox=dict(
                    boxstyle=self.args.annotation_boxstyle,
                    fc=self.args.annotation_bgcolor,
                    ec=self.args.annotation_edgecolor,
                    alpha=self.args.annotation_alpha
                ),
                zorder=16
            )
    
    def plot_fel(self):
        """Plot Free Energy Landscape and save as PNG and SVG"""
        print("\nGenerating FEL plot...")
        
        # Setup plot style
        self.setup_plot_style()
        
        # Create figure
        fig, ax = plt.subplots(figsize=self.args.figsize)
        
        # Create contour plot
        levels = self.args.levels
        if isinstance(levels, int):
            levels = levels
        elif isinstance(levels, list) and len(levels) == 2:
            levels = np.linspace(self.G.min(), self.G.max(), levels[1])
        
        cont = ax.contourf(
            self.X, self.Y, self.G,
            levels=levels,
            cmap=self.args.cmap
        )
        
        # Add colorbar
        cbar = plt.colorbar(cont, ax=ax)
        cbar.set_label(
            self.args.cbar_label,
            fontsize=self.args.font_size
        )
        
        # Add temporal arrows
        if self.args.show_arrows:
            self.add_temporal_arrows(ax)
        
        # Add start/end points
        self.add_start_end_points(ax)
        
        # Add time markers
        if self.args.show_markers and (self.args.time_chosen_ns or self.args.time_chosen_ps):
            self.add_time_markers(ax)
        
        # Labels and title
        pc1_label = f"{self.args.xlabel} ({self.explained_variance[0]*100:.1f}%)" if self.args.show_variance else self.args.xlabel
        pc2_label = f"{self.args.ylabel} ({self.explained_variance[1]*100:.1f}%)" if self.args.show_variance else self.args.ylabel
        
        ax.set_xlabel(pc1_label, fontsize=self.args.font_size)
        ax.set_ylabel(pc2_label, fontsize=self.args.font_size)
        
        # Set axis limits if user-defined
        if self.args.xmin is not None or self.args.xmax is not None:
            xlim_min = self.args.xmin if self.args.xmin is not None else ax.get_xlim()[0]
            xlim_max = self.args.xmax if self.args.xmax is not None else ax.get_xlim()[1]
            ax.set_xlim(xlim_min, xlim_max)
        
        if self.args.ymin is not None or self.args.ymax is not None:
            ylim_min = self.args.ymin if self.args.ymin is not None else ax.get_ylim()[0]
            ylim_max = self.args.ymax if self.args.ymax is not None else ax.get_ylim()[1]
            ax.set_ylim(ylim_min, ylim_max)
        
        title = self.args.title
        if self.args.show_temperature_in_title:
            title = f"{title} ({self.T:.0f} K)"
        
        ax.set_title(title, fontsize=self.args.font_size + 2)
        
        # Add legend
        if self.args.show_legend:
            ax.legend(
                frameon=self.args.legend_frame,
                loc=self.args.legend_loc,
                fontsize=self.args.font_size - 2
            )
        
        # Save figures in both PNG and SVG formats
        plt.tight_layout()
        
        # Save as PNG
        output_png = self.output_dir / f"{Path(self.args.output_filename).stem}.png"
        plt.savefig(
            output_png,
            dpi=self.args.dpi,
            bbox_inches="tight",
            transparent=self.args.transparent
        )
        print(f"Figure saved (PNG): {output_png}")
        
        # Save as SVG
        output_svg = self.output_dir / f"{Path(self.args.output_filename).stem}.svg"
        plt.savefig(
            output_svg,
            format='svg',
            bbox_inches="tight",
            transparent=self.args.transparent
        )
        print(f"Figure saved (SVG): {output_svg}")
        
        # Save as original format if different from png/svg
        if self.args.output_filename.endswith('.png') or self.args.output_filename.endswith('.svg'):
            pass  # Already saved
        else:
            output_orig = self.output_dir / self.args.output_filename
            plt.savefig(
                output_orig,
                dpi=self.args.dpi,
                bbox_inches="tight",
                transparent=self.args.transparent
            )
            print(f"Figure saved (original format): {output_orig}")
        
        if self.args.show_plot:
            plt.show()
        else:
            plt.close()
    
    def save_fel_results(self):
        """Save FEL grid and point data to files"""
        if self.args.save_grid:
            print("\nSaving FEL grid data...")
            
            # Reshape grid data
            x_flat = self.X.ravel()
            y_flat = self.Y.ravel()
            g_flat = self.G.ravel()
            
            df_grid = pd.DataFrame({
                'PC1': x_flat,
                'PC2': y_flat,
                'Free_Energy_kcal_mol': g_flat
            })
            
            grid_file = self.output_dir / "fel_grid_data.tsv"
            df_grid.to_csv(grid_file, sep="\t", index=False, float_format='%.6f')
            print(f"  Saved: {grid_file}")
        
        if self.args.save_points:
            print("\nSaving point-wise FEL data...")
            
            # Interpolate free energy to each trajectory point
            from scipy.interpolate import griddata
            
            points = np.column_stack([self.X.ravel(), self.Y.ravel()])
            values = self.G.ravel()
            
            point_energy = griddata(points, values, (self.pc1, self.pc2), method='linear')
            
            df_points = pd.DataFrame({
                'Time_ps': self.times,
                'PC1': self.pc1,
                'PC2': self.pc2,
                'Free_Energy_kcal_mol': point_energy
            })
            
            points_file = self.output_dir / "fel_point_data.tsv"
            df_points.to_csv(points_file, sep="\t", index=False, float_format='%.6f')
            print(f"  Saved: {points_file}")
    
    def run(self):
        """Run complete analysis"""
        print("\n" + "="*60)
        print("PCA-FEL-KDE: Principal Component Analysis")
        print("and Free Energy Landscape from MD Trajectories")
        print("="*60)
        print(f"Temperature: {self.T} K")
        print(f"RT factor: {self.rt:.4f} kcal/mol")
        print(f"Grid resolution: {self.args.grid_resolution}")
        print(f"Bandwidth method: {self.args.bw_method}")
        print("="*60)
        
        # Step 1: Load and align trajectory
        self.load_and_align_trajectory()
        
        # Step 2: Extract coordinates
        self.extract_coordinates()
        
        # Step 3: Perform PCA
        self.perform_pca()
        
        # Step 4: Save PCA results
        self.save_pca_results()
        
        # Step 5: Calculate KDE
        self.calculate_kde()
        
        # Step 6: Create grid and calculate probability
        P = self.create_grid()
        
        # Step 7: Calculate free energy
        self.G = self.calculate_free_energy(P)
        
        # Step 8: Plot FEL
        self.plot_fel()
        
        # Step 9: Save FEL results
        self.save_fel_results()
        
        print("\n" + "="*60)
        print("Analysis Complete!")
        print(f"All results saved to: {self.output_dir}")
        print("="*60)


def parse_args():
    """Parse command line arguments"""
    parser = argparse.ArgumentParser(
        description='PCA and Free Energy Landscape from MD trajectories using KDE',
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    
    # Required arguments
    parser.add_argument(
        "--tpr_file",
        type=str,
        required=True,
        help='TPR topology file'
    )
    
    parser.add_argument(
        "--xtc_file",
        type=str,
        required=True,
        help='XTC trajectory file'
    )
    
    # PCA settings
    parser.add_argument(
        "--align",
        action="store_true",
        default=True,
        help='Align trajectory to reference (default: True)'
    )
    
    parser.add_argument(
        "--n_components",
        type=int,
        default=10,
        help='Number of principal components to compute (default: 10)'
    )
    
    parser.add_argument(
        "--start_time_ps",
        type=float,
        default=0.0,
        help='Start time in picoseconds (default: 0.0)'
    )
    
    parser.add_argument(
        "--end_time_ps",
        type=float,
        default=0.0,
        help='End time in picoseconds (0 = end of trajectory) (default: 0.0)'
    )
    
    # Temperature settings
    parser.add_argument(
        "--temperature",
        type=float,
        default=310.0,
        help='Temperature in Kelvin for free energy calculation (default: 310.0)'
    )
    
    # Axis limits
    parser.add_argument(
        "--xmin",
        type=float,
        default=None,
        help='Minimum value for X axis (PC1) - default: None (uses data min)'
    )
    
    parser.add_argument(
        "--xmax",
        type=float,
        default=None,
        help='Maximum value for X axis (PC1) - default: None (uses data max)'
    )
    
    parser.add_argument(
        "--ymin",
        type=float,
        default=None,
        help='Minimum value for Y axis (PC2) - default: None (uses data min)'
    )
    
    parser.add_argument(
        "--ymax",
        type=float,
        default=None,
        help='Maximum value for Y axis (PC2) - default: None (uses data max)'
    )
    
    # Time markers
    parser.add_argument(
        "--time_chosen_ns",
        type=float,
        nargs="*",
        default=[30, 100, 300, 450],
        help='Time markers in ns (default: 30 100 300 450)'
    )
    
    parser.add_argument(
        "--time_chosen_ps",
        type=float,
        nargs="*",
        default=[],
        help='Time markers in ps (default: none)'
    )
    
    # KDE settings
    parser.add_argument(
        "--bw_method",
        type=str,
        default="scott",
        help='Bandwidth estimation method: "scott", "silverman", or float value (default: scott)'
    )
    
    parser.add_argument(
        "--grid_resolution",
        type=int,
        default=200,
        help='Number of grid points per dimension (default: 200)'
    )
    
    parser.add_argument(
        "--padding",
        type=float,
        default=0.0,
        help='Padding fraction to add around data (default: 0.0) - only applied if xmin/xmax/ymin/ymax are not set'
    )
    
    parser.add_argument(
        "--epsilon",
        type=float,
        default=1e-10,
        help='Small constant to avoid log(0) (default: 1e-10)'
    )
    
    # Plot appearance - General
    parser.add_argument(
        "--figsize",
        type=float,
        nargs=2,
        default=[9, 7],
        help='Figure size in inches (default: 9 7)'
    )
    
    parser.add_argument(
        "--font_size",
        type=int,
        default=12,
        help='Base font size for plots (default: 12)'
    )
    
    parser.add_argument(
        "--dpi",
        type=int,
        default=600,
        help='Output image DPI for PNG (default: 600)'
    )
    
    parser.add_argument(
        "--transparent",
        action="store_true",
        default=False,
        help='Make figure background transparent'
    )
    
    # Plot appearance - Contour
    parser.add_argument(
        "--cmap",
        type=str,
        default="jet",
        help='Colormap for contour plot (default: jet)'
    )
    
    parser.add_argument(
        "--levels",
        type=int,
        default=50,
        help='Number of contour levels (default: 50)'
    )
    
    parser.add_argument(
        "--cbar_label",
        type=str,
        default="Free Energy (kcal/mol)",
        help='Colorbar label (default: "Free Energy (kcal/mol)")'
    )
    
    # Labels and title
    parser.add_argument(
        "--xlabel",
        type=str,
        default="PC1",
        help='X-axis label (default: PC1)'
    )
    
    parser.add_argument(
        "--ylabel",
        type=str,
        default="PC2",
        help='Y-axis label (default: PC2)'
    )
    
    parser.add_argument(
        "--show_variance",
        action="store_true",
        default=True,
        help='Show variance percentage in axis labels (default: True)'
    )
    
    parser.add_argument(
        "--title",
        type=str,
        default="Free Energy Landscape",
        help='Plot title (default: "Free Energy Landscape")'
    )
    
    parser.add_argument(
        "--show_temperature_in_title",
        action="store_true",
        default=False,
        help='Add temperature to title'
    )
    
    # Temporal arrows
    parser.add_argument(
        "--show_arrows",
        action="store_true",
        default=True,
        help='Show temporal direction arrows (default: True)'
    )
    
    parser.add_argument(
        "--num_arrows",
        type=int,
        default=40,
        help='Number of temporal arrows (default: 40)'
    )
    
    parser.add_argument(
        "--arrow_length",
        type=float,
        default=0.04,
        help='Arrow length relative to plot size (default: 0.04)'
    )
    
    parser.add_argument(
        "--arrow_color",
        type=str,
        default="white",
        help='Arrow color (default: white)'
    )
    
    parser.add_argument(
        "--arrow_alpha",
        type=float,
        default=0.85,
        help='Arrow transparency (default: 0.85)'
    )
    
    parser.add_argument(
        "--arrow_width",
        type=float,
        default=0.004,
        help='Arrow width (default: 0.004)'
    )
    
    parser.add_argument(
        "--arrow_headwidth",
        type=float,
        default=4,
        help='Arrow head width (default: 4)'
    )
    
    parser.add_argument(
        "--arrow_headlength",
        type=float,
        default=5,
        help='Arrow head length (default: 5)'
    )
    
    parser.add_argument(
        "--arrow_headaxislength",
        type=float,
        default=4,
        help='Arrow head axis length (default: 4)'
    )
    
    # Start/End points
    parser.add_argument(
        "--start_marker",
        type=str,
        default="*",
        help='Start point marker (default: *)'
    )
    
    parser.add_argument(
        "--start_size",
        type=float,
        default=180,
        help='Start point size (default: 180)'
    )
    
    parser.add_argument(
        "--start_color",
        type=str,
        default="white",
        help='Start point color (default: white)'
    )
    
    parser.add_argument(
        "--start_edgecolor",
        type=str,
        default="black",
        help='Start point edge color (default: black)'
    )
    
    parser.add_argument(
        "--start_label",
        type=str,
        default="Start",
        help='Start point label (default: Start)'
    )
    
    parser.add_argument(
        "--end_marker",
        type=str,
        default="X",
        help='End point marker (default: X)'
    )
    
    parser.add_argument(
        "--end_size",
        type=float,
        default=180,
        help='End point size (default: 180)'
    )
    
    parser.add_argument(
        "--end_color",
        type=str,
        default="black",
        help='End point color (default: black)'
    )
    
    parser.add_argument(
        "--end_edgecolor",
        type=str,
        default="white",
        help='End point edge color (default: white)'
    )
    
    parser.add_argument(
        "--end_label",
        type=str,
        default="End",
        help='End point label (default: End)'
    )
    
    # Time markers
    parser.add_argument(
        "--show_markers",
        action="store_true",
        default=True,
        help='Show time marker points (default: True)'
    )
    
    parser.add_argument(
        "--marker_marker",
        type=str,
        default="*",
        help='Time marker symbol (default: *)'
    )
    
    parser.add_argument(
        "--marker_size",
        type=float,
        default=260,
        help='Time marker size (default: 260)'
    )
    
    parser.add_argument(
        "--marker_color",
        type=str,
        default="yellow",
        help='Time marker color (default: yellow)'
    )
    
    parser.add_argument(
        "--marker_edgecolor",
        type=str,
        default="black",
        help='Time marker edge color (default: black)'
    )
    
    parser.add_argument(
        "--marker_linewidth",
        type=float,
        default=1.5,
        help='Marker line width (default: 1.5)'
    )
    
    # Annotations
    parser.add_argument(
        "--annotation_offset",
        type=int,
        nargs=2,
        default=[8, 8],
        help='Annotation offset in points (default: 8 8)'
    )
    
    parser.add_argument(
        "--annotation_fontsize",
        type=int,
        default=10,
        help='Annotation font size (default: 10)'
    )
    
    parser.add_argument(
        "--annotation_weight",
        type=str,
        default="bold",
        choices=["normal", "bold"],
        help='Annotation font weight (default: bold)'
    )
    
    parser.add_argument(
        "--annotation_color",
        type=str,
        default="white",
        help='Annotation text color (default: white)'
    )
    
    parser.add_argument(
        "--annotation_bgcolor",
        type=str,
        default="black",
        help='Annotation background color (default: black)'
    )
    
    parser.add_argument(
        "--annotation_edgecolor",
        type=str,
        default="white",
        help='Annotation edge color (default: white)'
    )
    
    parser.add_argument(
        "--annotation_alpha",
        type=float,
        default=0.75,
        help='Annotation background transparency (default: 0.75)'
    )
    
    parser.add_argument(
        "--annotation_boxstyle",
        type=str,
        default="round,pad=0.25",
        help='Annotation box style (default: round,pad=0.25)'
    )
    
    # Legend
    parser.add_argument(
        "--show_legend",
        action="store_true",
        default=True,
        help='Show legend (default: True)'
    )
    
    parser.add_argument(
        "--legend_frame",
        action="store_true",
        default=True,
        help='Show legend frame (default: True)'
    )
    
    parser.add_argument(
        "--legend_loc",
        type=str,
        default="best",
        help='Legend location (default: best)'
    )
    
    # Output options
    parser.add_argument(
        "--output",
        type=str,
        default="pca_fel_results",
        help='Output directory (default: pca_fel_results)'
    )
    
    parser.add_argument(
        "--output_filename",
        type=str,
        default="FEL_temporal_direction.png",
        help='Output filename base (will also save as SVG) (default: FEL_temporal_direction.png)'
    )
    
    parser.add_argument(
        "--save_grid",
        action="store_true",
        default=False,
        help='Save FEL grid data to TSV'
    )
    
    parser.add_argument(
        "--save_points",
        action="store_true",
        default=False,
        help='Save point-wise FEL data to TSV'
    )
    
    parser.add_argument(
        "--show_plot",
        action="store_true",
        default=False,
        help='Display plot interactively'
    )
    
    return parser.parse_args()


def main():
    args = parse_args()
    analyzer = PCAFelKDE(args)
    analyzer.run()


if __name__ == "__main__":
    main()

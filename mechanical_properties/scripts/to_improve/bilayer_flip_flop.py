#!/usr/bin/env python3
"""
Molecular Dynamics Data Visualization Tool
Generates time series and distribution plots for MD trajectory data

Example

python figures_momentum.py --inputs WT_rep_1_membrane_fixed_angular_momentum_output_fixed.tsv WT_rep_2_membrane_fixed_angular_momentum_output_fixed.tsv WT_rep_3_membrane_fixed_angular_momentum_output_fixed.tsv delta_rep_1_membrane_fixed_angular_momentum_output_fixed.tsv delta_rep_2_membrane_fixed_angular_momentum_output_fixed.tsv delta_rep_3_membrane_fixed_angular_momentum_output_fixed.tsv omicron_rep_1_membrane_fixed_angular_momentum_output_fixed.tsv omicron_rep_2_membrane_fixed_angular_momentum_output_fixed.tsv omicron_rep_3_membrane_fixed_angular_momentum_output_fixed.tsv --legend_name WT_Rep1 WT_Rep2 WT_Rep3 Delta_Rep1 Delta_Rep2 Delta_Rep3 Omicron_Rep1 Omicron_Rep2 Omicron_Rep3 --color red,red,red,blue,blue,blue,green,green,green --fontsize_axes 14 --fontsize_title 14 --fontsize_legend 12 --normalization no --standardization yes --original_data yes --time_serie_with_mean yes --border yes --distribution_joined yes --with_title yes --output_dir results_all --format_svg_png both --resolution 500 --border_width 2 --linewidth 2 --axes_linewidth 2 --group_standardization "0,1,2" "3,4,5" "6,7,8"

"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import argparse
import sys
from typing import List, Dict, Optional, Tuple
import re
from matplotlib.ticker import AutoMinorLocator
import warnings
warnings.filterwarnings('ignore')

# Set publication-ready style
plt.style.use('seaborn-v0_8-whitegrid')
sns.set_palette("husl")

class MDDataVisualizer:
    def __init__(self, args):
        self.args = args
        self.files = args.inputs
        self.legend_names = args.legend_name if args.legend_name else [Path(f).stem.split('_')[0] for f in self.files]
        
        # Create output directory
        self.output_dir = Path(args.output_dir)
        self.output_dir.mkdir(exist_ok=True)
        
        # Define color palettes for publications
        self.publication_colors = [
            '#E41A1C', '#377EB8', '#4DAF4A', '#984EA3', '#FF7F00', 
            '#FFFF33', '#A65628', '#F781BF', '#999999'
        ]
        
        # Parse columns to plot
        self.columns_to_plot = args.columns if args.columns else None
        
        # Parse group standardization
        self.groups = []
        if args.group_standardization:
            for group_str in args.group_standardization:
                indices = [int(x.strip()) for x in group_str.split(',')]
                self.groups.append(indices)
            print(f"Group standardization enabled with {len(self.groups)} groups")
        
        # Load all data
        self.data_dict = {}
        self.load_data()
        
    def load_data(self):
        """Load all TSV files into memory"""
        print("Loading data files...")
        for idx, file in enumerate(self.files):
            try:
                df = pd.read_csv(file, sep='\t')
                # Convert Time_ns from ps if needed
                if 'Time_ns' in df.columns:
                    df['Time_ns'] = df['Time_ns'].astype(float)
                elif 'Time_ps' in df.columns:
                    df['Time_ns'] = df['Time_ps'].astype(float) / 1000
                else:
                    df['Time_ns'] = np.arange(len(df)) * 0.001  # Assume 1 ps steps if no time column
                
                self.data_dict[self.legend_names[idx]] = df
                print(f"  Loaded {file}: {len(df)} frames, {len(df.columns)} columns")
            except Exception as e:
                print(f"Error loading {file}: {e}")
                sys.exit(1)
    
    def get_color(self, idx):
        """Get color for a specific index"""
        if self.args.color:
            colors = [c.strip() for c in self.args.color.split(',')]
            if idx < len(colors):
                return colors[idx]
        return self.publication_colors[idx % len(self.publication_colors)]
    
    def normalize_data(self, data):
        """Normalize data to [0, 1] range"""
        return (data - data.min()) / (data.max() - data.min())
    
    def standardize_data(self, data):
        """Standardize data to mean=0, std=1"""
        return (data - data.mean()) / data.std()
    
    def group_standardize_data(self, data, group_indices):
        """Standardize data based on group statistics"""
        # Collect all data from the group
        group_data = []
        for idx in group_indices:
            if idx < len(list(self.data_dict.values())):
                df = list(self.data_dict.values())[idx]
                if self.current_column in df.columns:
                    group_data.extend(df[self.current_column].values)
        
        group_data = np.array(group_data)
        group_mean = group_data.mean()
        group_std = group_data.std()
        
        # Standardize using group statistics
        return (data - group_mean) / group_std
    
    def process_data(self, df, column, idx=None):
        """Apply normalization/standardization if requested"""
        data = df[column].values
        self.current_column = column
        
        if self.args.normalization == 'yes':
            data = self.normalize_data(data)
            ylabel = f'{column} (normalized)'
        elif self.args.standardization == 'yes':
            if self.groups and idx is not None:
                # Find which group this index belongs to
                group_found = False
                for group in self.groups:
                    if idx in group:
                        data = self.group_standardize_data(data, group)
                        group_found = True
                        break
                if not group_found:
                    data = self.standardize_data(data)
                ylabel = f'{column} (group standardized)'
            else:
                data = self.standardize_data(data)
                ylabel = f'{column} (standardized)'
        else:
            ylabel = column
        
        return data, ylabel
    
    def apply_axes_style(self, ax):
        """Apply axes styling (linewidth and color)"""
        if hasattr(self.args, 'axes_linewidth'):
            for spine in ax.spines.values():
                spine.set_linewidth(self.args.axes_linewidth)
                spine.set_color('black')
        
        # Set tick parameters
        ax.tick_params(axis='both', labelsize=self.args.fontsize_axes - 2, 
                      width=self.args.axes_linewidth if hasattr(self.args, 'axes_linewidth') else 1.0,
                      color='black')
        
        # Set axis lines
        for axis in ['xaxis', 'yaxis']:
            getattr(ax, axis).set_tick_params(width=self.args.axes_linewidth if hasattr(self.args, 'axes_linewidth') else 1.0)
    
    def plot_time_series(self, column):
        """Plot time series for a single column"""
        fig, ax = plt.subplots(figsize=(10, 6))
        
        # Store data for group means
        group_data_dict = {}
        
        for idx, (label, df) in enumerate(self.data_dict.items()):
            if column not in df.columns:
                print(f"Warning: Column {column} not found in {label}")
                continue
            
            data, ylabel = self.process_data(df, column, idx)
            time = df['Time_ns'].values
            
            # Plot individual traces
            ax.plot(time, data, alpha=0.7, linewidth=self.args.linewidth,
                   color=self.get_color(idx), label=label)
            
            # Collect data for group mean calculation
            if self.groups:
                for group_idx, group in enumerate(self.groups):
                    if idx in group:
                        if group_idx not in group_data_dict:
                            group_data_dict[group_idx] = {'data': [], 'time': time, 'color': self.get_color(group[0])}
                        group_data_dict[group_idx]['data'].append(data)
                        break
        
        # Plot group means with error bands
        if self.groups and group_data_dict:
            for group_idx, group_info in group_data_dict.items():
                if len(group_info['data']) > 0:
                    group_data_array = np.array(group_info['data'])
                    mean_data = np.mean(group_data_array, axis=0)
                    std_data = np.std(group_data_array, axis=0)
                    
                    # Get group name from legend names
                    group_name = f"Group_{group_idx+1}"
                    if group_idx < len(self.groups):
                        first_idx = self.groups[group_idx][0]
                        if first_idx < len(self.legend_names):
                            group_name = self.legend_names[first_idx].split('_')[0]
                    
                    ax.plot(group_info['time'], mean_data, '--', 
                           linewidth=self.args.linewidth * 1.2,
                           color=group_info['color'], 
                           label=f'{group_name} (mean)')
                    ax.fill_between(group_info['time'], 
                                   mean_data - std_data, 
                                   mean_data + std_data, 
                                   alpha=0.2, 
                                   color=group_info['color'],
                                   label=f'{group_name} ±1 std')
        
        ax.set_xlabel('Time (ns)', fontsize=self.args.fontsize_axes)
        ax.set_ylabel(ylabel, fontsize=self.args.fontsize_axes)
        
        if self.args.with_title == 'yes':
            ax.set_title(column, fontsize=self.args.fontsize_title)
        elif self.args.with_title and self.args.with_title != 'no':
            ax.set_title(self.args.with_title, fontsize=self.args.fontsize_title)
        
        if len(self.data_dict) > 1:
            ax.legend(fontsize=self.args.fontsize_legend, loc='best')
        
        ax.tick_params(axis='both', labelsize=self.args.fontsize_axes - 2)
        ax.xaxis.set_minor_locator(AutoMinorLocator())
        ax.yaxis.set_minor_locator(AutoMinorLocator())
        
        # Apply axes styling
        self.apply_axes_style(ax)
        
        self.save_figure(fig, f'{column}_timeseries')
        plt.close(fig)
    
    def plot_distribution(self, column):
        """Plot distribution (density) for a single column"""
        fig, ax = plt.subplots(figsize=(8, 6))
        
        data_to_plot = []
        labels = []
        colors = []
        
        for idx, (label, df) in enumerate(self.data_dict.items()):
            if column not in df.columns:
                continue
            
            data, _ = self.process_data(df, column, idx)
            
            if self.args.distribution_joined == 'yes':
                # Plot all on same axis with transparency
                sns.kdeplot(data, label=label, ax=ax, 
                           color=self.get_color(idx), linewidth=self.args.linewidth,
                           alpha=0.7)
            else:
                data_to_plot.append(data)
                labels.append(label)
                colors.append(self.get_color(idx))
        
        if self.args.distribution_joined == 'no' and data_to_plot:
            # Create separate subplots
            n_plots = len(data_to_plot)
            n_cols = min(3, n_plots)
            n_rows = (n_plots + n_cols - 1) // n_cols
            
            fig, axes = plt.subplots(n_rows, n_cols, figsize=(6*n_cols, 5*n_rows))
            if n_plots == 1:
                axes = [axes]
            else:
                axes = axes.flatten()
            
            for idx, (data, label) in enumerate(zip(data_to_plot, labels)):
                ax_idx = axes[idx]
                sns.histplot(data, kde=True, ax=ax_idx, color=colors[idx], 
                            edgecolor='black' if self.args.border == 'yes' else None,
                            linewidth=self.args.border_width if self.args.border == 'yes' else None)
                # For KDE line in histplot
                if hasattr(ax_idx, 'lines') and len(ax_idx.lines) > 0:
                    for line in ax_idx.lines:
                        line.set_linewidth(self.args.linewidth)
                
                ax_idx.set_xlabel(column, fontsize=self.args.fontsize_axes)
                ax_idx.set_ylabel('Density', fontsize=self.args.fontsize_axes)
                ax_idx.set_title(label, fontsize=self.args.fontsize_title)
                
                if self.args.border == 'yes':
                    for patch in ax_idx.patches:
                        patch.set_linewidth(self.args.border_width)
                        patch.set_edgecolor('black')
                
                # Apply axes styling to each subplot
                self.apply_axes_style(ax_idx)
            
            # Hide unused subplots
            for idx in range(len(data_to_plot), len(axes)):
                axes[idx].set_visible(False)
            
            plt.tight_layout()
            self.save_figure(fig, f'{column}_distribution')
            plt.close(fig)
            return
        
        # For joined distribution
        ax.set_xlabel(column, fontsize=self.args.fontsize_axes)
        ax.set_ylabel('Density', fontsize=self.args.fontsize_axes)
        
        if self.args.with_title == 'yes':
            ax.set_title(column, fontsize=self.args.fontsize_title)
        elif self.args.with_title and self.args.with_title != 'no':
            ax.set_title(self.args.with_title, fontsize=self.args.fontsize_title)
        
        ax.legend(fontsize=self.args.fontsize_legend)
        ax.tick_params(axis='both', labelsize=self.args.fontsize_axes - 2)
        
        # Add border to histograms if requested (for joined distribution with histograms)
        if self.args.border == 'yes' and hasattr(ax, 'patches'):
            for patch in ax.patches:
                patch.set_linewidth(self.args.border_width)
                patch.set_edgecolor('black')
        
        # Apply axes styling
        self.apply_axes_style(ax)
        
        self.save_figure(fig, f'{column}_distribution')
        plt.close(fig)
    
    def save_figure(self, fig, base_name):
        """Save figure in requested formats"""
        if self.args.format_svg_png in ['svg', 'both']:
            fig.savefig(self.output_dir / f'{base_name}.svg', 
                       format='svg', bbox_inches='tight', dpi=self.args.resolution)
        if self.args.format_svg_png in ['png', 'both']:
            fig.savefig(self.output_dir / f'{base_name}.png', 
                       format='png', bbox_inches='tight', dpi=self.args.resolution)
    
    def get_columns_to_plot(self):
        """Determine which columns to plot"""
        if self.columns_to_plot:
            return self.columns_to_plot
        else:
            # Get all columns except time columns
            sample_df = list(self.data_dict.values())[0]
            exclude_cols = ['Time_ns', 'Time_ps']
            return [col for col in sample_df.columns if col not in exclude_cols]
    
    def run(self):
        """Main execution method"""
        print("\nGenerating plots...")
        
        columns = self.get_columns_to_plot()
        
        for column in columns:
            print(f"Processing column: {column}")
            self.plot_time_series(column)
            self.plot_distribution(column)
        
        print(f"\nAll plots saved to: {self.output_dir}/")

def main():
    parser = argparse.ArgumentParser(description='Plot MD time series and distributions')
    
    # Required arguments
    parser.add_argument('--inputs', nargs='+', required=True,
                       help='Input TSV files to process')
    
    # Plot options
    parser.add_argument('--columns', nargs='+', 
                       help='Specific columns to plot (default: all non-time columns)')
    parser.add_argument('--fontsize_axes', type=int, default=12,
                       help='Font size for axes labels')
    parser.add_argument('--fontsize_title', type=int, default=14,
                       help='Font size for titles')
    parser.add_argument('--fontsize_legend', type=int, default=10,
                       help='Font size for legend')
    parser.add_argument('--color', 
                       help='Comma-separated list of colors (e.g., "red,green,blue")')
    parser.add_argument('--linewidth', type=float, default=1.0,
                       help='Line width for plots (default: 1.0)')
    parser.add_argument('--border_width', type=float, default=1.0,
                       help='Border width for histograms when --border is yes (default: 1.0)')
    parser.add_argument('--axes_linewidth', type=float, default=1.0,
                       help='Line width for axes borders and ticks (default: 1.0)')
    
    # Data processing options
    parser.add_argument('--normalization', choices=['yes', 'no'], default='no',
                       help='Normalize data to [0,1] range')
    parser.add_argument('--standardization', choices=['yes', 'no'], default='no',
                       help='Standardize data to mean=0, std=1')
    parser.add_argument('--original_data', choices=['yes', 'no'], default='yes',
                       help='Plot original data traces')
    parser.add_argument('--time_serie_with_mean', choices=['yes', 'no'], default='no',
                       help='Include mean trace with error bands')
    parser.add_argument('--group_standardization', nargs='+',
                       help='Groups for standardization (e.g., "0,1,2" "3,4,5")')
    
    # Distribution plot options
    parser.add_argument('--border', choices=['yes', 'no'], default='no',
                       help='Add borders to histograms')
    parser.add_argument('--distribution_joined', choices=['yes', 'no'], default='yes',
                       help='Plot distributions on same axis')
    
    # Legend and title options
    parser.add_argument('--legend_name', nargs='+',
                       help='Custom legend names (order must match inputs)')
    parser.add_argument('--with_title', default='no',
                       help='Add title (yes for column name, or custom title string)')
    
    # Output options
    parser.add_argument('--output_dir', default='results',
                       help='Output directory for plots')
    parser.add_argument('--format_svg_png', choices=['svg', 'png', 'both'], default='both',
                       help='Output format for figures')
    parser.add_argument('--resolution', type=int, default=300,
                       help='Resolution for PNG output (DPI)')
    
    args = parser.parse_args()
    
    # Validate inputs
    if args.legend_name and len(args.legend_name) != len(args.inputs):
        print("Error: Number of legend names must match number of input files")
        sys.exit(1)
    
    # Create visualizer and run
    visualizer = MDDataVisualizer(args)
    visualizer.run()

if __name__ == "__main__":
    main()

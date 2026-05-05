pip install tqdm numpy MDAnalysis


Parallel Processing: The main script now uses ProcessPoolExecutor to process time blocks in parallel

Sequential Blocks: Time points are split into sequential blocks so each worker processes consecutive frames

Worker Directories: Creates proc_1, proc_2, etc. directories to avoid file conflicts

Overlap for Previous Frame: Each block (except the first) includes the previous frame to calculate velocities

Temporary CSV Files: Each frame writes to a temporary CSV file, which are then collected and merged

Final Sorting: All results are collected and sorted by time before writing to the final TSV file

New Arguments: Added --cpus and --select_group parameters

TSV Output: Final output is in TSV format for better compatibility

Argument        Description                                          Required
--tpr           GROMACS .tpr file                                    Yes
--xtc           Trajectory .xtc file                                 Yes
--index         Index file .ndx (optional)                           No
--select_group  Group for extraction (e.g., "32" or "glycoprotein")  No (default: "32")
--start         Initial time in ps                                   Yes
--end           Final time in ps                                     Yes
--step          Time step in ps                                      Yes
--TM            Residue range for TM helix                           Yes
--v1            Residue range for v1 helix                           Yes
--v2            Residue range for v2 helix                           Yes
--v3            Residue range for ectodomain                         Yes
--pivot_vTM     Pivot residue for TM                                 Yes
--pivot_v1      Pivot residue for v1                                 Yes
--pivot_v2      Pivot residue for v2                                 Yes
--pivot_v3      Pivot residue for v3                                 Yes
--output        Output file (TSV)                                    No (default: angular_momentum_output.tsv)
--print_vectors Print vectors to console                             No
--cpus          Number of CPUs for parallelization                   No (default: 1)
--progress      Show progress bar                                    No (default: True)

with progress bar


python3 ../../angular_momentum_scripts/time_serie_angular_momentum.py \
    --tpr solv_ions.tpr \
    --xtc md_center_fit.xtc \
    --index delta_rep1_analysis/index.ndx \
    --start 0 \
    --end 500000 \
    --step 1000 \
    --TM 1223:1246 \
    --v1 1180:1212 \
    --v2 1148:1163 \
    --v3 10:1143 \
    --pivot_v3 1143 \
    --pivot_v1 1212 \
    --pivot_v2 1163 \
    --pivot_vTM 1246 \
    --output delta_rep_1_membrane_fixed_angular_momentum_output.tsv \
    --print_vectors \
    --cpus 64 \
    --select_group glycoprotein
    
    
    
    
    
After applying these scripts, it is necessary to run 

/home/anacleto/Desktop/projects_UG/project_1_virion_simulation/AA_simulations/with_membranes/MD_files_AA_analysis/ANGLES_TORQUE_MOMENTUM_TSV/angular_momentum_scripts/correction_coluns_files_tsv.py 

in the same dir that contain the TSV files, to add all columns.

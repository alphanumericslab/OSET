#!/bin/bash
#SBATCH --job-name=ML_Ready_Feature_Extraction_MATLAB
#SBATCH --output=ML_Ready_MATLAB.out
#SBATCH --error=ML_Ready_MATLAB.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=170:00:00
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --mem=65G
#SBATCH --mail-type=BEGIN,END

# Run the Python script
export PYTHONUNBUFFERED=1 
python Generate_MD5_Checksum.py

# Set the path to your MATLAB executable (here: matlab on the PATH)
MATLAB_EXECUTABLE="matlab"

# OSET MATLAB folder (this script runs from under-development/ml-ready-data-structure/matlab/)
OSET_MATLAB="$(cd ../../../matlab && pwd)"

# Run MATLAB script (setup_oset adds the OSET functions to the path for this session only)
$MATLAB_EXECUTABLE -nodisplay -r "addpath('$OSET_MATLAB'); setup_oset('nosave'); addpath(pwd); main_matlab; exit;"

echo "Job finished!"

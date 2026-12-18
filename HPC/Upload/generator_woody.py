N = 400

# Path to the Python venv that has qiskit, qiskit-aer, etc. installed on Woody
VENV = '$WORK/venvs/qiskit'

# Python files: one per job
for i in range(N):
    with open('{}.py'.format(i), 'w') as file:
        file.write('from functions import *\n')
        # file.write("well = 0 \n")
        file.write('gen_data({})\n'.format(i))

# Job scripts: one per job
for i in range(N):
    with open('job{}.script'.format(i), 'w') as file:
        file.write('#!/bin/bash -l\n')
        file.write('#SBATCH --ntasks=1\n')
        file.write('#SBATCH --cpus-per-task=8\n')
        file.write('#SBATCH --time=23:59:59\n')
        file.write('#SBATCH --job-name=MScDustin{}\n'.format(i))
        file.write('#SBATCH --export=NONE\n')
        file.write('unset SLURM_EXPORT_ENV\n')
        file.write('export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK\n')
        file.write('export SRUN_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK\n')
        file.write('module load python/3.12-conda\n')
        file.write('source {}/bin/activate\n'.format(VENV))
        file.write('python3 {}.py\n'.format(i))

# Submit script: submits all N jobs to Woody
with open('sc.script', 'w') as file:
    file.write('#!/bin/bash\n')
    for i in range(N):
        file.write('sbatch job{}.script\n'.format(i))
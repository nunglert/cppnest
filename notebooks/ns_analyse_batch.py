import sys
# sys.path.append("/home/nunglert/code/toyns/python")
# from cppnest.tools import utils
from pathlib import Path
import argparse
import subprocess
import tempfile
from jaxnest.file_utils import grep

def write_slurm_script_dft(
    file, 
    efile, 
    outfile, 
    python_script_path, 
    jobname="", 
    n_cores=8,
    T_min=1,
    dT=10,
    n_T=200
):
    slurm_str = f"""#!/bin/bash
#SBATCH -J {jobname}
#SBATCH -n {n_cores}
#SBATCH --output=prop_out.log        # Output file
# SBATCH --partition=perform

ulimit -u 40000

source /opt/ohpc/pub/anaconda3/etc/profile.d/conda.sh
conda activate py38

mpirun -np {n_cores} {python_script_path} {efile} --T_min {T_min} --dT {dT} --n_T {n_T} > {outfile}
"""

    file.write(slurm_str)

parser = argparse.ArgumentParser()
parser.add_argument(
    "-p",
    "--path",
    type=str,
    help="Path of batch NS run",
)

parser.add_argument(
    "--tag",
    default="prop",
    type=str,
    help="name of prop files written",
)

parser.add_argument(
    "-M", "--T_min",
    type=float,
    required=True,
    help="Minimum temperature"
)

parser.add_argument(
    "-D", "--dT",
    type=float,
    required=True,
    help="Temperature step"
)

parser.add_argument(
    "-n", "--n_T",
    type=int,
    required=True,
    help="Number of temperatures"
)

# parser.add_argument("--do_swaps", action='store_true')
args = parser.parse_args()

ns_analyse_path = "/home/nunglert/code/pymatnest/ns_analyse"

out_path = Path(args.path) / "output_data"
efiles = grep(out_path, "ns\.\d+\.energies")

for idx, efile in enumerate(efiles):
    print("Calculating... ", efile)
    with tempfile.NamedTemporaryFile(mode='w+', delete=False) as fp: 
    # with open(f"prop_{idx}_ana.sh", "w") as fp:
        write_slurm_script_dft(
            fp, 
            efile, 
            out_path / f"ns.{idx}.{args.tag}", 
            ns_analyse_path, 
            f"prop_{idx}", 
            n_cores=10,
            T_min=args.T_min,
            dT=args.dT,
            n_T=args.n_T,
        )
        fp.flush()
        submit_cmd = f"sbatch {fp.name}"
        pid = subprocess.run(
            submit_cmd, shell=True, capture_output=True, text=True
        )
        print(pid)

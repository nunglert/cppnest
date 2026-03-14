import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import re
from pathlib import Path
import ase.io
import argparse

import numpy as np
from ase import Atoms
from sympy import EX

# from cppnest.tools.parse_output import parse_configurations
# from cppnest.tools import utils
# from jaxnest.postprocess import helpers
# from jaxnest.postprocess.parse_output_cppnest import parse_configurations
from cppnest.tools.parse_output import parse_configurations
from jaxnest.file_utils import grep

def plot_energy(efile, ax=None, every=1, skiprows=1):
    assert skiprows > 0
    if ax is None:
        fig, ax = plt.subplots()
    its, es, vs = np.loadtxt(efile, skiprows=skiprows).T
   
    ax.set_xlabel("iteration")
    ax.set_ylabel("Energy")
    ax.plot(its[::every], es[::every])


from ase import Atoms
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

def SpacegroupAnalyzerWrapper(config: Atoms, symprec: float) -> str:
    """Wrapper to the pymatgen spacegroup-analyzer.

    Args:
        config:
        symprec

    """
    Analyzer = SpacegroupAnalyzer(
        AseAtomsAdaptor.get_structure(config), symprec=symprec
    )
    try:
        symbol = Analyzer.get_space_group_symbol()
        return symbol
    except:
        return "Failed"


def get_spacegroups(ats, symprec):
    return [SpacegroupAnalyzerWrapper(at, symprec) for at in ats]


def monitor_acc_rates(out_file, ax_acc=None, ax_ss=None):
    if ax_acc is None and ax_ss is None:
        fig, (ax_acc, ax_ss) = plt.subplots(1,2, figsize=(8,3))
    with open(out_file, "r") as f:
        data = f.read()

    step_types = re.search("Step Types:(.*)$", data, re.MULTILINE).groups()[0].split()

    all_rates = []
    for i in re.finditer("Acc. Rates:(.*)$", data, re.MULTILINE):
        all_rates.append(np.array(i.groups()[0].split(), dtype=float))
    all_ss = []
    for i in re.finditer("Avg Steps:(.*)$", data, re.MULTILINE):
        all_ss.append(np.array(i.groups()[0].split(), dtype=float))

    all_rates = np.array(all_rates)
    all_ss = np.array(all_ss)

    if ax_acc is not None:
        ax_acc.set_ylabel("Acc. rate")
        ax_acc.set_xlabel("iteration / monitor_acc_interval")
        for i, name in enumerate(step_types):
            ax_acc.plot(all_rates[:, i], label=name)

    if ax_ss is not None:
        ax_ss.set_xlabel("iteration / monitor_acc_interval")
        ax_ss.set_ylabel("log(stepsize)")
        for i, name in enumerate(step_types):
            ax_ss.plot(np.log10(all_ss[:, i]), label=name)
        ax_ss.legend()


def parse_transition_matrices(filename, full_matrix=False):
    with open(filename, 'r') as file:
        lines = file.readlines()

    iteration_times = []
    communication_times = []

    matrices = []
    matrix = []
    parsing_matrix = False

    rates_pattern = r"Replica Exchange Acceptance Rates \(in %\):"
    tprobs = []

    for i, line in enumerate(lines):
        # Check for iteration time
        iteration_match = re.match(r"iteration time: (\d+\.\d+) seconds", line)
        if iteration_match:
            iteration_times.append(float(iteration_match.group(1)))

        # Check for communication time
        communication_match = re.match(r"communication time: (\d+\.\d+) seconds", line)
        if communication_match:
            communication_times.append(float(communication_match.group(1)))

        if full_matrix:
            # Check for the start of a matrix
            if "Replica Exchange Acceptance Rates" in line:
                if matrix:  # If there is an existing matrix, save it
                    matrices.append(matrix)
                    matrix = []
                parsing_matrix = True

            # Parse matrix rows
            if parsing_matrix:
                row_match = re.match(r"^\s*\d+\s*:((?:\s+[\d\.\-]+)+)", line)
                if row_match:
                    row_data = row_match.group(1).split()
                    matrix.append([float(value) if value != '-' else None for value in row_data])

        if re.search(rates_pattern, line):
            # The next line after this line contains the rates
            if i + 1 < len(lines):
                rate_line = lines[i + 1]
                # Extract rates as floats
                rate_values = [float(val) for val in rate_line.split()]
                tprobs.append(rate_values)

    if full_matrix:
        # Append the last matrix if not already appended
        if matrix:
            matrices.append(matrix)
            transition_probs = np.array([extract_nonzero_one_off_diagonal(m) for m in matrices])
    else:
        transition_probs = np.array(tprobs)


    return iteration_times, communication_times, transition_probs

def extract_nonzero_one_off_diagonal(matrix):
    np_matrix = np.array(matrix, dtype=float)
    one_off_diagonal = np.diag(np_matrix, k=1)
    return one_off_diagonal


def plot_swap_accs(filename, every=100, ax=None, full_matrix=False):

    iteration_times, communication_times, transition_probs = parse_transition_matrices(filename, full_matrix)

    d = transition_probs.copy()[::every].T
    n_runs = d.shape[0]
    x = np.arange(d.shape[1])

    if ax is None:
        fig, ax = plt.subplots(figsize=(4, n_runs * 0.5))

    corr = 0 if full_matrix else 1
    for i in range(n_runs - corr):
        offset = i * 0.6 * 100
        ax.axhline(offset, lw=0.5, alpha=0.5, c="black")
        ax.plot(x, d[i] + offset) # rates in percent!
        # ax.plot(x, d[i]) # rates in percent!


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-s",
        "--single",
        type=str,
        default=None,
        help="Plot for a single NS run providing its directory",
    )
    parser.add_argument(
        "-p",
        "--parallel",
        type=str,
        default=None,
        help="Plot NS summary for a set of NS runs providing their home directory",
    )
    parser.add_argument(
        "--swap_acc_every",
        type=int,
        default=10,
        help="Plot swap acceptances every swap_acc_every-th time",
    )
    parser.add_argument("--convert_trajs", action='store_true')
    parser.add_argument("--plot_monitor", action='store_true')

    parser.add_argument("--do_swaps", action='store_true')
    parser.add_argument("--full_matrix", action='store_true')
    args = parser.parse_args()


    if args.single is not None:
        assert args.parallel is None
        calcpath = Path(args.single)
        output_path = calcpath

        fig, axs = plt.subplots(1, 3, figsize=(10, 3))

        final_atoms = []
        efile = output_path / f"ns.energies"
        ofile = output_path / f"ns.out"
        tfile = output_path / f"ns.traj"

        final_atoms.append(parse_configurations(tfile, read_last_only=True)[0])

        plot_energy(efile, ax=axs[0])
        monitor_acc_rates(ofile, ax_acc=axs[1], ax_ss=axs[2])

        ase.io.write(calcpath / "final_atoms.extxyz", final_atoms)
        fig.tight_layout()
        plt.savefig(calcpath / "run_monitor.pdf", bbox_inches="tight", dpi=300)

       
    elif args.parallel is not None:
        assert args.single is None
        calcpath = Path(args.parallel)
        output_path = calcpath / "output_data"


        indices = []
        for epath in grep(output_path, "\.(\d+)\.energies"):
            indices.append(int(re.search("\.(\d+)\.", epath).groups()[0]))
        n_runs = len(indices)

        fig, axs = plt.subplots(3, n_runs, figsize=(4 * n_runs, 10))
        # fig = plt.figure(layout="constrained", figsize=(16, 16))
        # gs = GridSpec(
        #     # 7, 3, figure=fig, height_ratios=(1, 0.5, 0.5, 0.5, 0.5, 1.0, 1.0)
        #     4,
        #     4,
        #     figure=fig,
        #     height_ratios=(1, 1.0, 1.0, 1.0),
        # )

        final_atoms = []
        for idx in range(n_runs):
            efile = output_path / f"ns.{idx}.energies"
            ofile = output_path / f"ns.{idx}.out"
            tfile = output_path / f"ns.{idx}.traj"

            final_atoms.append(parse_configurations(tfile, read_last_only=True)[0])

            
            if args.plot_monitor:
                plot_energy(efile, ax=axs[0,idx])
                
                monitor_acc_rates(ofile, ax_acc=axs[1,idx], ax_ss=axs[2,idx])

            if args.convert_trajs:
                ats = parse_configurations(tfile, read_last_only=False)
                ase.io.write(output_path / f"ns.{idx}.traj.extxyz", ats)
            

        ase.io.write(calcpath / "final_atoms.extxyz", final_atoms)
        fig.tight_layout()
        if args.plot_monitor:
            plt.savefig(calcpath / "run_monitor.pdf", bbox_inches="tight", dpi=300)
        
        if args.do_swaps:
            fig, ax = plt.subplots(figsize=(5, n_runs * 0.75))
            plot_swap_accs(
                calcpath / "replica_exchange.log", every=args.swap_acc_every, ax=ax, full_matrix=args.full_matrix
            )
            plt.savefig(calcpath / "replica_exchange_accs.pdf", bbox_inches="tight", dpi=300)

    else:
        raise Exception("Need either --single or --parallel directory!")


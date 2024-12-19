import sys

from jaxnest import file_utils
# from jaxnest.postprocess import helpers
from jaxnest.postprocess.optimizer import RemoteOptimizationHandler

path = sys.argv[1]
traj_files = file_utils.grep(path, "^ns\.\d+\.traj.extxyz", with_path=True)
# traj_files = helpers.grep(path, "^ns\.\d+\.full_snap\.\d+\.extxyz", with_path=True)
# traj_files = [
#     "/home/nunglert/code/toyns/experiments/mpi_runs/run32_n128_k250_l500_e5_100/final_atoms.extxyz"
# ]


assert len(traj_files) > 0

for file in traj_files:
    print(file)

handler = RemoteOptimizationHandler(
    traj_files,
    shard_size=1000,
    savepath=file_utils.secure_path(
        "/home/nunglert/cellar/projects/replica_exchange/silicon/optimizations/test"
    ),
    num_parallel=100,
    python_script_path="/home/nunglert/code/jaxns/scripts/utility/optimize_traj.py",
    pickle_file="/home/nunglert/nnff_trainings/velo/si_bartok_gpu7/run11_r2scan_rerun/model_params_plain_ensemble_VELO_8E04F5B1.pkl",
    supercell_trafo=[3, 3, 3],
    max_neighbors_list=[15, 20, 25, 30, 35, 40, 45, 50, 60],
    max_neighbors_offset=3,
    loop_time=20,
    jobname="stein",
    stub=False,
    steps=200,
    fmax=0.1,
    rmax=4.,
    nbins=200,
    every=10,
    do_steinhardt=True,
    do_optimization=False,
    # do_rdf=True,
)

handler.run()

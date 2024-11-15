from pathlib import Path
import re
from typing import Optional, Union

from jaxnest.postprocess import monitor, helpers, expectation
import parse_output


class cppnestCollection(monitor.MonitorCollectionBase):

    def __init__(
        self, 
        path,
        labels: Optional[Union[str, list[str]]] = None,
        read_full_traj: bool = False,
        expectation_index: str = ":"
    ) -> None:
        coll_path = Path(path)
        output_path = coll_path / "output_data"
        
        indices = []
        for epath in helpers.grep(output_path, "\.(\d+)\.energies"):
            indices.append(int(re.search("\.(\d+)\.", epath).groups()[0]))


        if labels is None:
            labels = indices
        elif isinstance(labels, str):
            label = labels
            labels = [f"{label}_{i}" for i in indices]

        _monitors = []
        for label, index in zip(labels, indices):
            energy_file = output_path / f"ns.{index}.energies"
            out_file = output_path / f"ns.{index}.out"
            traj_file = output_path / f"ns.{index}.traj"

            samples = parse_output.parse_configurations(
                traj_file,
                step=1,
                read_last_only=~read_full_traj
            )

            inputargs = parse_output.read_head_arguments(out_file)

            (
                energies,
                volumes,
                n_walkers,
                n_cull,
                n_atoms,
            ) = helpers.read_energy_file(energy_file)

            calc = expectation.ExpectationValues(
                energies,
                volumes,
                n_atoms,
                n_walkers,
                n_cull,
                index=expectation_index,
                samples=samples if read_full_traj else None,
                traj_interval=int(inputargs["traj_interval"]),
                flat_V_prior=bool(inputargs["volume_flat_V_prior"])
            )

            _monitors.append(
                monitor.MonitorSimulationBase(
                    dict(
                        trajectory=samples,
                        energies=energies,
                        volumes=volumes
                    ),
                    inputargs,
                    label,
                    output_path,
                    calc
                )
            )

            
        super().__init__(path, _monitors)
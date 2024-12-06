from pathlib import Path
import re
from typing import Optional, Union
import numpy as np

from jaxnest.postprocess import monitor, helpers, expectation
from cppnest.tools import parse_output

def load_prop(propfile):
    with open(propfile, "r") as f:
        params = f.readline().split()[1:]
        headers = f.readline().split()[1:]
    
    data = np.loadtxt(propfile, skiprows=2)    
    return params, headers, data

def get_data_dict(propfile):
    params, headers, data = load_prop(propfile)
    temp = data[:, 0]
    data_dict = {}
    for i_q in range(1, len(headers)):
        d = {}
        d["temperature"] = temp
        d["vals"] = data[:, i_q]
        data_dict[headers[i_q]] = d
    return data_dict


class cppnestSimulationFromFiles(monitor.MonitorSimulationBase):

    def __init__(
        self, 
        path: Union[Path, str],
        energy_file: str,
        out_file: str,
        traj_file: str,
        prop_file: str = None,
        label: Optional[str] = None,
        read_full_traj: bool = False,
        expectation_index: str = ":"
    ) -> None:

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
        
        if prop_file is not None:
            data = get_data_dict(prop_file)
        else:
            data = {}

        data["trajectory"] = samples
        data["energies"] = energies
        data["volumes"] = volumes

        super().__init__(
            data,
            inputargs, 
            label, 
            path, 
            calc
        )

class cppnestSerialSimulation(cppnestSimulationFromFiles):

    def __init__(
        self,
        path: Union[str, Path],
        label: Optional[str] = None,
        read_full_traj: bool = False,
        expectation_index: str = ":",
        load_properties: bool = True
    ) -> None:
        path = Path(path)
        super().__init__(
            path,
            path / "ns.energies",
            path / "ns.out",
            path / "ns.traj",
            path / "ns.prop" if load_properties else None,
            label,
            read_full_traj,
            expectation_index,
        )


class cppnestCollection(monitor.MonitorCollectionBase):

    def __init__(
        self, 
        path,
        labels: Optional[Union[str, list[str]]] = None,
        read_full_traj: bool = False,
        expectation_index: str = ":",
        load_properties: bool = False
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

            prop_file = output_path / f"ns.{index}.prop" if load_properties else None

            mon = cppnestSimulationFromFiles(
                output_path,
                energy_file,
                out_file,
                traj_file,
                prop_file,
                label,
                read_full_traj,
                expectation_index
            )
            
            _monitors.append(mon)

            

            
        super().__init__(path, _monitors)

        
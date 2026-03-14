import numpy as np
from ase import Atoms
from pathlib import Path
from typing import Dict, Union, List

def _parse_single_configuration(lines):
    """
    Helper function to parse a single configuration from a list of strings.
    
    Reads the cell matrix line by line, so each cell vector corresponds to a 
    row, giving C.T as required for ase. 
    
    Parameters:
    - lines: A list of strings representing the file content.
    
    Returns:
    - An ASE Atoms object for the parsed configuration.
    """
    if isinstance(lines, list):
        lines = iter(lines)

    # Read positions dimensions
    pos_dims = next(lines).strip().split()
    if pos_dims[0] == "Positions":  # Skip the "Positions" line if still present
        pos_dims = next(lines).strip().split()

    try:
        n_atoms = int(pos_dims[0])
    except ValueError:
        raise ValueError(f"Expected atom count, got: {pos_dims[0]}")

    positions = np.zeros((n_atoms, 3))

    # Read positions data
    for i in range(n_atoms):
        positions[i] = np.array([float(x) for x in next(lines).strip().split()])

    # Read cell section
    line = next(lines).strip()
    if line != "Cell":
        raise ValueError("Expected 'Cell' section after positions")

    # Read cell data
    cell = np.zeros((3, 3))
    for i in range(3):
        cell[i] = np.array([float(x) for x in next(lines).strip().split()])
    # cell = cell.T

    # Read energy section
    line = next(lines).strip()
    if line != "Energy":
        raise ValueError("Expected 'Energy' section after cell data")

    # Read energy value
    energy = float(next(lines).strip())

    # Check for optional Scalars and OtherMatrices sections
    try:
        next_line = next(lines).strip()
    except StopIteration:
        next_line = None

    if next_line == "Scalars":
        num_scalars = int(next(lines).strip())
        for _ in range(num_scalars):
            next(lines)  # Skip scalars data
        try:
            next_line = next(lines).strip()
        except StopIteration:
            next_line = None

    if next_line == "OtherMatrices":
        other_matrix_dims = next(lines).strip().split()
        rows = int(other_matrix_dims[0])
        cols = int(other_matrix_dims[1])
        for _ in range(rows):
            next(lines)  # Skip matrix data

    # Create ASE Atoms object and return
    atoms = Atoms(positions=positions, cell=cell, pbc=True)
    atoms.wrap()
    atoms.info['energy'] = energy  # Store the energy in the ASE object info dictionary
    return atoms

def parse_configurations(
    filename: Union[str, Path], 
    step: int = 1, 
    read_last_only: bool = False
) -> List[Atoms]:
    """
    Parse configurations from a file, with an option to read only the last configuration.
    
    Parameters:
    - filename: The file to read configurations from.
    - step: Read every 'step'-th configuration (default is 1, which reads all).
    - read_last_only: If True, read only the last configuration without traversing the whole file.
    
    Returns:
    - configurations: A list of ASE Atoms objects for the parsed configurations.
    """
    configurations = []

    if read_last_only:
        # Read only the last configuration
        with open(filename, 'rb') as file:
            file.seek(0, 2)  # Move to the end of the file
            file_size = file.tell()
            buffer_size = 1024
            buffer = b""
            found_positions = False

            while file_size > 0 and not found_positions:
                read_size = min(buffer_size, file_size)
                file.seek(file_size - read_size)
                buffer = file.read(read_size) + buffer
                file_size -= read_size

                # Check if we found the "Positions" keyword
                if b"Positions" in buffer:
                    found_positions = True

            if not found_positions:
                raise ValueError("Could not find 'Positions' in the file")

            # Split the buffer into lines and ensure we start at "Positions"
            lines = buffer.decode('utf-8').splitlines()
            start_index = next(i for i, line in enumerate(lines) if line.strip() == "Positions")
            file_content = lines[start_index + 1:]  # Move past the "Positions" line

            return [_parse_single_configuration(file_content)]

    else:
        # Original behavior: read all configurations
        with open(filename, 'r') as file:
            lines = file.readlines()

        # Ensure alignment of configurations
        config_counter = 0
        
        i = 0
        while i < len(lines):
            if lines[i].strip() == "Positions":
                # Increment configuration counter
                config_counter += 1

                # Parse only if this configuration matches the step
                if (config_counter - 1) % step == 0:
                    # Collect the lines for a single configuration
                    config_start = i
                    i += 1  # Move to the next line
                    while i < len(lines) and lines[i].strip() != "Positions":
                        i += 1  # Advance until the next "Positions" or EOF
                    config = _parse_single_configuration(lines[config_start:i])
                    configurations.append(config)
                else:
                    # Skip lines until the next configuration
                    while i < len(lines) and lines[i].strip() != "Positions":
                        i += 1
            else:
                i += 1

    return configurations


def read_head_arguments(file_path: Union[Path, str]) -> Dict[str, str]:
    arguments = {}
    with open(file_path, 'r') as file:
        next(file) # skip first line
        for line in file:
            # Split line by whitespace to extract key-value pairs
            if ' ' in line:
                key, value = line.split(maxsplit=1)
                key, value = key.strip(), value.strip()
                
                # Stop if we've reached the section divider or a line without a key-value format
                if key == "Step":
                    break
                
                # Add the key-value pair to the dictionary
                arguments[key] = value

    return arguments


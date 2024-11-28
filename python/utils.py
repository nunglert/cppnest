from natsort import natsorted
import os
import re

def grep(path: str, expression: str, with_path: bool = True):
    """Function to extract information from the input file.

    Args:
        path: Path leading to the file in which should be searched.
        expression: String which should be used for match-testing.
        with_path: Switch to decide if the path to the file where the expression was found should be appended to the result as well.
    """
    results = []
    for file in os.listdir(path):
        if re.search(expression, file):
            if with_path:
                results.append(os.path.join(path, file))
            else:
                results.append(file)
    return natsorted(results)
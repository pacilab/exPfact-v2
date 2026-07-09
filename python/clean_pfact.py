"""
.pfact File Cleaner

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Clean .pfact files by removing lines whose residue ID is listed in an
    exclusion file. For each .pfact file in the current directory, any line
    whose first column matches an entry in 'none.dat' is dropped and the
    result saved with a .cpfact extension.

Inputs:
    All .pfact files in the current working directory, plus 'none.dat'
    (one excluded residue ID per line).

Outputs:
    One cleaned .cpfact file per input .pfact file, written alongside it.
"""

import os
from pathlib import Path


def load_exclusion_list(filepath: str = "none.dat") -> set:
    """
    Load excluded residue IDs from a file.

    Parameters
    ----------
    filepath : str
        Path to the file containing residue IDs to exclude.

    Returns
    -------
    Set[str]
        A set of string identifiers to be excluded.
    """
    try:
        with open(filepath, "r") as file:
            return {line.strip() for line in file if line.strip()}
    except FileNotFoundError:
        print(f"Error: '{filepath}' not found.")
        return set()


def clean_pfact_files(exclude_ids: set, directory: str = ".") -> None:
    """
    Clean .pfact files in the given directory by removing excluded IDs.

    Parameters
    ----------
    exclude_ids : set
        Set of string residue IDs to exclude.
    directory : str
        Directory containing .pfact files.
    """
    for pfact_path in Path(directory).glob("*.pfact"):
        output_path = pfact_path.with_suffix(".cpfact")

        with pfact_path.open("r") as fin, output_path.open("w") as fout:
            for line in fin:
                fields = line.strip().split()
                if fields and fields[0] not in exclude_ids:
                    fout.write(line)

        print(f"Cleaned: {pfact_path.name} → {output_path.name}")


if __name__ == "__main__":
    exclusion_set = load_exclusion_list("none.dat")
    clean_pfact_files(exclusion_set)

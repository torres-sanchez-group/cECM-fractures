"""Location of the data downloaded from the Zenodo data record.

Set CECM_DATA_DIR to the folder where the Zenodo archive was unpacked.
If it is not set, the folder `data/` at the root of this repository is used.
"""
import os

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.environ.get("CECM_DATA_DIR", os.path.join(REPO_DIR, "data"))


def data(*parts):
    """Return the path of a file or folder inside the data record."""
    path = os.path.join(DATA_DIR, *parts)
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} not found. Set CECM_DATA_DIR to the unpacked Zenodo data folder.")
    return path

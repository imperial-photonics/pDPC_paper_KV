import os
import pathlib
import re
import sys
from collections import defaultdict
from enum import IntEnum


class getFOVmode(IntEnum):
    """
    RAW_STACK: MM2 MDA stack saved raw data: raw_data_folder/prefix_MMStack_posLabel(_1/2/..).ome.tif
    RAW_SEPARATE: MM2 MDA seprately saved raw data: raw_data_folder/subDir_name/(*.tif & metadata.txt)
    PROC_CHANNEL: processed channel data: raw_data_folder/data_analysis/ChName/subDir_name.tif
    """

    RAW_STACK = 0
    RAW_SEPARATE = 1
    PROC_CHANNEL = 2


def collect_fileinfo(
    folder: os.PathLike | str | pathlib.Path,
    suffix: str,
    prefix_ending: str | None,
    use_same_indicator: bool,
    exclude_patterns: list[str] | None = None,
) -> defaultdict[str, list[str]]:
    """
    collect file info from a folder.

    The file names of all files corr. to one subDir_name should be in the format of
    prefix+subDir_name+same_indicator+suffix,

    Args:
        folder: folder to collect file info from
        suffix: suffix of the file names
        prefix_ending: ending of the prefix.
            prefix_ending is the ending of the prefix, e.g. "MMStack_" for MM2 MDA stack saved raw data.
            if prefix_ending is None, then no prefix is used.
            if prefix_ending is "", then the prefix is the common prefix of all file names.
            otherwise, the prefix is the common prefix of all file names before the first occurrence of prefix_ending.
        use_same_indicator: if True, try to find indicator for the same position in the form of "_<index>" for index > 0
            and "" for index = 0. if False, then the index is always 0 -- i.e. there is only one file for each subDir_name.
        exclude_patterns: list of patterns to exclude from the file names. if None, then no pattern is excluded.

    Returns: pos_all -- a dict of lists of file names for each position label (subDir_name)

    """

    pos_all = defaultdict(
        list[str]
    )  # initialize a dict of lists of file names for each position label (subDir_name)
    folder = pathlib.Path(folder)  # convert to pathlib.Path

    # check input
    assert folder.exists() and folder.is_dir(), (
        f"folder {folder} does not exist or is not a folder"
    )

    # collect file names with suffix
    fnames = [
        fname
        for fname in os.listdir(folder)
        if fname.endswith(suffix) and os.path.isfile(os.path.join(folder, fname))
    ]

    # find prefix
    prefix = ""
    if prefix_ending is not None:
        prefix = os.path.commonprefix(fnames)
        assert prefix_ending in prefix, (
            f"prefix {prefix} does not contain {prefix_ending}"
        )
        if prefix_ending != "":
            prefix = re.split(prefix_ending, prefix)[0] + prefix_ending

    # collect file names for each subDir_name
    for fname in fnames:
        potential_posLabel = fname.removesuffix(suffix).removeprefix(prefix)

        if not use_same_indicator:
            potential_index = []
        else:
            potential_index = re.findall(r"(.*)_(\d+)$", potential_posLabel)

        if not potential_index:
            actual_position = potential_posLabel
            actual_index = 0
        else:
            actual_position = potential_index[0][0]
            actual_index = int(potential_index[0][1])

        exclude_this_file = False
        if exclude_patterns is not None:
            for exclude_pattern in exclude_patterns:
                if re.search(exclude_pattern, actual_position):
                    exclude_this_file = True
                    break

        if not exclude_this_file:
            actual_position_label = re.sub(
                r"([\s\-.]*[\s\-.])", "_", actual_position
            )  # replace all spaces, dots, and dashes with underscores in the position label
            pos_all[actual_position_label].insert(actual_index, fname)

    return pos_all


def collect_subfolderinfo(
    folder: os.PathLike | str | pathlib.Path,
    pattern: str,
    exclude_patterns: list[str] | None = None,
) -> defaultdict[str, list[str]]:
    """
    collect info about all folders with the same name <pattern> within <folder>.

    Args:
        folder: folder to collect file info from
        pattern: pattern to match the sub folder names
        exclude_patterns: list of patterns to exclude from the folder names. if None, then no pattern is excluded.

    Returns: pos_all -- a dict of lists of sub folder names for each position label (subDir_name)

    """
    pos_all = defaultdict(list[str])
    folder = pathlib.Path(folder)  # convert to pathlib.Path

    # check input
    assert folder.exists() and folder.is_dir(), (
        f"folder {folder} does not exist or is not a folder"
    )

    # collect sub folder names with suffix
    for subDir_name in os.listdir(folder):
        if os.path.isdir(os.path.join(folder, subDir_name)) and re.search(
            pattern, subDir_name
        ):
            exclude_this_folder = False
            if exclude_patterns is not None:
                for exclude_pattern in exclude_patterns:
                    if re.search(exclude_pattern, subDir_name):
                        exclude_this_folder = True
                        break

            if not exclude_this_folder:
                subDir_name_label = re.sub(r"([\s\-.]*[\s\-.])", "_", subDir_name)
                pos_all[subDir_name_label] = [subDir_name]

    return pos_all


def getFOVs(
    folder: os.PathLike | str | pathlib.Path,
    mode: getFOVmode,
    exclude_patterns: list[str] | None = None,
    posLabels: list[str] | None = None,
    sanity_check: bool = False,
) -> dict[str, list[str]]:
    """
    get all FOVs w. subDir_name & file/folder names from a folder.
    Args:
        folder: folder to collect info from
        mode: mode to collect info
        exclude_patterns: patterns to exclude from the file/folder names
        posLabels: specific posLabels to collect info from. if None, then collect info from all posLabels.
        sanity_check: if True, only collect info from one subDir_name.

    Returns: pos_all -- a dict of lists of file/folder names for each position label (subDir_name)

    """
    # initialize
    pos_all = defaultdict(list[str])
    folder = pathlib.Path(folder)  # convert to pathlib.Path

    # check input
    assert folder.exists() and folder.is_dir(), (
        f"folder {folder} does not exist or is not a folder"
    )

    # collect posLabels and corr. names
    pos_all = defaultdict(list[str])
    if mode == getFOVmode.RAW_SEPARATE:
        pos_all = collect_subfolderinfo(
            folder, pattern=r"\d+$", exclude_patterns=exclude_patterns
        )
    elif mode == getFOVmode.RAW_STACK:
        pos_all = collect_fileinfo(
            folder,
            suffix=".ome.tif",
            prefix_ending="MMStack_",
            use_same_indicator=True,
            exclude_patterns=exclude_patterns,
        )
    elif mode == getFOVmode.PROC_CHANNEL:
        pos_all = collect_fileinfo(
            folder,
            suffix=".tif",
            prefix_ending=None,
            use_same_indicator=False,
            exclude_patterns=exclude_patterns,
        )

    # choose return what depending on input posLabels and sanity_check
    actual_read_FOVs = dict()
    if posLabels is not None:
        if pos_all and posLabels:
            for posLabel in posLabels:
                if posLabel in pos_all.keys():
                    actual_read_FOVs[posLabel] = pos_all.get(posLabel)
                    if sanity_check:
                        break
    else:
        actual_read_FOVs = (
            dict([pos_all.popitem()]) if (sanity_check and pos_all) else pos_all
        )

    return actual_read_FOVs


if __name__ == "__main__":
    if len(sys.argv) > 2:
        folder = sys.argv[1]
        mode = getFOVmode(int(sys.argv[2]))
    else:
        folder = "/path/to/your/data/folder"  # replace with your data folder path
        mode = getFOVmode.RAW_STACK  # replace with your raw data save mode

    FOVs = getFOVs(
        folder=folder,
        mode=mode,
        exclude_patterns=None,
        posLabels=None,
        sanity_check=False,
    )

    FOV_names = sorted(list(FOVs.keys()))
    for FOV_name in FOV_names:
        print(FOV_name)

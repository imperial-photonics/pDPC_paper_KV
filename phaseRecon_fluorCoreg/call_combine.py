import json
from time import time
import sys
import numpy as np

from timelapse_pipeline import *

if __name__ == "__main__":
    if len(sys.argv) > 1:
        debug = sys.argv[1] == "true"
        if debug:
            print(f"sys.argv: {len(sys.argv)}")
            for i, ele in enumerate(sys.argv):
                print(i, ele)
        else:
            assert (
                len(sys.argv) == 6
            ), f"Invalid number of arguments: sys.argv={sys.argv}"

            combine_Channels(
                data_analysis_dir=sys.argv[2],
                ChNames=sys.argv[3].split(" "),
                combine_ChName=sys.argv[4],
                filename=sys.argv[5],
            )
    else:
        pass

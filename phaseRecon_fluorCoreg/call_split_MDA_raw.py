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
                len(sys.argv) == 5
            ), f"Invalid number of arguments: sys.argv={sys.argv}"

            ChNames = split_MDA_Raw(
                raw_dir=sys.argv[2],
                posLabel=sys.argv[3],
                MDA_mode=MDA_save_mode(int(sys.argv[4])),
            )

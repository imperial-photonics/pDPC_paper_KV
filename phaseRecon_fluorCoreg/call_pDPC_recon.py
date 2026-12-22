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

            reconstruct_Phase(
                raw_path=sys.argv[2],
                sv_path=sys.argv[3],
                phaseRecon_params_filepath=sys.argv[4],
                chunk_num=int(sys.argv[5]),
            )

from timelapse_pipeline import *

if __name__ == "__main__":
    if len(sys.argv) > 1:
        debug = sys.argv[1] == "true"
        if debug:
            print(f"sys.argv: {len(sys.argv)}")
            for i, ele in enumerate(sys.argv):
                print(i, ele)
        else:
            assert len(sys.argv) == 8, (
                f"Invalid number of arguments: sys.argv={sys.argv}"
            )

            print("ismask?", sys.argv[7] == "true")

            coreg_Channels(
                raw_path=sys.argv[2],
                sv_dir=sys.argv[3],
                ChName_toreg=sys.argv[4],
                registration_info_filepath=sys.argv[5],
                chunk_num=int(sys.argv[6]),
                is_mask=sys.argv[7] == "true",
            )

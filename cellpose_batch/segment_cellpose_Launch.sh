#!/bin/bash
#
#  Created by Yuriy Alexandrov
#

# change as needed
CODEDIR=`pwd` 
CODEFILE=segment_cellpose_image.py

SRCDIR=/nemo/lab/sahaie/working/Karishma/LTTL/20230804_KV0602_LTTL2/20230804__1/mergedforseg

DSTDIR=/nemo/lab/sahaie/working/Karishma/LTTL/20230804_KV0602_LTTL2/20230804__1/mergedforseg/dia20_FT0.4_CPT0_cyto2

IMAGEFILEEXTENSION=.tif
MODE=DPC
MODELTYPE=cyto2
CELLPROB_THRESHOLD=0
FLOW_THRESHOLD=0.4
RESAMPLE=True
DIAMETER=23
GPU=True

ARGS="$CODEDIR:$CODEFILE:$SRCDIR:$DSTDIR:$IMAGEFILEEXTENSION:$MODE:$MODELTYPE:$CELLPROB_THRESHOLD:$FLOW_THRESHOLD:$RESAMPLE:$DIAMETER:$GPU"

echo "launching processing job for $IMAGEFILEEXTENSION"

echo $(sbatch $CODEDIR/segment_cellpose_Dispatch.slurm $ARGS)

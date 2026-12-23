#!/bin/bash
#
#  Created by Yuriy Alexandrov
#

CODEDIR=`pwd` 
CODEFILE=segment_cellpose_image.py

# Add path to source directory
SRCDIR=/

# Add path to destination directory
DSTDIR=/

IMAGEFILEEXTENSION=.tif

# Customise Cellpose parameters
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

#!/bin/sh
#  process.slurm
#  
#  Adapted by H. Liu from Yuriy Alexandrov's codes
#
## sed -i s/\\r//g process.slurm #------- fixes DOS end lines

#SBATCH --ntasks=1
#SBATCH --time=1:00:00 
#SBATCH --mem-per-cpu=64gb 
#SBATCH --partition=ncpu  
#SBATCH --mail-type=END,FAIL 

# important - always put here a number >= (number of your images)  
#SBATCH --array=1-24%20


#------------------------- set up environment --------------------------------------- 
. ~/.bashrc  # replacing all ml commands with conda init command below to avoid error 
 
conda activate cpu-env

export QT_QPA_PLATFORM=offscreen # to avoid error: qt.qpa.plugin: Could not load the Qt platform plugin "xcb" in "" even though it was found.


#------------------------- timelapse pipeline process --------------------------------------- 

# ------------ init code paths --------
code_dir="." 
getfov_codepath="${code_dir}/collect_posLabels.py" 
call_split_raw_codepath="${code_dir}/call_split_MDA_raw.py"
call_pDPC_recon_codepath="${code_dir}/call_pDPC_recon.py"
call_coreg_codepath="${code_dir}/call_coreg.py" 
call_combine_codepath="${code_dir}/call_combine.py"

# ------------ init params useful for all downstream pipelines ---------- 
main_data_dir="/path/to/main/data/folder" # change as needed
raw_dir="${main_data_dir}/MM_acq_prefix"  # change as needed
raw_mode=0 # getFOVMode Enum: raw_stack = 0, raw_separate = 1, (proc_channel = 2 -- normally not used for raw data) 
chunk_num=5 
debug="false" # "true" or "false"


# ------------ get poslabel from getFOVs or other approach ----------
poslabels=($(eval "python '${getfov_codepath}' '${raw_dir}' '${raw_mode}'"))  
posnum=${#poslabels[@]}
echo "Total FOV number: $posnum"
# echo ${poslabels[@]} # this will print all elements in the array 


# ----------- run main process codes --------------  
if [ $SLURM_ARRAY_TASK_ID -le $posnum ]; 
    then
        # --------------- get poslabel -------------- 
        index=$(($SLURM_ARRAY_TASK_ID - 1)) 
        poslabel=${poslabels[$index]}
        echo "${poslabel}"

        # --------------- run process steps --------------
        # # 1. split raw 
        # eval "python '${call_split_raw_codepath}' '${debug}' '${raw_dir}' '${poslabel}' '${raw_mode}'"  
 
        # # 2. phase recon 
        # pDPC_params_suffixes=("ideal" "cali") 

        # phase_rawchname="QPI_LH" 
        # phase_reconchname="reconstructedQPI_LH" 
        
        # phase_raw_path="${raw_dir}/data_analysis/${phase_rawchname}/${poslabel}.tif" 

        # for i in ${!pDPC_params_suffixes[@]}
        # do 
        #     pDPC_params_suffix=${pDPC_params_suffixes[$i]} 
        #     echo "Reconstructing pDPC using params: ${pDPC_params_suffix}"

        #     phase_recon_params_filepath="${main_data_dir}/pDPC_param_${pDPC_params_suffix}.json" 

        #     phase_sv_path="${raw_dir}/data_analysis/${phase_reconchname}_${pDPC_params_suffix}/${poslabel}.tif" 

        #     eval "python '${call_pDPC_recon_codepath}' '${debug}' \
        #         '${phase_raw_path}' '${phase_sv_path}'\
        #         '${phase_recon_params_filepath}' '${chunk_num}'"
        # done  
 

        # 3. coreg 
        registration_info_filepath="${main_data_dir}/registration_info_to_reconstructedQPI_LH_translated.json"

        ChNames_toreg=("mCherry_Trinoc" "CFPYFP_RH")  
        is_masks=("false" "false")

        for i in ${!ChNames_toreg[@]}
        # for i in {0..1} 
        do 
            ChName_toreg=${ChNames_toreg[$i]}
            is_mask=${is_masks[$i]}
            echo "Coreg: ${ChName_toreg} ${is_mask}"

            raw_path="${raw_dir}/data_analysis/${ChName_toreg}/${poslabel}.tif"
            sv_dir="${raw_dir}/data_analysis"

            eval "python '${call_coreg_codepath}' '${debug}' \
                '${raw_path}' '${sv_dir}'\
                '${ChName_toreg}' '${registration_info_filepath}'\
                '${chunk_num}' '${is_mask}'" 
        done  

        # 4. combine channels
        data_analysis_dir="${raw_dir}/data_analysis"
        ChNames="CoRegged_CFPYFP_RH_Left CoRegged_CFPYFP_RH_Right CoRegged_mCherry_Trinoc reconstructedQPI_LH_ideal"
        combine_ChName="Combined"
        filename="${poslabel}.tif"

        eval "python '${call_combine_codepath}' '${debug}' \
            '${data_analysis_dir}' '${ChNames}'\
            '${combine_ChName}' '${filename}'"

fi


# ------------------------------------------------------------------------------
conda deactivate

exit
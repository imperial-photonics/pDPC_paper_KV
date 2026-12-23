directory="/Users/valandk/Karishma/data/2024-04-12_KV_repeat/seg_160524/"

filelist = getFileList(directory);
for (i = 0; i < lengthOf(filelist); i++) {
    if (endsWith(filelist[i], "_segmented.tif")) {
        open(directory + File.separator + filelist[i]);
        run("Properties...", "channels=1 slices=1 frames=289 pixel_width=1.0000 pixel_height=1.0000 voxel_depth=1.0000");
        runMacro("/Users/valandk/Karishma/Scripts/newALM_scripts_for_Karishma/trackmate_script_with_labels_kv.py");
        close();
        print(filelist[i]+ " processed"); 
    } 
}
print("Done!");
function [selected_track_data] = process_HCA_trackmate_data_nosplits(path,mTL)
% Alix Le Marois Dec. 2022
% this script imports .xml track data produced by Trackmate (using
% xml2struct2), generates x,y,t track coordinates in a Matlab file using
% process_trackmate_data_simplified, then populates these xyt track
% coordinates with FRET, intensity and nuclear morphological values using
% make_HCA_tracks.
% 2025-01-28 Karishma Valand, added in argument to define minimum track length
files=dir(path);
min_track_length = mTL;

for i=1:size(files,1)
    if strfind(files(i).name, 'tracks.xml')
        files(i).name
        tracks=xml2struct2(files(i).name);
        tracks
        segmented_filename = strcat(extractBetween(files(i).name,1,"_tracks.xml"),"_segmented_props.mat");
        segmented_filename

        %segmented_filename = strcat(extractBetween(files(i).name,1,"_"),"_segmented_props.mat");        
        load(segmented_filename, 'im_segmented','nuclei_props');
                
        [selected_track_data] = process_trackmate_data_simplified(tracks,min_track_length);

        [selected_track_data] = make_HCA_tracks(im_segmented,nuclei_props,selected_track_data);
        
        save(strcat(extractBetween(files(i).name,1,"_tracks.xml"),"_trackmate_tracking.mat"),'selected_track_data');
    end
end

        
end

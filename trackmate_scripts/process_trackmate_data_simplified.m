function [selected_track_data] = process_trackmate_data_simplified(track_struct,min_track_length)
% Alix Le Marois - May 2018
% The Francis Crick Institute
% This function extracts Track Data as produced by ImageJ plugin TrackMate
% and exported as .xml file.

%% Pre-process input data and initialise variables
%simplify structure file
mytracks=track_struct.Tracks.particle;
nb_tracks=size(mytracks,2);

warning('off','all');

j=0;
%% Extract Spots
for i = 1:nb_tracks
    nb_timeframes = size(mytracks{i}.detection,2);
    if nb_timeframes>=min_track_length
        j=j+1;
        selected_track_data{j}.track_ID = i ; 
        selected_track_data{j}.track_data = table([],[],[],'VariableNames',{'xpos','ypos','tpos'});
        for t = 1:nb_timeframes               
            selected_track_data{j}.track_data.xpos(t) = str2double(mytracks{i}.detection{t}.Attributes.x)+1;
            selected_track_data{j}.track_data.ypos(t) = str2double(mytracks{i}.detection{t}.Attributes.y)+1;
            selected_track_data{j}.track_data.tpos(t) = str2double(mytracks{i}.detection{t}.Attributes.t)+1;
        end
    end
end


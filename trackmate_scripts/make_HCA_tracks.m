function [selected_tracks] = make_HCA_tracks(im_segmented,nuclei_props,selected_tracks)
% Alix Le Marois 2022
%This function uses tracking coordinates as produced by TrackMate and FRET
%cell-averaged data to produce FRET tracks
% Karishma Valand Sept 2023, edited to calculate track speed info using pixel size and interval time 
nb_tracks=size(selected_tracks,2)

for j=1:nb_tracks
    j
    track_length=height(selected_tracks{j}.track_data);
    
    for i=1:track_length
         y = min([round(selected_tracks{j}.track_data.ypos(i)), size(im_segmented, 1)]);
         x = min([round(selected_tracks{j}.track_data.xpos(i)), size(im_segmented, 2)]);
         cellnb=double(im_segmented(max([1, y]),max([1, x]),round(selected_tracks{j}.track_data.tpos(i))));       
        
        if cellnb && cellnb<65000;
            [i j cellnb];
            selected_tracks{1,j}.track_data.ROI_nb(i)=cellnb;
            selected_tracks{1,j}.track_data.cell_av_FRET(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.cell_av_FRET(cellnb);
            selected_tracks{1,j}.track_data.mRuby_CN_ratio_ring(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.mRuby_CN_ratio_ring(cellnb);
            selected_tracks{1,j}.track_data.CFP_av(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.CFP_av(cellnb);
            selected_tracks{1,j}.track_data.YFP_av(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.YFP_av(cellnb);
            selected_tracks{1,j}.track_data.CFP_std(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.CFP_std(cellnb);
            selected_tracks{1,j}.track_data.YFP_std(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.YFP_std(cellnb);
            selected_tracks{1,j}.track_data.INT_av(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.INT_av(cellnb);
            selected_tracks{1,j}.track_data.mRuby_nuc_int(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.mRuby_nuc_int(cellnb);
            selected_tracks{1,j}.track_data.mRuby_cyto_int(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.mRuby_cyto_int(cellnb);
            selected_tracks{1,j}.track_data.Area(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.Area(cellnb);
            selected_tracks{1,j}.track_data.MajorAxisLength(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.MajorAxisLength(cellnb);
            selected_tracks{1,j}.track_data.MinorAxisLength(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.MinorAxisLength(cellnb);
            selected_tracks{1,j}.track_data.Eccentricity(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.Eccentricity(cellnb);
            selected_tracks{1,j}.track_data.EquivDiameter(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.EquivDiameter(cellnb);
            selected_tracks{1,j}.track_data.Perimeter(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.Perimeter(cellnb);
            selected_tracks{1,j}.track_data.Aspect_Ratio(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.Aspect_Ratio(cellnb);
         
            % selected_tracks{1,j}.track_data.cell_av_FRET_scaled(i)=nuclei_props{round(selected_tracks{1,j}.track_data.tpos(i))}.cell_av_FRET_scaled(cellnb);
%             if i>5 && i<track_length-5 && selected_tracks{1,j}.track_data.source
%                 selected_tracks{1,j}.track_data.dFRET(i)=mean(selected_tracks{1,j}.track_data.cell_av_FRET(i-5):selected_tracks{1,j}.track_data.cell_av_FRET(i-1))-...
%                     mean(selected_tracks{1,j}.track_data.cell_av_FRET(i-1):selected_tracks{1,j}.track_data.cell_av_FRET(i+5));
%                 selected_tracks{1,j}.track_data.dArea(i)=mean(selected_tracks{1,j}.track_data.Area(i-5):selected_tracks{1,j}.track_data.Area(i-1))-...
%                     mean(selected_tracks{1,j}.track_data.Area(i-1):selected_tracks{1,j}.track_data.Area(i+5));
%                 selected_tracks{1,j}.track_data.dAspect_Ratio(i)=mean(selected_tracks{1,j}.track_data.Aspect_Ratio(i-5):selected_tracks{1,j}.track_data.Aspect_Ratio(i-1))-...
%                     mean(selected_tracks{1,j}.track_data.Aspect_Ratio(i-1):selected_tracks{1,j}.track_data.Aspect_Ratio(i+5));
%             end

%           adding in track speed info by calculating euclidean distance
%           then dividing by time interval
            if i>1
                selected_tracks{1,j}.track_data.EuDis(i)=...
                    sqrt(((selected_tracks{1,j}.track_data.xpos(i)-selected_tracks{1,j}.track_data.xpos(i-1))^2 + ...
                    (selected_tracks{1,j}.track_data.ypos(i)-selected_tracks{1,j}.track_data.ypos(i-1))^2))*0.65;
                selected_tracks{1,j}.track_data.Speed(i)=selected_tracks{1,j}.track_data.EuDis(i)/5;
            end

        else
            
            selected_tracks{1,j}.track_data.ROI_nb(i)=NaN;
            selected_tracks{1,j}.track_data.cell_av_FRET(i)=NaN;
            selected_track_data{1,j}.track_data.mRuby_CN_ratio_ring(i)=NaN;
            selected_tracks{1,j}.track_data.CFP_av(i)=NaN;
            selected_tracks{1,j}.track_data.YFP_av(i)=NaN;
            selected_tracks{1,j}.track_data.CFP_std(i)=NaN;
            selected_tracks{1,j}.track_data.YFP_std(i)=NaN;
            selected_tracks{1,j}.track_data.INT_av(i)=NaN;
            selected_tracks{1,j}.track_data.mRuby_nuc_int(i)=NaN;
            selected_tracks{1,j}.track_data.mRuby_cyto_int(i)=NaN;
            selected_tracks{1,j}.track_data.Area(i)=NaN;
            selected_tracks{1,j}.track_data.MajorAxisLength(i)=NaN;
            selected_tracks{1,j}.track_data.MinorAxisLength(i)=NaN;
            selected_tracks{1,j}.track_data.Eccentricity(i)=NaN;
            selected_tracks{1,j}.track_data.EquivDiameter(i)=NaN;
            selected_tracks{1,j}.track_data.Perimeter(i)=NaN;
            selected_tracks{1,j}.track_data.Aspect_Ratio(i)=NaN;
         %   selected_tracks{1,j}.track_data.cell_av_FRET_scaled(i)=NaN;

        end 
    end
    
    
end
end


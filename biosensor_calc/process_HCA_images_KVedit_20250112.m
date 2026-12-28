% Alix Le Marois (original script) and Karishma Valand (further edits)
% Script to analyse HCA images segmented with StarDist

% Currently only for FRET channels (not AKT biosensor) 
% -> CN calculations added 20210331

% 20210329 edited by Karishma Valand to include AKT biosensor from Alix's
% previous scripts

% 20220216 edited to add datasource argument, either HCA or LTTL as the
% microscopes have different data channel output ordering
% --- NEED TO ADD IN ARGUMENT IF doCN==1 => added 20220512
% 'j' argument also removed

% 20220509 edited for cellpose segmented data (from pDPC tests)

% 20220519 edited for 4channel (including DPC) data

% 20220828 phase without CN edited in - need to do properly at some point

% 20250113 NEW SECTION ADDED TO REMOVE CFP/YFP PIXEL VALUES 
% Argument added to choose to process a specific frame to process, add
% columns for matlabFrame and pythonFrame indexing, and saves as a csv

function [nuclei_props, cell_av_FRET_image] = process_HCA_images_KVedit_20250112(im_path, area_min, threshold, doCN, phase, datasource, start_frame, end_frame)

pwd

files=dir(im_path);

files 
% frame
start_frame
end_frame

for i=1:size(files,1)
    
    if strfind(files(i).name, '.ome.tif') % Be aware of tif/tiff
        
        % Initiallising channels
        image=bfopen(files(i).name);
        
        series=image{1,1};
        
        nb_xpix=size(series{1,1},1);
        nb_ypix=size(series{1,1},2);
        
        
%%% 20220519 ADDING IN PHASE ARGUMENT = 4CHANNEL IMAGE WHERE PHASE IS LAST %%%

        if phase==1
            nb_timeframes=length(series)/3;
            phase_raw=zeros(nb_xpix,nb_ypix,nb_timeframes);
            
        elseif doCN==1
            nb_timeframes=length(series)/3;
            CN_raw=zeros(nb_xpix,nb_ypix,nb_timeframes);
            CN_bgc=zeros(nb_xpix,nb_ypix,nb_timeframes);
            bg_CN=zeros(1,nb_timeframes);
            mRuby_CN_ratio_ring=zeros(nb_xpix,nb_ypix,nb_timeframes);
        
        else
            nb_timeframes=length(series)/2;
        
        end
        
        CFP_raw=zeros(nb_xpix,nb_ypix,nb_timeframes);
        YFP_raw=zeros(nb_xpix,nb_ypix,nb_timeframes);
   
        CFP_bgc=zeros(nb_xpix,nb_ypix,nb_timeframes);
        YFP_bgc=zeros(nb_xpix,nb_ypix,nb_timeframes);
        
        bg_CFP=zeros(1,nb_timeframes);
        bg_YFP=zeros(1,nb_timeframes);
        
        cell_av_FRET_image=zeros(nb_xpix,nb_ypix,nb_timeframes);
        mRuby_CN_ratio_ring_image=zeros(nb_xpix,nb_ypix,nb_timeframes);
        
        im_segmented=zeros(nb_xpix,nb_ypix,nb_timeframes);
        nuclei_props={};
        
        se=strel('disk',10,0); % creates a disk-shaped structuring element
        % Number can be made larger/smaller depending on how large it is
        % needed to be to exclude all/most non-background pixels especially
        % cytoplasmic signal from mRuby channel
        
        % Finding StarDist segmented masks 
% ************** NEED TO CHANGE NAMING TO GENERAL SEGMENTED MASKS **************
        
        segmented_name=strcat(extractBetween(files(i).name,1,'.ome.tif'),'_segmented.tif');
        stardist_output=bfopen(segmented_name{1,1});
        stardist_output=stardist_output{1,1};
        
        % Initialize master table for all frames
        all_frames_table = table();

        for t= start_frame:end_frame  %choose to process a specific frame

            %%% 20220519 ADDING IN PHASE ARGUMENT = 3CHANNEL IMAGE WHERE PHASE IS LAST %%%
            if phase==1
                phase_raw(:,:,t)=double(series{3*t,1});
                
                %CN_raw(:,:,t)=double(series{3*t-1,1});
                
                CFP_raw(:,:,t)=double(series{3*t-1,1});
                YFP_raw(:,:,t)=double(series{3*t-2,1});
              
           
            elseif doCN==1
                CN_raw(:,:,t)=double(series{3*t,1});
%                 CFP_mask_sat(:,:,t)=CFP_raw(:,:,t)>2.^bitdepth-1  %to find saturated pixels, double check the images from LTTLs to see if this is needed, else remove and remove subsequent arguments
                  % ******* PUT SATURATED PIXEL LINE BACK IN *******
                  
                if strcmp(datasource, 'HCA')
                    CFP_raw(:,:,t)=double(series{3*t-1,1});
                    YFP_raw(:,:,t)=double(series{3*t-2,1});
                elseif strcmp(datasource, 'LTTL')
                    CFP_raw(:,:,t)=double(series{3*t-2,1});
                    YFP_raw(:,:,t)=double(series{3*t-1,1});
                end
                    
%           If datasource is HCA then due to the ordering of the channels
%           the CFP channels are always in even numbers and YFP in odd
%           numbers (eg, YFP, CFP, YFP, CFP ...)
%                         1    2    3    4  ...
            elseif strcmp(datasource, 'HCA')
                CFP_raw(:,:,t)=double(series{2*t,1});
                YFP_raw(:,:,t)=double(series{2*t-1,1});
            
%           If datasource is LTTL then due to the ordering of the channels
%           the CFP channels are always in odd numbers and YFP in even
%           numbers (eg, CFP, YFP, CFP ...)
%                         1    2    3  ...    
            elseif strcmp(datasource, 'LTTL')
                CFP_raw(:,:,t)=double(series{2*t-1,1});
                YFP_raw(:,:,t)=double(series{2*t,1});
                
            end
           
%             minlabel=double(min(min(stardist_output{t,1}(stardist_output{t,1}>0))));
%             relabel=double(stardist_output{t,1})-minlabel+1;
%             relabel(relabel==-minlabel+1)=0;
%             im_segmented(:,:,t)=double(relabel);

            segmented = double(stardist_output{t,1});
                        labels = unique(segmented);
                        labels(labels == 0)=[];
                        new_label = 1
                        for l = 1:numel(labels);
                            label_mask = segmented == labels(l) ;
                            im_segmented(:,:,t) = im_segmented(:,:,t) + label_mask.*new_label;
                            new_label = new_label+1;
                        end

            bg_mask=~imdilate(im_segmented(:,:,t)>0,se); 


            CFP_bg=reshape(CFP_raw(:,:,t).*bg_mask,nb_xpix*nb_ypix,1);
            YFP_bg=reshape(YFP_raw(:,:,t).*bg_mask,nb_xpix*nb_ypix,1);
            bg_mask_reshaped=reshape(bg_mask,nb_xpix*nb_ypix,1);
            
            CFP_bg(bg_mask_reshaped==0)=[];
            YFP_bg(bg_mask_reshaped==0)=[];
            
            if doCN==1
                CN_bg=reshape(CN_raw(:,:,t).*bg_mask,nb_xpix*nb_ypix,1);
                CN_bg(CN_bg==0)=[]; % this is removing the pixels that equal 0 from the background mask
                CN_bg(CN_bg>150)=[]; % ***** THIS NUMBERS CHANGED FOR PDPC DATA = 250 *****
                % added a threshold here for pixel values greater than _ to
                % also be removed from background mask, choose a value that
                % we wouldn't expect background pixels to be above
       
            end
            
            bg_CFP(t)=mean(CFP_bg,'omitnan');
            bg_YFP(t)=mean(YFP_bg,'omitnan');
            if doCN==1
                bg_CN(t)=mean(CN_bg,'omitnan');
            end
           
            % Generating background corrected images
            CFP_bgc(:,:,t)=CFP_raw(:,:,t)-bg_CFP(t);
            YFP_bgc(:,:,t)=YFP_raw(:,:,t)-bg_YFP(t);
            if doCN==1
                CN_bgc(:,:,t)=CN_raw(:,:,t)-bg_CN(t);
            end
            
            
            % Creating data table
            nuclei_props{t}=regionprops('table',im_segmented(:,:,t),'Area','Centroid', 'Eccentricity','EquivDiameter' ,'MajorAxisLength','MinorAxisLength','Perimeter');
            nuclei_props{t}(nuclei_props{t}.Area==0,:)=[];
            nuclei_props{t}=table2array(nuclei_props{t});
            nuclei_props{t}=array2table(nuclei_props{t});
            
            if height(nuclei_props{t})>0
                nuclei_props{t}.Properties.VariableNames={'Area','Centroid_x','Centroid_y','MajorAxisLength','MinorAxisLength','Eccentricity','EquivDiameter','Perimeter'};
                nuclei_props{t}.Aspect_Ratio=nuclei_props{t}.MajorAxisLength./nuclei_props{t}.MinorAxisLength;
                nuclei_props{t}.ROI_number=linspace(1,height(nuclei_props{t}),height(nuclei_props{t}))';
                
            else
                nuclei_props{t}=NaN;
            end
            
            %% FRET RATIO computation
            if size(nuclei_props{t})>1
                % find CFP and YFP pixels - above background and non-saturated
                CFP_props=regionprops('table',im_segmented(:,:,t), CFP_bgc(:,:,t).*(CFP_bgc(:,:,t)>threshold),'PixelValues');
                CFP_props.Properties.VariableNames={'CFP_pixelvalues'};
                YFP_props=regionprops('table',im_segmented(:,:,t), YFP_bgc(:,:,t).*(YFP_bgc(:,:,t)>threshold),'PixelValues');
                YFP_props.Properties.VariableNames={'YFP_pixelvalues'};
                
                FRET_props=[CFP_props YFP_props];
                
                for k=1:height(FRET_props)
                    FRET_props.CFP_pixelvalues{k,1}(FRET_props.CFP_pixelvalues{k,1}==0)=[];
                    FRET_props.YFP_pixelvalues{k,1}(FRET_props.YFP_pixelvalues{k,1}==0)=[];
                    
                    if (~isempty(FRET_props.CFP_pixelvalues{k,1}) && ~isempty(FRET_props.YFP_pixelvalues{k,1}))
                        nuclei_props{t}.CFP_av(k)=mean(FRET_props.CFP_pixelvalues{k,1},'omitnan');
                        nuclei_props{t}.YFP_av(k)=mean(FRET_props.YFP_pixelvalues{k,1},'omitnan');
                        nuclei_props{t}.CFP_std(k)=std(FRET_props.CFP_pixelvalues{k,1},'omitnan');
                        nuclei_props{t}.YFP_std(k)=std(FRET_props.YFP_pixelvalues{k,1},'omitnan');
                    else
                        nuclei_props{t}.CFP_av(k)=NaN;
                        nuclei_props{t}.YFP_av(k)=NaN;
                        nuclei_props{t}.CFP_std(k)=NaN;
                        nuclei_props{t}.YFP_std(k)=NaN;
                    end
                end
                
                nuclei_props{t}.cell_av_FRET=nuclei_props{t}.YFP_av./nuclei_props{t}.CFP_av;
                nuclei_props{t}.INT_av=nuclei_props{t}.YFP_av+nuclei_props{t}.CFP_av;
                nuclei_props{t}.cell_av_FRET(nuclei_props{t}.Area<area_min)=NaN;
                nuclei_props{t}.cell_av_FRET(nuclei_props{t}.CFP_av<threshold)=NaN;
                nuclei_props{t}.cell_av_FRET(nuclei_props{t}.YFP_av<threshold)=NaN;
                nuclei_props{t}=[nuclei_props{t} FRET_props];
                
                % 12/01/2025 *Add new columns for MATLAB frame and 0-based Python frame indexing
                nuclei_props{t}.matlabFrame = t * ones(height(nuclei_props{t}), 1); % MATLAB frame index starting from 1
                nuclei_props{t}.pyFrame = (t-1) * ones(height(nuclei_props{t}), 1);   % Python 0-based frame index


                % 12/01/2025 **NEW SECTION TO REMOVE CFP/YFP PIXEL VALUES**
                % Remove 'CFP_pixelvalues' and 'YFP_pixelvalues' columns
                if ismember('CFP_pixelvalues', nuclei_props{t}.Properties.VariableNames)
                    nuclei_props{t} = removevars(nuclei_props{t}, "CFP_pixelvalues");
                end
                if ismember('YFP_pixelvalues', nuclei_props{t}.Properties.VariableNames)
                    nuclei_props{t} = removevars(nuclei_props{t}, "YFP_pixelvalues");
                end


                % Compute FRET image
                for n=1:height(nuclei_props{t})
                    %nuclei_props{t}.ROI_number(n)=im_segmented(round(nuclei_props{t}.Centroid_y(n)),round(nuclei_props{t}.Centroid_x(n)),t);
                    mask_segm=(im_segmented(:,:,t)==nuclei_props{t}.ROI_number(n));
                    if ~isnan(nuclei_props{t}.cell_av_FRET(n))
                        cell_av_FRET_image(:,:,t)=cell_av_FRET_image(:,:,t)+(mask_segm*nuclei_props{t}.cell_av_FRET(n));
                    end
                end
                
            end
                        
            %% CN RATIO computation
            if doCN==1
                
                % Create 3-pixel square around centroid
                centroid_mask=zeros(size(YFP_bgc(:,:,t)));
                core_size=2;
                im_size=size(YFP_bgc,1);
                
                for m=1:height(nuclei_props{t})
                    centroid_mask(max([round(nuclei_props{t}.Centroid_y(m))-core_size,1]):min([round(nuclei_props{t}.Centroid_y(m))+core_size im_size]),max([round(nuclei_props{t}.Centroid_x(m))-core_size,1]):min([round(nuclei_props{t}.Centroid_x(m))+core_size im_size]))=1;
                end
                
                % Dilate nuclei and create ring mask
                se_ring=strel('disk',2, 8);
                nuclei_dil_mask=imdilate(im_segmented(:,:,t),se_ring);
                nuclei_ring_mask=nuclei_dil_mask-im_segmented(:,:,t);
                
                cyto_props=regionprops('table',nuclei_ring_mask, CN_bgc(:,:,t).*(CN_bgc(:,:,t)>0),'PixelValues');
                cyto_props.Properties.VariableNames={'mRuby_cyto_int'};
                
                for p=1:height(cyto_props)
                        cyto_props.mRuby_cyto_int{p,1}(cyto_props.mRuby_cyto_int{p,1}==0)=[];
                    if ~isnan(cyto_props.mRuby_cyto_int{p,1})
                        nuclei_props{t}.mRuby_cyto_int(p)=mean(cyto_props.mRuby_cyto_int{p,1}(cyto_props.mRuby_cyto_int{p,1}>=median(cyto_props.mRuby_cyto_int{p,1})),'omitnan');
                        %nuclei_props.mRuby_cyto_int(i)=mean(cyto_props.mRuby_cyto_int{i,1},'omitnan');
                    else
                        nuclei_props{t}.mRuby_cyto_int(p)=NaN;
                    end
                end
                centroid_mask=centroid_mask(1:nb_xpix,1:nb_ypix);
                nuc_props=regionprops('table',im_segmented(:,:,t),CN_bgc(:,:,t).*centroid_mask.*(CN_bgc(:,:,t)>0),'PixelValues');
                nuc_props.Properties.VariableNames={'mRuby_nuc_int'};
                
                for q=1:height(nuc_props)
                    nuc_props.mRuby_nuc_int{q,1}(nuc_props.mRuby_nuc_int{q,1}==0)=[];
                    if ~isnan(nuc_props.mRuby_nuc_int{q,1})
                        nuclei_props{t}.mRuby_nuc_int(q)=mean(nuc_props.mRuby_nuc_int{q,1},'omitnan');
                    else
                        nuclei_props{t}.mRuby_nuc_int(q)=NaN;
                    end
                end
                
                % Compute CN ratio
                nuclei_props{t}.mRuby_CN_ratio_ring=nuclei_props{t}.mRuby_cyto_int./(nuclei_props{t}.mRuby_cyto_int+nuclei_props{t}.mRuby_nuc_int);
                
                % For CN ratio image
                for n=1:height(nuclei_props{t})
                    %nuclei_props{t}.ROI_number(n)=im_segmented(round(nuclei_props{t}.Centroid_y(n)),round(nuclei_props{t}.Centroid_x(n)),t);
                    mask_segm=(im_segmented(:,:,t)==nuclei_props{t}.ROI_number(n));
                    if ~isnan(nuclei_props{t}.mRuby_CN_ratio_ring(n))
                        mRuby_CN_ratio_ring_image(:,:,t)=mRuby_CN_ratio_ring_image(:,:,t)+(mask_segm*nuclei_props{t}.mRuby_CN_ratio_ring(n));
                    end
                end
                
                % Remove sub-threshold and sub-area nuclei
                nuclei_props{t}.mRuby_CN_ratio_ring(nuclei_props{t}.Area<area_min)=NaN;
                nuclei_props{t}.mRuby_CN_ratio_ring(nuclei_props{t}.mRuby_cyto_int+nuclei_props{t}.mRuby_nuc_int<threshold)=NaN;
            end
          
            pop_statistics.mean_FRET(t)=mean(nuclei_props{t}.cell_av_FRET,'omitnan');
            pop_statistics.std_FRET(t)=std(nuclei_props{t}.cell_av_FRET,'omitnan');
            pop_statistics.mean_YFP(t)=mean(nuclei_props{t}.YFP_av,'omitnan');
            pop_statistics.mean_CFP(t)=mean(nuclei_props{t}.CFP_av,'omitnan');
            pop_statistics.std_YFP(t)=std(nuclei_props{t}.YFP_av,'omitnan');
            pop_statistics.std_CFP(t)=std(nuclei_props{t}.CFP_av,'omitnan');
            pop_statistics.cellnumber(t)=height(nuclei_props{t});
            pop_statistics.bg_CFP(t)=bg_CFP(t);
            pop_statistics.bg_YFP(t)=bg_YFP(t);
%             if doCN==1
%                 pop_statistics.mean_CN(t)=mean(nuclei_props{t}.mRuby_CN_ratio_ring,'omitnan');
%                 pop_statistics.std_CN(t)=std(nuclei_props{t}.mRuby_CN_ratio_ring,'omitnan');
%                 pop_statistics.bg_CN(t)=bg_CN(t);
%             end

% Concatenate each frame's table into one master table
if istable(nuclei_props{t})
    all_frames_table = [all_frames_table; nuclei_props{t}];
end

        end
        % save(strcat(extractBetween(files(i).name,1,".ome.tiff"),"_segmented_props.mat"),'nuclei_props', 'cell_av_FRET_image', 'im_segmented');
%          save(strcat(extractBetween(files(i).name,1,".ome.tif"),"_fr122_segmented_props.mat"),'nuclei_props', 'cell_av_FRET_image', 'im_segmented','pop_statistics'); %'mRuby_CN_ratio_ring_image','-v7.3'
        % save(strcat(extractBetween(files(i).name,1,".ome.tif"),"_preprocess.mat"),'CFP_bgc','YFP_bgc'); %CN_bgc

        % 12/01/2025 **NEW SECTION to save the combined table as a single CSV file
        if istable(nuclei_props{t})
            % Filter the table for the specific frame
            filtered_frame_data = nuclei_props{t}(nuclei_props{t}.matlabFrame == t, :);


            % Save the filtered data as a CSV file
            % Save master table to CSV
            output_csv_filename = strcat(extractBetween(files(i).name,1,'.ome.tif'),'-np.csv');
            writetable(all_frames_table, output_csv_filename{1});

%             csv_filename = strcat(extractBetween(files(i).name, 1, ".ome.tif"), "_fr", num2str(t), "-np.csv");
%             writetable(filtered_frame_data, csv_filename);
        else
            % Attempt to convert nuclei_props to a table
            try
                % If nuclei_props is not a table, convert it to a table first
                nuclei_props_table = struct2table(nuclei_props{t});

                % Filter the table for the specific frame
                filtered_frame_data = nuclei_props_table(nuclei_props_table.matlabFrame == t, :);

                % Save the filtered data as a CSV file
                csv_filename = strcat(extractBetween(files(i).name, 1, ".ome.tif"), "_fr", num2str(t), "-np.csv");
                writetable(filtered_frame_data, csv_filename);
            catch ME
                error("nuclei_props is not a table and could not be converted: %s", ME.message);
            end
        end

    end

end

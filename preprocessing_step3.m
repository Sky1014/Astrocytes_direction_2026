clear all;close all;
addpath(fullfile(fileparts(mfilename('fullpath')), 'astro_functions'));
tic
folder_num = 1;
input_dir = 'F:\Data\Lightsheet\Astrocytes_direction\NB_data_release\fish_4\imaging\fish_4_registered\';
background = imread(fullfile(input_dir,'Background_1.tif'));  
motion_name = [input_dir, '\motion_tcourse.tif'];
frame_text = fileread(fullfile(input_dir, 'minANDmax.txt'));
maxframe_token = regexp(frame_text, 'maxframe\s*=\s*(\d+)', 'tokens', 'once');
ending_frame = str2double(maxframe_token{1});
 
fid = fopen(fullfile(input_dir, 'Stack_frequency.txt'), 'r');
frame_rate = round(str2double(fgetl(fid)), 1);
fclose(fid);

sample_len = round(frame_rate * 60 * 3);
corr_thre=0.7;
move_thre=1;
poolnumber=6;
adapting_frame = 1;
offset = adapting_frame - 1;
save(fullfile(input_dir,'offset'),'offset');

frame_name = [input_dir, '\frame_info.txt'];
fileID = fopen(frame_name,'w');
fprintf(fileID, '%6.2f  %6.2f',adapting_frame,ending_frame);
fclose(fileID);

    

    load(fullfile(input_dir,'cell_info.mat'));
    info = imfinfo([input_dir, '\ave.tif']);
    numberOfPages = length(info);
    for k = 1 : numberOfPages
          ave_stack(:,:,k)  = imread([input_dir, '\ave.tif'],k);
    end
  

    numcell=length(cell_info);
    dim=size(ave_stack);
    if length(dim)==2
        dim = [dim, 1];
    end

    cell_zlist=[cell_info.slice];

    zplane_list=min(cell_zlist):max(cell_zlist);


    outputName = [input_dir, '/Plane' num2str(1, '%.2d') '.stack'];
    dim2=read_LSstack_info_astrodir2026(outputName,dim(1:2));
    totlen=dim2(3);

    zplane_inds=struct;
    for i=zplane_list
        zplane_inds(i).cellinds=find(cell_zlist==i);
    end

    disp('Getting raw time course and applying low cut filter...');
    cell_resp=zeros(numcell,totlen,'single');

    cell_resp1_cells=cell(1,length(zplane_list));

   parpool(poolnumber);

    parfor zplane=zplane_list
        cellinds=zplane_inds(zplane).cellinds;  
        outputName = [input_dir, '\Plane' num2str(zplane, '%.2d') '.stack'];
        stack=read_LSstack_fast1_astrodir2026(outputName,dim);
        disp(['Getting time course of plane ',num2str(zplane)]);
        cellresp1=zeros(length(cellinds),totlen);
        cinfo=cell_info(cellinds);
        sliceinds=int64(0:(totlen-1))*int64(dim(1)*dim(2));

        for i=1:length(cellinds)    
            inds=cinfo(i).inds;
            tcourse=single(get_cell_tcourse_mex64_astrodir2026(stack,sliceinds,int64(inds)));
            cellresp1(i,:)=tcourse;
        end
        cell_resp1_cell{zplane}=cellresp1;

    end

    delete(gcp('nocreate'));

    for i=zplane_list
        cellinds=zplane_inds(i).cellinds;  
        cell_resp(cellinds,:)=cell_resp1_cell{i};
    end
    
    if ending_frame == 0
    cell_resp=cell_resp(:,adapting_frame:end);
    else
    cell_resp=cell_resp(:,adapting_frame:ending_frame);
    end
    cell_resp_dim=size(cell_resp);
    write_LSstack_fast_float_astrodir2026(fullfile(input_dir,'cell_resp.stackf'),cell_resp);
    save(fullfile(input_dir,'cell_resp_dim'),'cell_resp_dim');
    
    disp('low-cut timecourse of cells exponential fit....');
    tmp=sort(double(background(:)),'ascend');
    back_value=mean(tmp(1:round(length(tmp)/20)));
    
   
    
    totcell=size(cell_resp,1);
    totaltime=size(cell_resp,2);
    nrep=floor(totaltime/sample_len);
    baselines=zeros(totcell,nrep);


    bottomlen=round(sample_len/5);

    if nrep > 1
        for j=1:nrep
            tmp=cell_resp(:,(j-1)*sample_len+(1:sample_len));    
            tmp=sort(tmp,2);  
            baselines(:,j)=mean(tmp(:,1:bottomlen), 2)-back_value;
        end

        baselines(baselines<0) = 0;
    
        fitbaseline=log(baselines./repmat(mean(baselines(:,1:2),2),[1 nrep]));
        xs=round(sample_len/2)+(0:sample_len:((nrep-1)*sample_len));
    else
        tmp=cell_resp;    
        tmp=sort(tmp,2);  
        baselines = mean(tmp(:,1:bottomlen), 2)-back_value;

        baselines(baselines<0) = 0;
    
        fitbaseline=log(baselines./repmat(mean(baselines(:,1:2),2),1));
    end


    baseline2=zeros(totcell,totaltime);
    baseline3 = zeros(totcell,totaltime);

    cs=zeros(totcell,1);
    for i=1:totcell
        cf=polyfit(xs,fitbaseline(i,:),1);
        cs(i)=cf(1);
        baseline2(i,:)=exp(cf(1)*(1:totaltime))*mean(baselines(i,1:2));
        
    end

    cell_resp2=(cell_resp-back_value)./baseline2;
    

    cell_resp_dim=size(cell_resp2);
    disp('detrending....');
    cell_resp2(~isfinite(cell_resp2)) = 0;
    cell_resp_old= cell_resp2;
    CR = zeros(size(cell_resp2));
    tmax=size(cell_resp2,2);
    ncells=size(cell_resp2,1);
    poolnumber = 40;
   parpool(poolnumber);
   
    parfor i=1:ncells
        CR(i,:) = cell_resp2(i,:) ./ rolling_percentile_filter_astrodir2026(cell_resp2(i,:),600,15);
    end
    cell_resp2 = single(CR);
    toc
    
    

    disp('Removing deformed cells....');
    cell_resp_dim=size(cell_resp2);
    
    
    save(fullfile(input_dir,'cell_resp_dim_processed'),'cell_resp_dim');
    write_LSstack_fast_float_astrodir2026(fullfile(input_dir,'cell_resp_processed.stackf'),cell_resp2);
    save(fullfile(input_dir,'cell_info_processed.mat'),'cell_info');
    
    delete(gcp('nocreate'));
toc

disp(strcat('Finish: ',input_dir));
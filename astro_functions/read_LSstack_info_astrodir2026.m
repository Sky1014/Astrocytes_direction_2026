function dim=read_LSstack_info_astrodir2026(fpath,imsize)
%% reads whole stack

info=dir(fpath);
if (isempty(info))
    error('File Does not exist');
end


dim=read_LSstack_info_mex64_astrodir2026(fpath,int32(imsize));



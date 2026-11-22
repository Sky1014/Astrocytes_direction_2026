function dim=read_LSstack_size_astrodir2026(fpath)
%% reads whole stack

info=dir(fpath);
if (isempty(info))
    error('File Does not exist');
end

dim=read_LSstack_size_mex_astrodir2026(fpath);



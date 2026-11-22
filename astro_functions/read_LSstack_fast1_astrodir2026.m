function [stack,dim]=read_LSstack_fast1_astrodir2026(fpath,imsize)
%% reads whole stack

info=dir(fpath);
if (isempty(info))
    error('File Does not exist');
end


[stack,dim]=read_LSstack_fast1_mex64_astrodir2026(fpath,int32(imsize));


stack=reshape(stack,dim);

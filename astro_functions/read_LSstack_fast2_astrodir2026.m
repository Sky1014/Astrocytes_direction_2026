function [stack,dim]=read_LSstack_fast2_astrodir2026(fpath,imsize,range)


info=dir(fpath);
if (isempty(info))
    error('File Does not exist');
end


[stack,dim]=read_LSstack_fast2_mex64_astrodir2026(fpath,int32(imsize),int32(range));


stack=reshape(stack,dim);

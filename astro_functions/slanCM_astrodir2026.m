function colorList=slanCM_astrodir2026(type,num)
% Adapted from slanCM (200 colormaps) by Zhaoxu Liu (slandarer).
% Copyright (c) 2022, Zhaoxu Liu. All rights reserved.
% https://www.mathworks.com/matlabcentral/fileexchange/120088-200-colormaps
% Renamed to avoid name conflicts with existing slanCM functions on the MATLAB path.
% The bundled slanCM_Data.mat is loaded from this function's directory.
% See LICENSE-slanCM.txt for the original license terms.

if nargin<2
    num=256;
end
if nargin<1
    type='';
end

slanCM_Data=load(fullfile(fileparts(mfilename('fullpath')), 'slanCM_Data.mat'));
CList_Data=[slanCM_Data.slandarerCM(:).Colors];

if isnumeric(type)
    Cmap=CList_Data{type};
else
    Cpos=strcmpi(type,slanCM_Data.fullNames);
    Cmap=CList_Data{Cpos};
end

Ci=1:256;Cq=linspace(1,256,num);
colorList=[interp1(Ci,Cmap(:,1),Cq,'linear')',...
           interp1(Ci,Cmap(:,2),Cq,'linear')',...
           interp1(Ci,Cmap(:,3),Cq,'linear')'];
end

function data = RemoveChannels(data, I)
% RemoveChannels - Deprecated: may be removed in future updates.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('RemoveChannels has been deprecated. May be removed in future updates.');
% 
% y = RemoveChannels(x,I);
% Eliminate unwanted channels
%
% inputs:
% x: matrix of input data. Smaller dimension is considered as channels
% I: vector of unwanted channels
%
% output:
% y: matrix of wanted channels, rearranged in the form of: channels x samples
%
% Open Source ECG Toolbox, version 2.0, May 2009
% Reza Sameni, 2009
% Shiraz University, Shiraz, Iran

if(size(data,1)>size(data,2))
    data = data';
end

% this is definitely not the best way to solve this problem!
I_ = [];
for i = 1:size(data,1)
    if(isempty(find(I==i)))
        I_ = [I_ i];
    end
end

data = data(I_,:);

function [R0,Y4,Y]=run_processor(X,method,model)
% X: full prepared 128-channel, 250 Hz EEG in the original native amplitude scale.
if nargin<3,a=load(fullfile(fileparts(mfilename('fullpath')),'inference_model.mat'),'model');model=a.model;end
assert(size(X,1)==128 && isa(X,'double') && all(isfinite(X(:))) && any(strcmp(method,{'A','B'})));
fs=250;[D,U]=ser.v3_candidate(X,model.parent.parent,method);ctl=model.parent.(['controller' method]);pack=ser.v4_pack(X,D,U,fs);C=ser.v4_correction(pack,ctl,ctl.floor);
Y4=double(single(X-ctl.gain*C));R0=recovery_terminal(X,Y4,model.(['controller' method]),fs,'original');Y=Y4-R0;
end

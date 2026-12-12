function [R_eye,info]=recovery_terminal(X,Y4,controller,fs,variant)
%RECOVERY_TERMINAL Original overlap-add/gates with a selectable candidate.
% Internal R_eye is retained directly; do not obtain it by subtracting two
% rounded single-precision outputs. All output arrays are native double.
if nargin<5,variant='original';end
assert(strcmp(variant,'original'));candidate=@ser.ocular_candidate;
Y4=double(Y4);X=double(X);info.weight=zeros(size(Y4));info.activeFraction=0;
R_eye=zeros(size(Y4));
if ~controller.accepted,return;end
width=round(4*fs);hop=round(2*fs);C=zeros(size(Y4));total=zeros(1,size(Y4,2));
for first=1:hop:size(Y4,2)
    last=min(size(Y4,2),first+width-1);ix=first:last;if numel(ix)<fs,continue;end
    parentChange=norm(X(:,ix)-Y4(:,ix),'fro')/max(norm(X(:,ix),'fro'),eps);
    active=false;D=zeros(size(Y4(:,ix)));
    if parentChange<=controller.parentAllowance
        [D,q]=candidate(Y4(:,ix),fs);
        active=q.score>=controller.score && q.peakZ>=controller.peak && ser.ocular_polarity(D,Y4(:,ix))>=controller.polarity;
    end
    taper=.05+.95*sin(linspace(0,pi,numel(ix))).^2;
    if active,C(:,ix)=C(:,ix)+controller.gain*D.*taper;info.weight(:,ix)=max(info.weight(:,ix),controller.gain);end
    total(ix)=total(ix)+taper;if last==size(Y4,2),break;end
end
R_eye=C./max(total,eps);info.activeFraction=mean(info.weight(:)>0);
end

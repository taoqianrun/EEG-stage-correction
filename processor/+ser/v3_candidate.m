function [D,U]=v3_candidate(X,model,route)
%V3_CANDIDATE Physical-unit correction, retaining independent A/B cores.
  U=[];
  if strcmp(route,'A')
    % Single-reference sparse estimate avoids averaging away reconstruction.
    % Bootstrap spread remains an uncertainty feature, never a probability.
    [~,spread,A]=ser.candidate(X,model);
    Z=(double(X)-model.center)./model.scale;
    regions=ser.detect_candidates(Z,model); support=zeros(1,size(X,2));
    for k=1:size(regions,1)
      idx=regions(k,1):regions(k,2); taper=ones(1,numel(idx));
      edge=min(round(model.fs*model.config.gateTaperSec),floor(numel(idx)/2));
      if edge>0
        ramp=sin(linspace(0,pi/2,edge)).^2;
        taper(1:edge)=ramp; taper(end-edge+1:end)=fliplr(ramp);
      end
      support(idx)=taper;
    end
    D=model.scale.*A.*support; U=model.scale.*spread;
  elseif strcmp(route,'B')
    D=double(X)-ser.apply_b_local(X,model);
  else
    error('SER:V3Route','Route must be A or B.');
  end
end

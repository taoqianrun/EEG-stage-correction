function regions = detect_candidates(Z,model)
%DETECT_CANDIDATES Cheap high-amplitude/derivative prescreen, before any solver.
% Candidate != confirmed artifact. Normal large rhythms can enter this stage.
  cfg = model.config;
  large = abs(Z)>cfg.triggerAmplitudeZ;
  derivative = [zeros(size(Z,1),1),abs(diff(Z,1,2))./model.derivativeScale];
  flagged = any(large | derivative>cfg.triggerDerivativeZ,1);
  context = round(cfg.candidateContextSec*model.fs);
  flagged = movmax(double(flagged),[context context])>0;
  edges = diff([false flagged false]);
  regions = [find(edges==1).',find(edges==-1).'-1];
end

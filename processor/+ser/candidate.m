function [candidate, uncertainty, baseline] = candidate(X, model)
%CANDIDATE Generate an artifact estimate without looking at any test labels.
  Z = (double(X)-model.center)./model.scale;
  cfg = model.config;
  baseline = [];
  if nargout>2, baseline = ser.solve_sparse(Z,model.Q,cfg,model.groupSamples); end
  candidate = zeros(size(Z)); sumSquares = zeros(size(Z));
  count = size(model.ensembleQ,3);
  regions = ser.detect_candidates(Z,model);
  for r = 1:size(regions,1)
    idx = regions(r,1):regions(r,2);
    localMean = zeros(size(Z,1),numel(idx)); localSquares = localMean;
    for e = 1:count
      estimate = ser.solve_sparse(Z(:,idx),model.ensembleQ(:,:,e),cfg,model.groupSamples);
      difference = estimate-localMean;
      localMean = localMean+difference/e;
      localSquares = localSquares+difference.*(estimate-localMean);
    end
    % Fade the solver's region edges rather than splice discontinuous estimates.
    edge = min(round(cfg.gateTaperSec*model.fs),floor(numel(idx)/2));
    taper = ones(1,numel(idx));
    if edge>0
      ramp = sin(linspace(0,pi/2,edge)).^2;
      taper(1:edge) = ramp; taper(end-edge+1:end) = fliplr(ramp);
    end
    candidate(:,idx) = localMean.*taper;
    sumSquares(:,idx) = localSquares.*taper.^2;
  end
  uncertainty = sqrt(max(sumSquares/max(count-1,1),0));
end

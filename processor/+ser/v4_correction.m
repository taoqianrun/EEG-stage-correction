function [C,info]=v4_correction(pack,controller,floorValue)
%V4_CORRECTION Bandwise gated subtraction; no teacher or labels in inference.
  C=zeros(pack.base.channels,pack.base.samples); active=zeros(size(C));
  for j=1:3
    if isfield(pack,'prediction'), prediction=pack.prediction{j};
    else, prediction=predict(controller.learners{j},pack.F{j}); end
    fraction=max(0,min(1,(prediction-floorValue)/max(1-floorValue,eps)));
    fraction(pack.energy{j}<1e-5)=0;
    weight=ser.v3_weight_map(fraction,pack.base);
    C=C+pack.bands(:,:,j).*weight; active=max(active,weight);
  end
  info.activeWeight=active; info.activeFraction=mean(active(:)>0);
end

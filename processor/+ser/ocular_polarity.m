function value=ocular_polarity(D,Y)
%OCULAR_POLARITY Polarity coherence heuristic, without assumed sensor labels.
  [~,index]=max(sum(double(D).^2,1)); scale=1.4826*median(abs(double(Y)-median(double(Y),2)),2);
  scale=max(scale,max(1e-6,median(scale)*.01)); a=double(D(:,index))./scale;
  value=abs(sum(a))/max(sum(abs(a)),eps);
end

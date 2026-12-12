function Y=apply_b_local(X,model)
%APPLY_B_LOCAL Independent B2; does not use A2's ensemble or learned gate.
  Z=single((double(X)-model.center)./model.scale); n=size(Z,2);
  padded=ceil(n/model.groupSamples)*model.groupSamples; Z(:,n+1:padded)=0;
  A=ser.unfold_local_forward(Z,single(model.Q),model.networkLocal.parameters,model.groupSamples);
  Y=double(X)-model.scale.*double(A(:,1:n));
end

function A = unfold_local_forward(Z,Q,p,g)
%UNFOLD_LOCAL_FORWARD B2 learns local amplitude-adaptive proximal thresholds.
% Q, sparse-group proximal structure and bounded steps retain interpretation.
  c=size(Z,1); n=size(Z,2); b=size(Z,3); A=Z*0;
  R=reshape(Q*reshape(Z,c,[]),size(Z));
  groupEnergy=sqrt(mean(reshape(R.^2,c,g,n/g,b),2)+1e-6);
  local=min(groupEnergy,6);
  for k=1:numel(p.logLambda1)
    step=1/(1+exp(-p.stepLogit(k)));
    strength=2/(1+exp(-p.adaptLogit(k)));
    divisor=1+strength*local;
    gradient=reshape(Q*reshape(Z-A,c,[]),size(Z));
    V=reshape(A+step*gradient,c,g,n/g,b);
    V=sign(V).*max(abs(V)-step*exp(p.logLambda1(k))./divisor,0);
    radius=sqrt(sum(V.^2,2)+1e-12);
    V=V.*max(1-step*exp(p.logLambdaGroup(k))./(divisor.*radius),0);
    A=reshape(V,c,n,b);
  end
end

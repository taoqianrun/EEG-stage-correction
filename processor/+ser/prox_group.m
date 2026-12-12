function A = prox_group(V, lambda1, lambdaGroup, groupSamples)
%PROX_GROUP Exact sparse-group proximal map for disjoint temporal groups.
% Input may be numeric or unformatted dlarray [channels x samples x batch].
  c = size(V,1); n = size(V,2); batches = size(V,3);
  if mod(n,groupSamples) ~= 0
    error('SER:GroupPadding', 'Pad time length to a multiple of groupSamples.');
  end
  A = sign(V).*max(abs(V)-lambda1,0);
  G = reshape(A,c,groupSamples,n/groupSamples,batches);
  radius = sqrt(sum(G.^2,2)+1e-12);
  G = G.*max(1-lambdaGroup./radius,0);
  A = reshape(G,c,n,batches);
end

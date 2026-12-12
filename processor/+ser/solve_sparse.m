function A = solve_sparse(Z, Q, cfg, groupSamples)
%SOLVE_SPARSE Proximal gradient for 0.5*tr((Z-A)'*Q*(Z-A))
% + lambda1*||A||_1 + lambdaGroup*sum_g||A_g||_2.
% Q is positive definite with spectral norm <=1; step is in (0,1].
  n = size(Z,2); padded = ceil(n/groupSamples)*groupSamples;
  Z(:,n+1:padded) = 0;
  A = zeros(size(Z));
  for k = 1:cfg.iterations
    next = ser.prox_group(A+cfg.step*Q*(Z-A), ...
      cfg.step*cfg.lambda1,cfg.step*cfg.lambdaGroup,groupSamples);
    if norm(next-A,'fro') < 1e-6*max(1,norm(A,'fro'))
      A = next; break;
    end
    A = next;
  end
  A = A(:,1:n);
end

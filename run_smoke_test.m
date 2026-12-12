function run_smoke_test()
%RUN_SMOKE_TEST Check both frozen methods using a synthetic 16 s input.
% No participant recordings are read or written. No parameters are fitted.
root = fileparts(mfilename('fullpath'));
oldpath = path;
oldrng = rng;
restorePath = onCleanup(@() path(oldpath));
restoreRng = onCleanup(@() rng(oldrng));
addpath(fullfile(root,'processor'),'-begin');
rng(1024,'twister');
fs = 250;
t = (0:16*fs-1)/fs;
raw = 2*randn(128,numel(t)) + (1:128)'/32.*sin(2*pi*10*t);
w = zeros(128,1);
w([8 25 125 126 127 128]) = [1;1;-.7;-.8;-.8;.7];
raw = raw + 130*w*(exp(-((t-5.2)/.10).^2)-.7*exp(-((t-10.1)/.16).^2));
cfg = struct('bandHz',[0.1 45],'notchHz',50,'averageReference',false);
X = ser.preprocess(raw,fs,cfg);
for method='AB'
    [R0,Y4,Y] = run_processor(X,method);
    assert(isequal(size(X),size(R0),size(Y4),size(Y)));
    assert(all(isfinite(R0(:))) && all(isfinite(Y4(:))) && all(isfinite(Y(:))));
    P = X-Y4;
    T = X-Y;
    err = norm(T-P-R0,'fro')/max(1,norm(T,'fro'));
    assert(err < 1e-10,'Stage identity failed.');
    assert(norm(P,'fro')>0,'The synthetic recording did not exercise the upstream stage.');
    fprintf('Method %c passed. Input %d x %d. Relative stage identity error %.3g.\n', ...
        method,size(X,1),size(X,2),err);
end
fprintf('Synthetic inference check completed. This check does not assess diagnostic performance.\n');
end


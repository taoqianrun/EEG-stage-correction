function check_terminal_increment(packageRoot)
% CHECK_TERMINAL_INCREMENT  Synthetic regression check for the frozen A/B package.
% Run next to run_smoke_test.m, or provide the extracted repository root.
% Exercises both gate states without changing the released parameters.
% This is a software test. The pulse has no assumed physiological origin.
if nargin < 1, packageRoot = fileparts(mfilename('fullpath')); end
processor = fullfile(packageRoot,'processor');
assert(isfile(fullfile(processor,'inference_model.mat')), ...
    'Provide the repository root containing processor/inference_model.mat.');
p = path;
s = rng;
restorePath = onCleanup(@() path(p));
restoreRng = onCleanup(@() rng(s));
addpath(processor,'-begin');
assert(strcmpi(which('run_processor'),fullfile(processor,'run_processor.m')), ...
    'A different copy of run_processor is active.');
f = load(fullfile(processor,'inference_model.mat'),'model');
fs = 250;
cfg = struct('bandHz',[0.1 45],'notchHz',50,'averageReference',false);
t = (0:fs*8-1)/fs;
rng(731,'twister');
noise = 5*randn(128,numel(t));
map = [linspace(1,.6,50),linspace(.5,.05,78)]';
for probe = 1:2
    if probe==1
        pulse = 30*exp(-.5*((t-1.9)/.12).^2);
    else
        pulse = 75*exp(-.5*((t-1.9)/.08).^2);
    end
    X = ser.preprocess(noise+map*pulse,fs,cfg);
    for method = 'AB'
        [R0,Y4,Y] = run_processor(X,method,f.model);
        assert(isequal(size(X),size(Y4),size(R0),size(Y)));
        assert(all(isfinite(R0(:))) && all(isfinite(Y4(:))) && all(isfinite(Y(:))));
        P = X-Y4;
        T = X-Y;
        e = norm(T-P-R0,'fro')/max(1,norm(T,'fro'));
        assert(e < 1e-10,'Stage identity failed.');
        if probe==1
            assert(~any(R0(:)) && isequal(Y,Y4),'Reference weak pulse was unexpectedly accepted.');
        else
            assert(norm(P,'fro')>1 && norm(R0,'fro')>1 && norm(Y-Y4,'fro')>1, ...
                'Strong pulse failed to trigger an upstream and a terminal change.');
            assert(norm(R0(:,1:1000),'fro')>1,'No response in the pulse window.');
        end
        fprintf('Probe %d Method %c. P norm %.8g, R0 norm %.8g, T-P-R0 relative error %.3g.\n', ...
            probe,method,norm(P,'fro'),norm(R0,'fro'),e);
    end
end
fprintf('Synthetic checks of the inactive and active terminal fit passed.\n');
end

function [features,terms] = run_synthetic_record()
%RUN_SYNTHETIC_RECORD Optional full-length integration test, one simulated record.
% The pulses test code paths only. No human EEG or diagnosis is used.
s = rng;
restoreRng = onCleanup(@() rng(s));
rng(731,'twister');
fs = 250;
t = (0:260*fs-1)/fs;
noise = 5*randn(128,numel(t));
map = [linspace(1,.6,50),linspace(.5,.05,78)]';
pulse = zeros(size(t));
for center = 49.9:24:241.9
    pulse = pulse + 75*exp(-0.5*((t-center)/.08).^2);
end
raw128 = noise+map*pulse;
[features,terms] = measure_record(raw128,fs,"SYN001","SYN001",[]);
assert(height(features)==1 && height(terms)==4);
assert(features.old_power>0 && features.old_slope>0);
assert(all(terms.events==terms.events(1)) && terms.events(1)>=5);
assert(all(isfinite(terms{:,4:10}),'all'));
assert(all(abs(terms.P+terms.R0+terms.cross-terms.total)<1e-9));
assert(all(abs(terms.total-terms.P-terms.net)<1e-9));
fprintf('SYNTHETIC ONLY. One full record, %d candidate peaks, four paired rows.\n',terms.events(1));
disp(features);
disp(terms);
end

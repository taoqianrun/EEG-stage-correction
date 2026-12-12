function [rows, eventSamples, shifts, ordinary] = stage_events(X, Y4, R0, badChannels, code)
% X, Y4 and R0: matching 128 x 55000 arrays for [40,260) seconds.
% code is the integer part of the anonymous study code, used for the control seed.
% Rows are time-shift and ordinary-background comparisons, respectively.
validateattributes(code, {'numeric'}, {'scalar','integer','positive'});
for array = {X,Y4,R0}
    validateattributes(array{1}, {'numeric'}, {'size',[128 55000],'finite','real'});
end
X = double(X);
Y4 = double(Y4);
R0 = double(R0);
pairs = [128 125; 25 127; 8 126];
good = setdiff(1:128,badChannels);
scalp = setdiff(good,pairs(:));
assert(~isempty(scalp),'No eligible scalp channels.');
eligible = all(ismember(pairs,good),2);
[b,a] = butter(4,[0.5 8]/125);
peakScore = zeros(1,size(X,2));
for k = find(eligible)'
    y = filtfilt(b,a,(X(pairs(k,1),:) - X(pairs(k,2),:))');
    y = y-median(y);
    scale = 1.4826*median(abs(y));
    if scale>0
        peakScore = max(peakScore,abs(y/scale)');
    end
end
peaks = find(peakScore(2:end-1)>=peakScore(1:end-2) & ...
    peakScore(2:end-1)>peakScore(3:end) & peakScore(2:end-1)>=4)+1;
centers = 1064:53937;
peaks = peaks(peaks>=centers(1) & peaks<=centers(end));
[~,order] = sort(peakScore(peaks),'descend');
eventSamples = [];
for sample = peaks(order)
    if all(abs(eventSamples-sample)>=round(0.75*250))
        eventSamples(end+1) = sample; %#ok<AGROW>
    end
end
eventSamples = sort(eventSamples);
n = numel(eventSamples);
assert(n>=5,'The recording does not meet the five-event eligibility criterion.');
state = rng;
restoreRng = onCleanup(@()rng(state));
rng(20261113+code,'twister');
valid = true(size(centers));
for t = eventSamples
    valid = valid & abs(centers-t)>250;
end
pool = centers(valid);
L = numel(centers);
offsets = randi([1250 L-1250],200,1);
shifts = mod(eventSamples-centers(1)+offsets,L)+centers(1);
ordinary = zeros(200,n);
for i = 1:200
    ordinary(i,:) = pool(randperm(numel(pool),n));
end

P = X(scalp,:) - Y4(scalp,:);
R = R0(scalp,:);
% Evaluate the cross-product directly instead of inferring it by subtraction.
energy = [mean(P.^2,1); mean(R.^2,1); 2*mean(P.*R,1); mean((P+R).^2,1)];
background = mean(energy(:,1001:54000),2);
assert(background(4)>0,'Total correction energy must be positive.');
local = movmean(energy,[62 62],2);
observed = mean(local(:,eventSamples),2);
controlSamples = {shifts,ordinary};
output = zeros(2,7);
for i = 1:2
    ix = controlSamples{i};
    delta = observed - mean(local(:,ix(:)),2);
    scaled = delta/background(4);
    assert(abs(sum(scaled(1:3))-scaled(4))<1e-9,'Energy decomposition check failed.');
    own = 0;
    if background(2)>0
        own = delta(2)/background(2);
    end
    output(i,:) = [n own scaled' scaled(4)-scaled(1)];
end
rows = array2table(output,'VariableNames',{'events','own_R0','P','R0','cross','total','net'});
rows.control = ["shift";"ordinary"];
end

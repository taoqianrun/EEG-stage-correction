function [features, terms] = measure_record(raw128, fs, alias, eventCase, badChannels)
%MEASURE_RECORD Apply the frozen processor to one full recording.
%   features = measure_record(raw128,250,"Rnnn") runs the primary B readout.
%   [features,terms] = measure_record(raw128,250,"Rnnn","Cnn",badChannels)
%   also computes A/B event terms for a member of the event evaluation set.
%   Use the original study codes. The R number sets the control seed.
%   A code starting with SYN is reserved for synthetic examples.
%   No files are written. See ANALYSIS.md for the input and export rules.

narginchk(3,5);
validateattributes(raw128,{'numeric'},{'2d','real','finite','nrows',128});
validateattributes(fs,{'numeric'},{'scalar','real','finite','positive'});
assert(fs==250,'The frozen processor requires 250 Hz.');
alias = string(alias);
assert(isscalar(alias) && ~ismissing(alias),'Supply one recording alias.');
assert(~isempty(regexp(char(alias),'^(R[0-9]{3}|SYN[0-9]{3})$','once')), ...
    'Use the R code assigned to the recording or a SYN code for synthetic inputs.');
code = str2double(extractAfter(alias,strlength(alias)-3));
assert(code>=1,'The recording number must be positive.');
withEvents = nargin==5;
assert(nargin~=4,'Supply the quality-control badChannels vector with eventCase.');
assert(withEvents || nargout<2,'Request event terms only with eventCase and badChannels.');
assert(size(raw128,2)>=64000,'The [44,256) s readout needs at least 64,000 samples.');
if withEvents
    assert(size(raw128,2)>=65000,'The event analysis needs [40,260) s of context.');
    eventCase = string(eventCase);
    assert(isscalar(eventCase) && ~ismissing(eventCase),'Supply one event case ID.');
    if startsWith(alias,"SYN")
        assert(eventCase==alias,'Synthetic case and recording IDs must match.');
    else
        assert(~isempty(regexp(char(eventCase),'^C(0[1-9]|[1-3][0-9]|4[01])$','once')), ...
            'Use the ordered event code C01 through C41.');
    end
    assert(isnumeric(badChannels),'Use numeric indices, or [] for no flagged channels.');
    if ~isempty(badChannels)
        validateattributes(badChannels,{'numeric'},{'vector','integer','>=',1,'<=',128});
    end
    pairs = [128 125; 25 127; 8 126];
    assert(any(all(~ismember(pairs,badChannels),2)), ...
        'No eligible bipolar pair remains. Check the original quality flags.');
end

p = path;
restorePath = onCleanup(@() path(p));
directory = fullfile(fileparts(mfilename('fullpath')),'processor');
addpath(directory,'-begin');
assert(strcmpi(which('run_processor'),fullfile(directory,'run_processor.m')), ...
    'A different run_processor is active on the MATLAB path.');
checkpoint = load(fullfile(directory,'inference_model.mat'),'model');
cfg = struct('bandHz',[0.1 45],'notchHz',50,'averageReference',false);
X = ser.preprocess(raw128,fs,cfg);
ix = 11001:64000;
core = 10001:65000;
methods = 'B';
if withEvents, methods = 'AB'; end
parts = cell(1,numel(methods));
for k = 1:numel(methods)
    method = methods(k);
    [R0,Y4,~] = run_processor(X,method,checkpoint.model);
    if method=='B'
        [old_power,old_slope] = component_features(R0(:,ix),Y4(:,ix));
        features = table(alias,old_power,old_slope);
    end
    if withEvents
        [r,ev,sh,bg] = stage_events(X(:,core),Y4(:,core),R0(:,core),badChannels,code);
        if k==1
            timing = {ev,sh,bg};
        else
            assert(isequal(timing,{ev,sh,bg}),'The paired methods used different event timings.');
        end
        r.('case') = repmat(eventCase,height(r),1);
        r.method = repmat(string(method),height(r),1);
        parts{k} = r;
    end
    clear R0 Y4
end
terms = table();
if withEvents
    terms = vertcat(parts{:});
    terms = terms(:,{'case','method','control','events','own_R0','P','R0','cross','total','net'});
end
end

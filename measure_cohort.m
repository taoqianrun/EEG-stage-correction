function [features, terms] = measure_cohort(records, mode)
%MEASURE_COHORT Measure complete records from a private MATLAB file manifest.
%   [features,terms] = measure_cohort(records,"study")
%   One row per person. Supply string columns alias, eventCase, badChannels,
%   file, variable and fs. See ANALYSIS.md. Only use trusted MAT files.
%   "synthetic" mode accepts SYN codes for software testing.
%   No individual files or study outputs are written by this function.
narginchk(2,2);
mode = string(mode);
assert(isscalar(mode) && any(mode==["study","synthetic"]), ...
    'Specify study or synthetic mode explicitly.');
fields = {'alias','eventCase','badChannels','file','variable','fs'};
assert(istable(records) && height(records)>0 && ...
    all(ismember(fields,records.Properties.VariableNames)), ...
    'Missing manifest fields. See ANALYSIS.md.');
n = height(records);
for j = 1:numel(fields)
    key = fields{j};
    v = strip(string(records.(key)));
    assert(isequal(size(v),[n 1]) && all(~ismissing(v) & strlength(v)>0), ...
        'Supply a nonempty value per row for %s.',key);
    records.(key) = v;
end
assert(all(str2double(records.fs)==250),'All recordings must be sampled at 250 Hz.');
assert(numel(unique(records.alias))==n,'Duplicate recording aliases.');
include = records.eventCase~="none";
if mode=="study"
    assert(n==47 && all(matches(records.alias,regexpPattern('R[0-9]{3}'))) ...
        && ~any(records.alias=="R000"),'Expected 47 distinct R codes.');
    expected = compose("C%02d",(1:41)');
    assert(isequal(sort(records.eventCase(include)),expected), ...
        'Use C01 through C41 once each and none for the six remaining records.');
else
    assert(all(matches(records.alias,regexpPattern('SYN[0-9]{3}'))) ...
        && ~any(records.alias=="SYN000") && ...
        all(records.eventCase(include)==records.alias(include)), ...
        'Synthetic records require matching SYN codes or none for features only.');
end

% Validate the manifest and file headers before running either method.
bad = cell(n,1);
files = strings(n,1);
for i = 1:n
    flag = records.badChannels(i);
    if ~include(i)
        assert(flag=="none",'Use none in both event fields for row %d.',i);
    elseif flag~="[]"
        assert(~isempty(regexp(char(flag),'^[0-9]+( +[0-9]+)*$','once')), ...
            'Row %d needs a space-separated list of channel numbers or [].',i);
        ch = sscanf(char(flag),'%d')';
        assert(all(ch>=1 & ch<=128) && numel(unique(ch))==numel(ch), ...
            'Invalid or duplicate channel in row %d.',i);
        assert(any(all(~ismember([128 125;25 127;8 126],ch),2)) && ...
            numel(union(ch,[128 125 25 127 8 126]))<128, ...
            'No usable detector pair or scalp electrode in row %d.',i);
        bad{i} = ch;
    end
    assert(isfile(records.file(i)) && endsWith(lower(records.file(i)),".mat"), ...
        'Expected an existing MAT file in row %d.',i);
    [ok,info] = fileattrib(char(records.file(i)));
    assert(ok && isscalar(info),'Cannot resolve the path in row %d.',i);
    files(i) = string(info.Name);
    varName = char(records.variable(i));
    assert(isvarname(varName),'Expected one numeric matrix name in row %d.',i);
    vars = whos('-file',char(files(i)),varName);
    assert(isscalar(vars) && numel(vars.size)==2 && any(vars.size(1)==[128 129]) ...
        && vars.size(2)>=64000+1000*include(i) && ~vars.complex && ~vars.sparse ...
        && any(strcmp(vars.class,{'single','double'})), ...
        'Row %d requires a full, real floating-point EEG matrix. See ANALYSIS.md.',i);
end
keys = files;
if ispc, keys = lower(keys); end
assert(numel(unique(keys))==n,'Each participant must have a distinct recording file.');

featureParts = cell(n,1);
eventParts = cell(n,1);
for i = 1:n
    fprintf('Processing record %d of %d.\n',i,n);
    field = char(records.variable(i));
    source = load(char(files(i)),field);
    x = source.(field);
    clear source
    if size(x,1)==129
        assert(all(x(129,:)==0),'Row %d has a nonzero extra channel. Check the reference.',i);
        x = x(1:128,:);
    end
    if include(i)
        [featureParts{i},eventParts{i}] = measure_record(x,250,records.alias(i), ...
            records.eventCase(i),bad{i});
    else
        featureParts{i} = measure_record(x,250,records.alias(i));
    end
    clear x
end
features = vertcat(featureParts{:});
terms = table();
if any(include), terms = vertcat(eventParts{include}); end
assert(height(features)==n && height(terms)==4*sum(include),'Incomplete cohort output.');
end

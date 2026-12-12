function [powerRatio, slope] = component_features(C, V)
% Component and its reference are 128-channel outputs cropped to [44,256) s.
for a = {C,V}
    validateattributes(a{1},{'numeric'},{'size',[128,53000],'finite','real'});
end
leads = @(x) double(x([128 25 8],:))-double(x([125 127 126],:));
c = leads(C);
v = leads(V);
den = pooledBand(v);
rmsV = sqrt(mean(v.^2,'all'));
assert(den>0 && rmsV>0,'Undefined reference power or RMS.');
powerRatio = pooledBand(c)/den;
slope = 250*mean(abs(diff(c,1,2)),'all')/rmsV;
end

function p = pooledBand(x)
% All PSD factors cancel for the ratio of two equal-length, equally tapered inputs.
w = hann(1000,'periodic')';
p = 0;
for k = 1:500:size(x,2)-999
    segment = x(:,k:k+999);
    z = fft((segment-mean(segment,2)).*w,[],2);
    p = p+sum(abs(z(:,3:16)).^2,'all');
end
end

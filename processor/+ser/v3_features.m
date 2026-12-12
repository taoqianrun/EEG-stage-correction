function pack=v3_features(X,D,U,fs)
%V3_FEATURES Offline 4 s robust normalization; 80 ms windows, 40 ms hop.
% Only the observed input and proposed correction enter these features.
  X=double(X); D=double(D); [c,n]=size(X);
  assert(isequal(size(X),size(D)) && n>=round(fs/2));
  if isempty(U), U=zeros(size(X)); hasU=false; else, hasU=true; end
  Z=zeros(c,n); DN=Z; UN=Z; derivativeScale=Z;
  bank=4*round(fs); starts=1:bank:n;
  if numel(starts)>1 && n-starts(end)+1<fs, starts(end)=[]; end
  for k=1:numel(starts)
    last=n; if k<numel(starts), last=starts(k+1)-1; end
    idx=starts(k):last; x=X(:,idx); center=median(x,2);
    scale=1.4826*median(abs(x-center),2);
    scale=max(scale,max(1e-6,median(scale)*0.01));
    z=(x-center)./scale; delta=diff(z,1,2);
    ds=max(1e-3,1.4826*median(abs(delta-median(delta,2)),2));
    Z(:,idx)=z; DN(:,idx)=D(:,idx)./scale; UN(:,idx)=U(:,idx)./scale;
    derivativeScale(:,idx)=repmat(ds,1,numel(idx));
  end
  width=max(4,round(0.08*fs)); hop=max(1,round(0.04*fs));
  first=1:hop:n; indices=min(n,(0:width-1).'+first); nw=numel(first);
  zg=reshape(Z(:,indices(:)),c,width,nw); dg=reshape(DN(:,indices(:)),c,width,nw);
  ug=reshape(UN(:,indices(:)),c,width,nw);
  ds=reshape(derivativeScale(:,indices(:)),c,width,nw); ds=mean(ds,2);
  power=mean(zg.^2,2); dp=mean(dg.^2,2); up=mean(ug.^2,2);
  delta=diff(zg,1,2); derivativePower=mean(delta.^2,2)./(ds.^2+1e-6);
  spatial=median(power,1);
  context=movmean(Z.^2,max(3,round(0.5*fs)),2);
  context=reshape(context(:,indices(:)),c,width,nw); context=mean(context,2);
  variables={log1p(power),log1p(max(abs(zg),[],2)),log1p(derivativePower), ...
    log1p(max(abs(delta),[],2)./(ds+1e-6)),log1p(dp),log1p(dp./(power+0.01)), ...
    sum(zg.*dg,2)./sqrt(sum(zg.^2,2).*sum(dg.^2,2)+1e-6), ...
    log1p(power./(spatial+0.01)),log1p(power./(context+0.01)), ...
    log1p(max(zg.^2,[],2)./(power+0.01)), ...
    log1p(mean(diff(delta,1,2).^2,2)./(mean(delta.^2,2)+0.01))};
  if hasU
    variables=[variables,{log1p(up./(dp+0.01)),log1p(up)}];
  end
  F=zeros(c*nw,numel(variables));
  for k=1:numel(variables), F(:,k)=variables{k}(:); end
  pack.F=F; pack.indices=indices; pack.channels=c; pack.samples=n;
  pack.width=width; pack.hop=hop;
  pack.energy=dp(:); pack.uncertaintyRatio=up(:)./(dp(:)+0.01);
  pack.localScaleNormalization='per-channel robust median/MAD in offline 4 s input blocks';
end

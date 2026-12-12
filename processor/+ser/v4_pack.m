function pack=v4_pack(X,D,U,fs,existingPack)
%V4_PACK Input-only temporal/spectral context and bandwise candidate features.
  pack.bands=ser.v4_bands(D,fs); xb=ser.v4_bands(X,fs);
  if nargin>=5, p=existingPack; else, p=ser.v3_features(X,D,U,fs); end
  pack.base=p; extra=[]; uncertainty=[];
  if size(p.F,2)>11, uncertainty=p.F(:,12:13); end
  c=p.channels; w=p.width; nw=size(p.indices,2); bandPower=zeros(c,1,nw,3);
  for j=1:3
    v=xb(:,:,j); v=reshape(v(:,p.indices(:)),c,w,nw);
    bandPower(:,:,:,j)=mean(v.^2,2);
  end
  for j=1:3
    v=bandPower(:,:,:,j)./max(sum(bandPower,4),1e-12); extra=[extra,v(:)]; %#ok<AGROW>
  end
  for lag=round(fs*[0.024 0.05 0.1])
    delayed=[repmat(double(X(:,1)),1,lag),double(X(:,1:end-lag))];
    q=movmean(double(X).*delayed,round(0.2*fs),2)./ ...
      sqrt(max(movmean(double(X).^2,round(0.2*fs),2).*movmean(delayed.^2,round(0.2*fs),2),1e-12));
    q=max(-1,min(1,q)); q=reshape(q(:,p.indices(:)),c,w,nw); q=mean(q,2);
    extra=[extra,q(:)]; %#ok<AGROW>
  end
  pack.F=cell(1,3); pack.energy=cell(1,3);
  for j=1:3
    q=ser.v3_features(X,pack.bands(:,:,j),[],fs);
    v=xb(:,:,j); xg=reshape(v(:,p.indices(:)),c,w,nw);
    v=pack.bands(:,:,j); dg=reshape(v(:,p.indices(:)),c,w,nw);
    coherence=sum(xg.*dg,2)./sqrt(max(sum(xg.^2,2).*sum(dg.^2,2),1e-12));
    ratio=log1p(mean(dg.^2,2)./max(bandPower(:,:,:,j),1e-12));
    pack.F{j}=single([q.F,uncertainty,extra,coherence(:),ratio(:)]);
    pack.energy{j}=q.energy;
  end
end

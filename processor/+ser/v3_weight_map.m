function weight=v3_weight_map(fraction,pack)
%V3_WEIGHT_MAP Positive overlap-add; no zero correction at every window edge.
  c=pack.channels; n=pack.samples; width=pack.width; nw=size(pack.indices,2);
  fraction=reshape(fraction,c,nw); weight=zeros(c,n); total=zeros(1,n);
  taper=0.05+0.95*sin(linspace(0,pi,width)).^2;
  for k=1:nw
    idx=pack.indices(:,k).';
    if idx(end)-idx(1)==width-1
      weight(:,idx)=weight(:,idx)+fraction(:,k).*taper;
      total(idx)=total(idx)+taper;
    else
      % Only the final padded windows repeat the last sample.
      for j=1:width
        weight(:,idx(j))=weight(:,idx(j))+fraction(:,k)*taper(j);
        total(idx(j))=total(idx(j))+taper(j);
      end
    end
  end
  weight=weight./max(total,eps);
end

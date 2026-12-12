function [D,quality]=ocular_candidate(Y,fs)
%OCULAR_CANDIDATE EEG-only ocular-shaped residual with oscillatory competitor.
% Shape matches are candidates, not verified eye labels or probabilities.
  Y=double(Y); [c,n]=size(Y); D=zeros(c,n); quality.score=0; quality.peakZ=0;
  center=median(Y,2); scale=1.4826*median(abs(Y-center),2); scale=max(scale,max(1e-6,median(scale)*.01)); Z=(Y-center)./scale;
  [b,a]=butter(3,4/(fs/2)); L=filtfilt(b,a,Z.').'; activity=mean(max(abs(L)-2,0).^2,1);
  times=(0:n-1)'/fs; centers=[]; score=activity;
  for k=1:3
    [value,index]=max(score); if value<.01, break; end
    centers(end+1)=times(index); score(abs(times-times(index))<.5)=0; %#ok<AGROW>
  end
  if isempty(centers), return; end
  [bh,ah]=butter(3,[1 min(45,.4*fs)]/(fs/2)); best=0;
  for peak=centers
    U1=[]; U2=[];
    for offset=[-.2 0 .2]
      for width=[.25 .45 .75]
        envelope=exp(-.5*((times-(peak+offset))/width).^2); hz=1:.25:20;
        u=envelope.*sin(2*pi*times*hz); v=envelope.*cos(2*pi*times*hz);
        u=u./max(vecnorm(u),eps); v=v-u.*sum(u.*v,1); v=v./max(vecnorm(v),eps);
        U1=[U1,u]; U2=[U2,v]; %#ok<AGROW>
      end
    end
    a1=Z*U1; a2=Z*U2; power=sum(a1.^2+a2.^2,1); [~,which]=max(power);
    U=[U1(:,which),U2(:,which)]; R=Z-(Z*U)*U.';
    atoms=[];
    for width=[.05 .08 .12 .18 .26 .36]
      atoms(:,end+1)=exp(-.5*((times-peak)/width).^2); %#ok<AGROW>
    end
    for fall=[.15 .25 .4]
      t=max(times-(peak-.07),0); atom=(exp(-t/fall)-exp(-t/.025)).*(times>=peak-.07);
      atoms(:,end+1)=atom; %#ok<AGROW>
    end
    atoms=filtfilt(bh,ah,atoms); odd=1:2:n; even=2:2:n; local=abs(times-peak)<=1;
    denominator=max(sum(R(:,local).^2,'all'),eps);
    for j=1:size(atoms,2)
      atom=atoms(:,j); atom=atom/max(norm(atom),eps); residual=atom-U*(U.'*atom); energy=sum(residual.^2);
      if energy<.03, continue; end
      coefficient=(Z*residual)/(1.02*energy); left=(R(:,odd)*residual(odd))/max(sum(residual(odd).^2),eps);
      right=(R(:,even)*residual(even))/max(sum(residual(even).^2),eps);
      improvement=2*sum((left*residual(even).').*R(:,even),'all')-sum(left.^2)*sum(residual(even).^2);
      reverse=2*sum((right*residual(odd).').*R(:,odd),'all')-sum(right.^2)*sum(residual(odd).^2);
      q=max(0,(improvement+reverse)/denominator);
      amplitudes=sort(abs(coefficient)*max(abs(atom)),'descend'); peakZ=median(amplitudes(1:max(1,round(c/5))));
      if q>best
        best=q; D=scale.*(coefficient*atom.'); quality.score=q; quality.peakZ=peakZ;
        quality.peakSec=peak; quality.atom=j; quality.neuralExplained=sum((Z*U).^2,'all')/max(sum(Z.^2,'all'),eps);
      end
    end
  end
end

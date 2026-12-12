function X = preprocess(X, fs, cfg)
%PREPROCESS Common offline zero-phase preprocessing, channels x samples.
  validateattributes(X, {'numeric'}, {'2d','real','finite','nonempty'});
  validateattributes(fs, {'numeric'}, {'scalar','finite','positive'});
  X = double(X);
  hi = min(cfg.bandHz(2), 0.45*fs);
  if cfg.bandHz(1) <= 0 || hi <= cfg.bandHz(1)
    error('SER:Band', 'Invalid passband for the given sampling rate.');
  end
  [b, a] = butter(3, [cfg.bandHz(1), hi]/(fs/2));
  if size(X,2) <= 3*(max(numel(a),numel(b))-1)
    error('SER:ShortInput', 'Recording is too short for the common filter.');
  end
  X = filtfilt(b, a, X.').';
  for f = cfg.notchHz(:).'
    if f > 1 && f+1 < fs/2
      [b, a] = butter(2, [f-1 f+1]/(fs/2), 'stop');
      X = filtfilt(b, a, X.').';
    end
  end
  if cfg.averageReference, X = X-mean(X,1); end
end

function bands=v4_bands(X,fs)
%V4_BANDS Complementary offline bands; exact sum equals the input.
  [b,a]=butter(3,8/(fs/2),'low'); low=filtfilt(b,a,double(X.')).';
  [b,a]=butter(3,18/(fs/2),'low'); middle=filtfilt(b,a,double(X.')).';
  bands=cat(3,low,middle-low,double(X)-middle);
end

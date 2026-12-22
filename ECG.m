fs=360;
fid = fopen('100.dat','rb');%%raw binary file so we need to decode it 
%Each heartbeat sample is a number up to 12 bits, but the computer reads in bytes of 8 bits. So the number doesn't fit in one byte and gets split into two pieces.
if fid == -1
    error('Cant open 100.dat');
end

raw=fread(fid,[3 inf],'uint8');%% read the bytes in groups of 3
fclose(fid);
%%decode it in 212 format so we can read the data 
low  = raw(1,:);                    % leftover part 
high = bitand(raw(2,:),15);         % number of 256s 
x = low + 256*high; % join them 
x(x > 2047) = x(x > 2047) - 4096; % fix negative numbers
ecg = (x - 1024)/200;% convert to mV
ecg = ecg(1:10*fs);               % keep 10 seconds
t = (0:length(ecg)-1)/fs;         % time axis

plot(t,ecg); xlim([0 5]); grid on;
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title('ECG record 100');
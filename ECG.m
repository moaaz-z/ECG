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
ecg = ecg(1:60*fs);               % keep 60 seconds   %%why 60?cause the high pass filter neeed long signals
t = (0:length(ecg)-1)/fs;         % time axis

plot(t,ecg); xlim([0 5]); grid on;
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title('ECG record 100');

%%add noise
ecg=ecg-mean(ecg); %remove constant %%subtracts that average from every sample, which moves the whole signal so it sits around zero.
rng(1); %%get random numbers to make the noise. why we didnt use radn ? cause radn gives different list every time while rng gives the same list
wander = 0.3*sin(2*pi*0.15*t); %%baseline wander
mains = 0.2*sin(2*pi*50*t); %%powerline
[bn,an] = butter(4,[20 150]/(fs/2));
emg= filter(bn,an,0.05*randn(size(t)));   % muscle noise
noise=ecg+wander+mains+emg;
figure;
subplot(3,1,1); plot(t,ecg);   xlim([0 10]); title('Original');    ylabel('mV');
subplot(3,1,2); plot(t,noise); xlim([0 10]); title('Noisy');       ylabel('mV');

% frequency content
N = length(noise);
f = (0:floor(N/2))*fs/N;
X = abs(fft(noise))/N;
subplot(3,1,3); plot(f,X(1:length(f))); ylim([0 0.05]);
title('Spectrum of noisy ECG'); xlabel('Frequency (Hz)');

snr_in = 10*log10(sum(ecg.^2)/sum((noise-ecg).^2))
%%filtering
%%noisy → [1. high-pass] → [2. notch] → [3. low-pass] → clean
       %%   slow drift       50 Hz hum     muscle noise
%requirements
fp = 0.5;   fst = 0.2;      % keep above 0.5 Hz, remove below 0.2 Hz
Rp = 0.5;   Rs = 30;        % ripple and attenuation in dB
%design
[n,Wn] = buttord(fp/(fs/2), fst/(fs/2), Rp, Rs); %%gives back the order,meaning the lowest complexity that meets those requirements.
%%Wn: the cutoff frequency to use.
[b,a]  = butter(n, Wn, 'high');%%This builds a high-pass filter with that order and cutoff. b and a are its coefficients
order_hp = n
b
a

% magnitude and phase response
[H,fr] = freqz(b,a,2^14,fs);
figure;
subplot(2,1,1); plot(fr,20*log10(abs(H)+eps)); xlim([0 2]); ylim([-60 5]); grid on;
ylabel('dB'); title('Butterworth high-pass: magnitude');
subplot(2,1,2); plot(fr,unwrap(angle(H))*180/pi); xlim([0 2]); grid on;
ylabel('Degrees'); xlabel('Frequency (Hz)'); title('Phase');

% impulse and step response
L = 10*fs;
tt = (0:L-1)/fs;
h = filter(b,a,[1 zeros(1,L-1)]);
s = filter(b,a,ones(1,L));
figure;
subplot(2,1,1); plot(tt,h); ylim([-0.02 0.02]); grid on; title('Impulse response');
subplot(2,1,2); plot(tt,s); grid on; title('Step response'); xlabel('Time (s)');

% pole-zero plot
figure; zplane(b,a); title('Pole-zero plot');

% apply
y_hp = filtfilt(b,a,noise);
figure;
subplot(2,1,1); plot(t,noise); title('Before'); ylabel('mV');
subplot(2,1,2); plot(t,y_hp);  title('After high-pass'); ylabel('mV'); xlabel('Time (s)');

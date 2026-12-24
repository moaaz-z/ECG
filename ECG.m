clear; close all; clc;
if exist('OCTAVE_VERSION','builtin'), pkg load signal; end %%only needed in octave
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
figure; plot(t,ecg); xlim([0 5]); grid on;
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
Rp = 0.5;                       %%allowed ripple in the passband (dB) for all filters
fp = 0.5;     fst = 0.2;        Rs = 30;   %%high-pass
np = [48 52]; ns = [49.5 50.5]; Rsn = 30;  %%notch
lp = 100;     ls = 120;         Rsl = 40;  %%low-pass
nyq = fs/2;                     %%matlab wants frequency divided by fs/2

%%design 1: butterworth (flat passband)
[n,Wn] = buttord(fp/nyq, fst/nyq, Rp, Rs);   [b1,a1] = butter(n, Wn, 'high');
[n,Wn] = buttord(np/nyq, ns/nyq, Rp, Rsn);   [b2,a2] = butter(n, Wn, 'stop');
[n,Wn] = buttord(lp/nyq, ls/nyq, Rp, Rsl);   [b3,a3] = butter(n, Wn, 'low');

%%design 2: chebyshev type 1 (lower order but has ripple in passband)
[n,Wn] = cheb1ord(fp/nyq, fst/nyq, Rp, Rs);  [b4,a4] = cheby1(n, Rp, Wn, 'high');
[n,Wn] = cheb1ord(np/nyq, ns/nyq, Rp, Rsn);  [b5,a5] = cheby1(n, Rp, Wn, 'stop');
[n,Wn] = cheb1ord(lp/nyq, ls/nyq, Rp, Rsl);  [b6,a6] = cheby1(n, Rp, Wn, 'low');

%%design 3: FIR hamming window (linear phase but very high order)
%%order = 3.3*fs/transition width , cutoff = middle of the transition
b7 = fir1(4000, 0.35/nyq, 'high');              a7 = 1;
b8 = fir1(1000, [48.75 51.25]/nyq, 'stop');      a8 = 1;
b9 = fir1(60, 110/nyq, 'low');                  a9 = 1;

%%put all filters in lists so we can plot them in one loop instead of repeating the code 9 times
B = {b1,b2,b3,b4,b5,b6,b7,b8,b9};
A = {a1,a2,a3,a4,a5,a6,a7,a8,a9};
names = {'Butterworth high-pass','Butterworth notch','Butterworth low-pass', ...
         'Chebyshev high-pass','Chebyshev notch','Chebyshev low-pass', ...
         'FIR high-pass','FIR notch','FIR low-pass'};

fr = linspace(0,nyq,36001);   %%frequencies to check, every 0.005 Hz
L = 10*fs;  tt = (0:L-1)/fs;  %%10 seconds for impulse and step
for k = 1:9
    b = B{k}; a = A{k};
    H = freqz(b,a,fr,fs);
    mag = 20*log10(abs(H)+eps);

    %%which frequencies should pass and which should be blocked
    type = mod(k-1,3)+1;   %%1=high-pass 2=notch 3=low-pass
    if type==1
        pass = fr>=fp;                 stop = fr<=fst;              need = Rs;
    elseif type==2
        pass = fr<=np(1) | fr>=np(2);  stop = fr>=ns(1) & fr<=ns(2); need = Rsn;
    else
        pass = fr<=lp;                 stop = fr>=ls;               need = Rsl;
    end

    %%verify the specifications
    ripple = max(mag(pass)) - min(mag(pass));
    atten  = -max(mag(stop));
    ok = ripple <= Rp+0.01 && atten >= need-0.01;
    fprintf('\n%s: order=%d ripple=%.2f dB attenuation=%.1f dB meets specs=%d\n', ...
            names{k}, max(length(a),length(b))-1, ripple, atten, ok);
    if k <= 6
        b, a                                   %%coefficients
        fprintf('biggest pole = %.5f (stable if less than 1)\n', max(abs(roots(a))));
    else
        fprintf('%d coefficients, they are saved in b%d\n', length(b), k);
    end

    %%plots
    h = filter(b,a,[1 zeros(1,L-1)]);   %%impulse response
    s = filter(b,a,ones(1,L));          %%step response
    figure('Name',names{k});
    subplot(3,2,1); plot(fr,mag); ylim([-80 5]); grid on; title([names{k} ' magnitude (dB)']);
    subplot(3,2,2); plot(fr,unwrap(angle(H))*180/pi); grid on; title('Phase (degrees)');
    subplot(3,2,3); plot(tt,h); grid on; title('Impulse response');
    subplot(3,2,4); plot(tt,s); grid on; title('Step response');
    subplot(3,2,[5 6]); zplane(b,a); title('Pole-zero plot');
end

%%apply the filters one after another
%%filtfilt goes forward and backward so there is no delay (but the ripple and attenuation in dB become double)
y_bw = filtfilt(b3,a3, filtfilt(b2,a2, filtfilt(b1,a1,noise)));
y_ch = filtfilt(b6,a6, filtfilt(b5,a5, filtfilt(b4,a4,noise)));
y_fir = filtfilt(b9,a9, filtfilt(b8,a8, filtfilt(b7,a7,noise)));
Y = {y_bw, y_ch, y_fir};
ynames = {'Butterworth','Chebyshev','FIR'};

%%SNR improvement
%%we skip the first and last 5 seconds because the filters are not settled at the edges
m = 5*fs+1 : N-5*fs;
snr_before = 10*log10(sum(ecg(m).^2)/sum((noise(m)-ecg(m)).^2));
for k = 1:3
    y = Y{k};
    snr_out = 10*log10(sum(ecg(m).^2)/sum((y(m)-ecg(m)).^2));
    fprintf('%s: SNR before=%.2f dB  after=%.2f dB  improvement=%.2f dB\n', ...
            ynames{k}, snr_before, snr_out, snr_out-snr_before);
end

%%time domain comparison
figure;
for k = 1:3
    subplot(3,1,k); plot(t,noise,t,Y{k},t,ecg); xlim([10 14]); grid on;
    title([ynames{k} ' result']); ylabel('mV');
    legend('noisy','filtered','original');
end
xlabel('Time (s)');

%%power spectral density (welch method)
figure;
[P,fw] = pwelch(noise, hamming(2048), [], 2048, fs);
plot(fw,10*log10(P)); hold on;
for k = 1:3
    [P,fw] = pwelch(Y{k}, hamming(2048), [], 2048, fs);
    plot(fw,10*log10(P));
end
grid on; xlabel('Frequency (Hz)'); ylabel('dB/Hz'); title('PSD (Welch)');
legend('noisy','Butterworth','Chebyshev','FIR');

%%spectrogram (STFT) shows how the frequencies change with time
S_in = {noise, y_bw, y_ch, y_fir};
S_names = {'Noisy','Butterworth','Chebyshev','FIR'};
figure;
for k = 1:4
    if exist('OCTAVE_VERSION','builtin')
        [S,fsp,tsp] = specgram(S_in{k}, 512, fs, hamming(512), 384);
    else
        [S,fsp,tsp] = spectrogram(S_in{k}, hamming(512), 384, 512, fs);
    end
    subplot(2,2,k); imagesc(tsp,fsp,20*log10(abs(S)+eps)); axis xy;
    caxis([-40 40]); colorbar;
    title(S_names{k}); xlabel('Time (s)'); ylabel('Hz');
end
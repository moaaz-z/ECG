%% DSP Project Part II: Multi-Band Speech Equalizer

%% 1. Load the audio and make it mono
name = input('Audio file name: ', 's');
[x, Fs] = audioread(name);
x = mean(x, 2);

%% 2. Choose the bands (each row of "edges" pairs gives one band)
mode = input('Mode (1 = preset, 2 = custom): ');
if mode == 1
    edges = [0 200 500 1000 2000 4000 6000 10000 20000];
else
    inner = input('Inner cutoffs in Hz, e.g. [300 1000 3000]: ');
    edges = [0 inner 20000];
    if length(edges) < 5 || length(edges) > 13 || any(diff(edges) <= 0)
        error('Need 4 to 12 bands with increasing cutoffs.');
    end
end
num_bands = length(edges) - 1;

%% 3. User settings
gains = input(sprintf('Gains in dB, %d values in [ ]: ', num_bands));
ftype = input('Filter (1 = FIR, 2 = IIR): ');
if ftype == 1
    type = input('Window (1 = Hamming, 2 = Hanning, 3 = Blackman): ');
else
    type = input('IIR (1 = Butterworth, 2 = Chebyshev I, 3 = Chebyshev II): ');
end
N = input('Filter order (FIR: even, e.g. 80. IIR: e.g. 4): ');
Fs_out = input(sprintf('Output sample rate (original = %d): ', Fs));

%% 4. Design each band, analyse it, filter, apply gain and add
y = zeros(size(x));
for k = 1:num_bands
    f1 = edges(k);
    f2 = min(edges(k+1), 0.49*Fs);     % stay below Nyquist
    if f1 >= f2, continue; end         % band does not exist at this Fs

    if ftype == 1
        b = design_fir(f1, f2, Fs, N, type);
        z = find_roots(b);             % zeros of the FIR filter
        p = zeros(N, 1);               % FIR poles are all at the origin
        filt = @(s) run_filter(b, 1, s);
    else
        [z, p, K] = design_iir(f1, f2, Fs, N, type);
        filt = @(s) run_sections(z, p, K, s);
    end

    % The six required results for this band
    h = filt([1; zeros(511, 1)]);      % impulse response
    s = filt(ones(512, 1));            % step response
    H = simple_fft([h; zeros(512, 1)]);
    H = H(1:513);                      % 0 to Fs/2
    f = (0:512)' * Fs/1024;

    figure('Name', sprintf('Band %d: %d to %d Hz', k, f1, edges(k+1)));
    subplot(3,2,1); plot(f, 20*log10(abs(H)+1e-10)); title('Magnitude (dB)'); ylim([-80 10]);
    subplot(3,2,2); plot(f, unwrap(angle(H))); title('Phase (rad)');
    subplot(3,2,3); stem(h(1:100)); title('Impulse response');
    subplot(3,2,4); stem(s(1:100)); title('Step response');
    subplot(3,2,[5 6]); plot_pz(z, p); title(sprintf('Poles and zeros, order %d', length(p)));

    y = y + 10^(gains(k)/20) * filt(x);   % dB to linear gain, then add
end

%% 5. Change the sample rate, save and play
if Fs_out ~= Fs
    y = resample_signal(y, Fs, Fs_out);
end
y = y / max(1, max(abs(y)));           % avoid clipping
audiowrite('equalized_output.wav', y, Fs_out);
sound(y, Fs_out);

%% 6. Compare before and after
signals = {x, y};
rates = [Fs, Fs_out];
labels = {'Original', 'Equalized'};

for i = 1:2
    sig = signals{i};
    fs = rates(i);

    figure(100); 
    subplot(2,2,i); plot((0:length(sig)-1)/fs, sig); title([labels{i} ' (time)']);
    L = 2^nextpow2(length(sig));
    X = simple_fft([sig; zeros(L-length(sig), 1)]);
    subplot(2,2,i+2); plot((0:L/2)*fs/L, 20*log10(abs(X(1:L/2+1))+1e-10));
    title([labels{i} ' (spectrum, dB)']);

    [S, f, t] = stft_frames(sig, fs);
    figure(101);                       % Welch: average the frame powers
    plot(f, 10*log10(mean(abs(S).^2, 2) / (fs*sum(hamming_window(1024).^2)) * 2 + 1e-12));
    hold on; title('Power spectral density (Welch)'); xlabel('Hz'); ylabel('dB/Hz');

    figure(102);
    subplot(2,1,i); imagesc(t, f, 20*log10(abs(S)+1e-10)); axis xy; colorbar;
    title([labels{i} ' spectrogram']); xlabel('Time (s)'); ylabel('Hz');
end
figure(101); legend(labels);

%% ===================== Functions =====================

% FIR band-pass = (low-pass at f2) - (low-pass at f1), then a window
function b = design_fir(f1, f2, Fs, N, type)
    n = (-N/2 : N/2)';
    w1 = 2*pi*f1/Fs;
    w2 = 2*pi*f2/Fs;
    h = (sin(w2*n) - sin(w1*n)) ./ (pi*n);
    h(n == 0) = (w2 - w1)/pi;          % value at n = 0

    a = 2*pi*(n + N/2)/N;
    if type == 1
        w = 0.54 - 0.46*cos(a);
    elseif type == 2
        w = 0.5 - 0.5*cos(a);
    else
        w = 0.42 - 0.5*cos(a) + 0.08*cos(2*a);
    end
    b = h .* w;
end

function w = hamming_window(L)
    w = 0.54 - 0.46*cos(2*pi*(0:L-1)'/(L-1));
end

% IIR: analog low-pass prototype -> band-pass -> digital
function [z, p, K] = design_iir(f1, f2, Fs, N, type)
    % Step 1: analog low-pass prototype with cutoff 1 rad/s
    th = pi*(2*(1:N)' - 1)/(2*N);
    za = [];
    gain = 1;                          % wanted gain in the passband
    if type == 1                       % Butterworth: poles on a circle
        pa = -sin(th) + 1j*cos(th);
    elseif type == 2                   % Chebyshev I: poles on an ellipse
        e = sqrt(10^(1/10) - 1);       % 1 dB ripple
        m = asinh(1/e)/N;
        pa = -sinh(m)*sin(th) + 1j*cosh(m)*cos(th);
        if mod(N, 2) == 0, gain = 10^(-1/20); end
    else                               % Chebyshev II: invert Chebyshev I
        d = sqrt(10^(40/10) - 1);      % 40 dB stopband
        m = asinh(d)/N;
        wc = 1/cosh(acosh(d)/N);       % puts -3 dB at 1 rad/s
        pa = 1 ./ (-sinh(m)*sin(th) + 1j*cosh(m)*cos(th)) / wc;
        za = 1j ./ cos(th(abs(cos(th)) > 1e-9)) / wc;
    end

    % Step 2: move to the band f1..f2 (frequencies are pre-warped)
    w1 = 2*Fs*tan(pi*f1/Fs);
    w2 = 2*Fs*tan(pi*f2/Fs);
    if f1 == 0                         % first band stays low-pass
        pa = pa*w2;
        za = za*w2;
        w0 = 0;
    else                               % each root becomes two roots
        B = w2 - w1;
        w0 = sqrt(w1*w2);              % centre of the band
        extra = N - length(za);
        a = pa*B/2;
        pa = [a + sqrt(a.^2 - w0^2); a - sqrt(a.^2 - w0^2)];
        a = za*B/2;
        za = [a + sqrt(a.^2 - w0^2); a - sqrt(a.^2 - w0^2); zeros(extra, 1)];
    end

    % Step 3: bilinear transform, analog s to digital z
    p = (2*Fs + pa) ./ (2*Fs - pa);
    z = (2*Fs + za) ./ (2*Fs - za);
    z = [z; -ones(length(p) - length(z), 1)];

    % Step 4: choose K so the gain at the band centre is correct
    ref = (2*Fs + 1j*w0) / (2*Fs - 1j*w0);
    K = gain / abs(prod(ref - z) / prod(ref - p));
end

% y[n] = sum of b*x terms - sum of a*y terms
function y = run_filter(b, a, x)
    y = zeros(size(x));
    for n = 1:length(x)
        for k = 1:min(n, length(b))
            y(n) = y(n) + b(k)*x(n-k+1);
        end
        for k = 2:min(n, length(a))
            y(n) = y(n) - a(k)*y(n-k+1);
        end
    end
end

% One pole and one zero at a time (stays stable at high orders)
function y = run_sections(z, p, K, x)
    y = K*x;
    for i = 1:length(p)
        y = run_filter([1 -z(i)], [1 -p(i)], y);
    end
    y = real(y);
end

% Roots of a polynomial = eigenvalues of its companion matrix
function r = find_roots(c)
    c = c(abs(c) > 1e-10);             % drop zero end values of the window
    n = length(c) - 1;
    A = diag(ones(n-1, 1), -1);
    A(1,:) = -c(2:end).' / c(1);
    r = eig(A);
end

function plot_pz(z, p)
    t = linspace(0, 2*pi, 200);
    plot(cos(t), sin(t), 'k--'); hold on;
    plot(real(z), imag(z), 'bo');
    plot(real(p), imag(p), 'rx');
    axis equal;
end

% Insert zeros, low-pass, then keep every Q-th sample
function y = resample_signal(x, Fs_in, Fs_out)
    [P, Q] = rat(Fs_out/Fs_in);
    up = zeros(length(x)*P, 1);
    up(1:P:end) = x;
    N = 20*max(P, Q);
    Fs_up = Fs_in*P;
    b = P * design_fir(0, 0.45*min(Fs_in, Fs_out), Fs_up, N, 1);
    v = run_filter(b, 1, [up; zeros(N/2, 1)]);
    y = v(N/2+1 : Q : end);            % N/2 removes the filter delay
end

% Cut into overlapping frames, window each one, take its FFT
function [S, f, t] = stft_frames(x, Fs)
    L = 1024;
    hop = 512;
    count = floor((length(x) - L)/hop) + 1;
    S = zeros(L/2+1, count);
    for k = 1:count
        start = (k-1)*hop;
        X = simple_fft(x(start+1 : start+L) .* hamming_window(L));
        S(:,k) = X(1:L/2+1);
    end
    f = (0:L/2)' * Fs/L;
    t = ((0:count-1)*hop + L/2) / Fs;
end

% Radix-2 FFT: split into even and odd samples (length is a power of 2)
function X = simple_fft(x)
    N = length(x);
    if N == 1
        X = x;
        return;
    end
    E = simple_fft(x(1:2:end));
    O = simple_fft(x(2:2:end)) .* exp(-2j*pi*(0:N/2-1)'/N);
    X = [E + O; E - O];
end

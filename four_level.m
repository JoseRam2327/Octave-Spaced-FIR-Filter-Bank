% Code accompanying fall 2025 mini project #2 to apply two level DWT
% (discrete wavelet transform) and inverse
% Originally written by Dan Jacobellis 10/24/2025

% The coefficients below for a dyadic perfect reconstruction filterbank
% are based on the Cohen–Daubechies–Feauveau wavelet (bior6.8)
% If the wavelet toolbox is installed, you can also use the following code:
% [LA, HA, LS, HS] = wfilters('bior6.8');
% LA = LA(2:end)/sqrt(2); HA(2:end) = HA/sqrt(2);
% LS= sqrt(2)*LS(2:end); HS = sqrt(2)*HS(2:end);
coeffs = [
       0.00134974786501001                         0                         0      -0.00269949573002003
      -0.00135360470301001                         0                         0      -0.00270720940602003
       -0.0120141966670801        0.0102009221870399        0.0204018443740798        0.0240283933341602
       0.00843901203981008       -0.0102300708193699        0.0204601416387398        0.0168780240796202
        0.0351664733065404       -0.0556648607799594        -0.111329721559919       -0.0703329466130807
       -0.0546333136825205        0.0285444717151497       -0.0570889434302994        -0.109266627365041
       -0.0665099006248407         0.295463938592917         0.590927877185834         0.133019801249681
         0.297547906345713        -0.536628801791565          1.07325760358313         0.595095812691426
         0.584015752240756         0.295463938592917         0.590927877185834         -1.16803150448151
         0.297547906345713        0.0285444717151497       -0.0570889434302994         0.595095812691426
       -0.0665099006248407       -0.0556648607799594        -0.111329721559919         0.133019801249681
       -0.0546333136825205       -0.0102300708193699        0.0204601416387398        -0.109266627365041
        0.0351664733065404        0.0102009221870399        0.0204018443740798       -0.0703329466130807
       0.00843901203981008                         0                         0        0.0168780240796202
       -0.0120141966670801                         0                         0        0.0240283933341602
      -0.00135360470301001                         0                         0      -0.00270720940602003
       0.00134974786501001                         0                         0      -0.00269949573002003
];
LA = coeffs(:,1); % Lowpass Analysis
HA = coeffs(:,2); % Highpass Analysis
LS = coeffs(:,3); % Lowpass Synthesis
HS = coeffs(:,4); % Highpass Synthesis
%% part 5 
% Example audio file built into matlab.
%[y, fs_orig] = audioread('guitar-echo.wav');
%y = mean(y,2);
%fs = 8134;
%x = resample(y,fs,fs_orig);
%x = x(1:fs*16);
%% part 4
[y, fs_orig] = audioread('violin-C4.wav');
fs = 8134;
x = resample(y,fs,fs_orig);
%%
% Analysis (level 1)
L1 = downsample(conv(x,LA),2);
H1 = downsample(conv(x,HA),2); % this is the band fs/4 - fs/2 

% Analysis (level 2)
L1L2 = downsample(conv(L1,LA),2);
L1H2 = downsample(conv(L1,HA),2); % this is the band fs/8 - fs/4

% Analysis (level 3)
L1L2L3 = downsample(conv(L1L2,LA),2);
L1L2H3 = downsample(conv(L1L2,HA),2); % this is the band fs/16 - fs/8

% Analysis (level 4)
L1L2L3L4 = downsample(conv(L1L2L3,LA),2); % this is the band 0 - fs/32
L1L2L3H4 = downsample(conv(L1L2L3,HA),2); % this is the band fs/32 - fs/16

% Synthesis
delay = length(coeffs)-1;

% y1
B1 = conv(upsample(H1,2),HS);
B1 = B1(delay:end-delay-1);

% y2
L1rec = conv(upsample(L1H2,2),HS);
L1rec = L1rec(delay:end-delay-1);
B2 = conv(upsample(L1rec,2),LS);
B2 = B2(delay:end-delay-1);

% y3 
L2rec = conv(upsample(L1L2H3,2),HS);
L2rec = L2rec(delay:end-delay-1);
L2rec = conv(upsample(L2rec,2),LS);
L2rec = L2rec(delay:end-delay-1);
B3 = conv(upsample(L2rec,2),LS);
B3 = B3(delay:end-delay-1);

% y4
L3rec = conv(upsample(L1L2L3H4,2),HS);
L3rec = L3rec(delay:end-delay-1);
L3rec = conv(upsample(L3rec,2),LS);
L3rec = L3rec(delay:end-delay-1);
L3rec = conv(upsample(L3rec,2),LS);
L3rec = L3rec(delay:end-delay-1);
B4 = conv(upsample(L3rec,2),LS);
B4 = B4(delay:end-delay-1);

% y5 
L3rec = conv(upsample(L1L2L3L4,2),LS);
L3rec = L3rec(delay:end-delay-1);
L3rec = conv(upsample(L3rec,2),LS);
L3rec = L3rec(delay:end-delay-1);
L3rec = conv(upsample(L3rec,2),LS);
L3rec = L3rec(delay:end-delay-1);
B5 = conv(upsample(L3rec,2),LS);
B5 = B5(delay:end-delay-1);

% reconstruction 
L = length(x);
B1 = B1(1:L);
B2 = B2(1:L);
B3 = B3(1:L);
B4 = B4(1:L);
B5 = B5(1:L);
xhat = B1 + B2 + B3 + B4 + B5;

% verify that xrec is the same as x (accounting for small numerical error)
assert( max(abs(x-xhat)) < 1e-10 )

% create spectrograms for original signal and components
figure; spectrogram(x,1024,0,1024,'yaxis',fs);
clim([-70,0]); title('Original signal')

figure; spectrogram(xhat,1024,0,1024,'yaxis',fs);
clim([-70,0]); title('reconstructed signal')

figure; spectrogram(B1,1024,0,1024,'yaxis',fs);
clim([-70,0]); title('Branch a: C7-B7 (fs/4 - fs/2)');

figure; spectrogram(B2,1024,0,1024,'yaxis',fs);
clim([-90, -20]); title('Branch b: C6-B6 (fs/8 - fs/4)');

figure; spectrogram(B3,1024,0,1024,'yaxis',fs);
clim([-90, -20]); title('Branch c: C5-B5 (fs/16 - fs/8)');

figure; spectrogram(B4,1024,0,1024,'yaxis',fs);
clim([-90, -20]); title('Branch d: C4-B4 (fs/32 - fs/16)');

figure; spectrogram(B5,1024,0,1024,'yaxis',fs);
clim([-90, -20]); title('Branch e: 0-B3 (0 - fs/32)');

% part 5 
L_original = length(x);

%% band 1 
soundsc(B1,fs);
pause(16);
L_band1 = length(H1)     % Band 1: fs/4 - fs/2
CR_band1 = L_band1 / L_original 
PSNR_B1 = -10*log10(mean(abs(x - B1).^2)) + 6.02
%% band 2
soundsc(B2,fs);
pause(16);
L_band2 = length(L1H2)   % Band 2: fs/8 - fs/4
CR_band2 = L_band2 / L_original 
PSNR_B2 = -10*log10(mean(abs(x - B2).^2)) + 6.02
%% band 3 
soundsc(B3,fs);
pause(16);
L_band3 = length(L1L2H3) % Band 3: fs/16 - fs/8
CR_band3 = L_band3 / L_original 
PSNR_B3 = -10*log10(mean(abs(x - B3).^2)) + 6.02
%% band 4 
soundsc(B4,fs);
pause(16);
L_band4 = length(L1L2L3H4) % Band 4: fs/32 - fs/16
CR_band4 = L_band4 / L_original 
PSNR_B4 = -10*log10(mean(abs(x - B4).^2)) + 6.02
%% band 5
soundsc(B5,fs);
pause(16);
L_band5 = length(L1L2L3L4) % Band 5: 0 - fs/32
CR_band5 = L_band5 / L_original 
PSNR_B5 = -10*log10(mean(abs(x - B5).^2)) + 6.02
%% 5.4

cr_vector = [CR_band1, CR_band2, CR_band3, CR_band4, CR_band5];
psnr_vector = [PSNR_B1, PSNR_B2, PSNR_B3, PSNR_B4, PSNR_B5];

figure;
plot(cr_vector, psnr_vector, 'o-', 'LineWidth', 2, 'MarkerSize', 10);

title('PSNR vs. Compression Ratio for 5 Frequency Bands');
xlabel('Compression Ratio (CR)');
ylabel('Peak Signal-to-Noise Ratio (PSNR) in dB');
grid on;
set(gca, 'FontSize', 12);

labels = {'Band 1 (Highest Freq)', 'Band 2', 'Band 3', 'Band 4', 'Band 5 (Lowest Freq)'};
text(cr_vector + 0.01, psnr_vector, labels, 'FontSize', 10);
%% m37_cine_budget.m  Cine storage and transfer budget, and pixel-to-physical conversion with US regions
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : Sections 37.5 and 37.7-37.8 of Module 37. (1) Uncompressed pixel-data size
%           S = rows x columns x samples x frames x bitsAllocated/8 for three clips, sizes at
%           stated compression ratios, the number of P-DATA-TF PDUs needed at a negotiated
%           maximum length, and transfer times at stated link rates. (2) Converts caliper
%           pixel positions to physical values with the US Region Calibration attributes
%           (PS3.3 C.8.5.5): value = RefValue + (pixel - regionMin - refPixel) x PhysicalDelta.
% Assumptions (labeled; change them): compression ratios 2.5:1 lossless, 15:1 lossy JPEG,
%           80:1 video; link rates 20, 100 and 1000 Mbit/s used at 70 % efficiency; one PDV
%           per PDU, so each PDU carries at most L - 6 bytes of a fragment (4-byte PDV length,
%           1-byte context ID, 1-byte message control header inside the variable field that
%           the Maximum Length sub-item L limits, PS3.8 D.1). MB = 10^6 bytes.
% Change  : clip list C, ratio list CR, link list LINK, maximum length L, region values.
% Expected: clip A 144.0 MB, clip B 432.0 MB, clip C 138.2 MB uncompressed; 8,793 PDUs for
%           clip A at L = 16384; 150 px at 0.015 cm/px = 2.250 cm; spectral example 75.0 cm/s;
%           frequency-axis example 2000 Hz -> 61.6 cm/s at 0 deg and 123.2 cm/s at 60 deg.
% Base MATLAB / GNU Octave only. Deterministic. Runtime < 1 s.
clear; close all;

%% 1. Clips: name, rows, columns, samples per pixel, frame rate (Hz), duration (s)
C = {'A gray B-mode loop (MONOCHROME2)',      600, 800, 1, 30, 10;
     'B color-flow loop (RGB)',              600, 800, 3, 30, 10;
     'C handheld color clip (RGB)',          480, 640, 3, 30,  5};
CR = [1 2.5 15 80]; CRname = {'uncompressed', 'lossless 2.5:1', 'lossy JPEG 15:1', 'video 80:1'};
LINK = [20 100 1000]; EFF = 0.70; L = 16384; PDV = L - 6;

fprintf('Clip sizes (MB = 10^6 bytes), bits allocated = 8\n');
fprintf('%-36s %7s %9s', 'clip', 'frames', 'frame B');
fprintf(' %16s', CRname{:}); fprintf('\n');
S = zeros(size(C, 1), 1);
for k = 1:size(C, 1)
  [nm, r, c, sp, fr, du] = C{k, :};
  nf = fr * du; fb = r * c * sp; S(k) = fb * nf;
  fprintf('%-36s %7d %9d', nm, nf, fb);
  fprintf(' %16.1f', S(k) ./ CR / 1e6); fprintf('\n');
end

fprintf('\nNetwork: maximum length L = %d bytes, fragment per PDU <= %d bytes\n', L, PDV);
for k = 1:size(C, 1)
  [nm, r, c, sp, fr, du] = C{k, :}; fb = r * c * sp;
  fprintf('%-36s PDUs for pixel data: %6d   (%.2f per frame)\n', nm, ceil(S(k) / PDV), fb / PDV);
end
fprintf('Same clip A at L = 65536: %d PDUs;  at L = 4096: %d PDUs\n', ...
        ceil(S(1) / (65536 - 6)), ceil(S(1) / (4096 - 6)));

fprintf('\nTransfer time (s) at %d %% link efficiency\n', round(100 * EFF));
fprintf('%-36s %-16s', 'clip', 'encoding'); fprintf(' %8d Mb/s', LINK); fprintf('\n');
for k = 1:size(C, 1)
  for j = [1 3]
    t = S(k) / CR(j) * 8 ./ (LINK * 1e6 * EFF);
    fprintf('%-36s %-16s', C{k, 1}, CRname{j}); fprintf(' %13.1f', t); fprintf('\n');
  end
end

%% 2. Region calibration: 2D region in cm, spectral region in seconds and cm/s
% 2D tissue region: Physical Units X and Y = 3 (cm), Physical Delta 0.015 cm per pixel
dx = 0.015; p1 = [212 140]; p2 = [212 290];                % caliper ends (column, row)
d2 = hypot((p2(1) - p1(1)) * dx, (p2(2) - p1(2)) * dx);
fprintf('\n2D region: %d px vertical at %.3f cm/px -> %.3f cm\n', p2(2) - p1(2), dx, d2);
p3 = [100 100]; p4 = [190 220];
fprintf('2D region: oblique caliper (%d,%d)-(%d,%d) = %.1f px -> %.3f cm\n', p3, p4, ...
        hypot(p4(1) - p3(1), p4(2) - p3(2)), hypot(p4(1) - p3(1), p4(2) - p3(2)) * dx);
% Spectral Doppler region: Physical Units X = 4 (seconds), Y = 7 (cm/s)
% Region Location Min (x0, y0) = (40, 300); Reference Pixel (x, y) = (0, 240) = baseline row,
% Reference Pixel Physical Value X = 0 s, Y = 0 cm/s; Physical Delta X = 0.004 s/px,
% Physical Delta Y = -0.5 cm/s per px (negative here so rows above the baseline are positive).
x0 = 40; y0 = 300; xr = 0; yr = 240; Xr = 0; Yr = 0; dX = 0.004; dY = -0.5;
peak = [310 390];                                           % pixel of a peak-velocity caliper
tX = Xr + (peak(1) - x0 - xr) * dX; vY = Yr + (peak(2) - y0 - yr) * dY;
fprintf('Spectral region: pixel (%d,%d) -> t = %.3f s, v = %.1f cm/s\n', peak, tX, vY);
fprintf('Spectral region: baseline row y = %d -> v = %.1f cm/s\n', y0 + yr, Yr + (y0 + yr - y0 - yr) * dY);
fprintf('Spectral region: two beats at columns 110 and 310 -> %.3f s, heart rate %.1f per min\n', ...
        (310 - 110) * dX, 60 / ((310 - 110) * dX));
% Spectral region with a frequency axis: Region Flags bit 2 = 1, Physical Units Y = 5 (hertz),
% Physical Delta Y = -20 Hz per row; a caliper 100 rows above the baseline reads a Doppler shift.
% Transducer Frequency (0018,6030) is in KILOHERTZ (2500 = 2.5 MHz); Doppler Correction Angle
% (0018,6034) is in degrees. Velocity from the Doppler equation v = c fd / (2 f0 cos(theta)).
dYhz = -20; rowsAbove = 100; fd = (-rowsAbove) * dYhz;     % +2000 Hz
fTx = 2500; f0 = fTx * 1e3; c = 1540;
for th = [0 60]
  fprintf('Frequency axis: %d rows above baseline -> %.0f Hz; f0 = %d kHz, angle %2d deg -> v = %.1f cm/s\n', ...
          rowsAbove, fd, fTx, th, 100 * c * fd / (2 * f0 * cosd(th)));
end

%% Figure: size against duration for clip B geometry
dur = 1:30; fb = 600 * 800 * 3 * 30;
figure('visible', 'off'); hold on;
for j = 1:numel(CR), plot(dur, fb * dur / CR(j) / 1e6, 'LineWidth', 1.5); end
set(gca, 'YScale', 'log'); grid on; xlabel('loop duration (s)'); ylabel('size (MB)');
legend(CRname, 'Location', 'southeast'); title('600 x 800 RGB at 30 Hz: size by encoding');

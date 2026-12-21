% m42_tfus_exposure.m  -  Module 42, Sections 42.9, 42.11 and 42.12
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Part 1: exposure quantities of a pulsed transcranial ultrasound protocol from pressure and timing (42.11)-(42.13).
% Part 2: published exposures recomputed: Legon et al. 2014, Verhagen et al. 2019, Sato et al. 2018, with p/sqrt(f) (this module's MItc approximation).
% Part 3: upper bound of the temperature rise at the focus (one train, and the same protocol repeated) and the radiation-force density.
% Part 4: why a pulse train can be heard: the line spectrum of the intensity envelope (two-sided coefficients and physical components), rectangular and ramped pulses.
% Base MATLAB only. Runs in MATLAB R2019b+ and GNU Octave 8.  Runtime about 1 s.
clear; close all;
%% Part 1. One protocol (illustrative numbers, not a recommendation)
pff = 0.8; f = 0.5; Tsk = 0.5; dbr = 3; zf = 3; tau = 0.5e-3; prf = 1000; ttrain = 0.3;   % MPa, MHz, -, cm, cm, s, Hz, s
Z = 1.5; adb = 0.5; c = 1540; rhoC = 3.78e6;        % MRayl; brain attenuation dB/cm/MHz (ITRUSST recommendation); m/s; J/(m^3 K) as in Module 39
pis = pff*Tsk*10^(-adb*f*dbr/20); D = tau*prf;
Ipa = (pis*1e6)^2/(2*Z*1e6); Ita = Ipa*D;             % W/m^2
MI = pff*10^(-0.3*f*zf/20)/sqrt(f); MItc = pis/sqrt(f);
fprintf('Part 1: p in situ %.3f MPa; duty %.2f; I_SPPA %.2f W/cm^2, I_SPTA %.2f W/cm^2 (in situ)\n', pis, D, Ipa/1e4, Ita/1e4);
fprintf('  MI (free field, derated 0.3 dB/cm/MHz over %.0f cm) %.2f;  p_insitu/sqrt(f) %.2f\n', zf, MI, MItc);
%% Part 2. Published exposures
isppa = @(p, Z) (p*1e6).^2./(2*Z*1e6)/1e4;            % W/cm^2
fprintf('Part 2:\n');
fprintf('  Legon 2014: 0.80 MPa, 0.5 MHz -> MI %.2f (paper 1.13); p^2/2Z = %.1f W/cm^2 at 1.5 MRayl (paper, measured: 23.87)\n', 0.80/sqrt(0.5), isppa(0.80, 1.5));
fprintf('     through skull the paper reports I_SPPA / 4.05 -> pressure factor %.3f, %.2f MPa; duty 360 us x 1 kHz = %.2f\n', 1/sqrt(4.05), 0.80/sqrt(4.05), 0.36);
fprintf('  Verhagen 2019: 0.88 MPa -> %.1f W/cm^2 at 1.6 MRayl (paper 24.1); 1.01 MPa -> %.1f (paper 31.7); 30 %% duty -> I_SPTA %.1f and %.1f W/cm^2 (paper 7.2, 9.5)\n', isppa(0.88,1.6), isppa(1.01,1.6), 0.3*24.1, 0.3*31.7);
fprintf('     impedance implied by the paper''s pairs: %.2f and %.2f MRayl\n', 0.88^2*1e12/(2*24.1e4)/1e6, 1.01^2*1e12/(2*31.7e4)/1e6);
fprintf('  Sato 2018: I_SPTA 4.2 W/cm^2 at 30 %% duty -> I_SPPA %.0f W/cm^2 -> %.2f MPa at 1.5 MRayl\n', 4.2/0.3, sqrt(4.2/0.3*1e4*2*1.5e6)/1e6);
fprintf('  ratio to the diagnostic Track 3 limit I_SPTA.3 = 0.72 W/cm^2: Sato %.1f, Verhagen %.1f and %.1f (values not derated the same way: indicative only)\n', 4.2/0.72, 7.2/0.72, 9.5/0.72);
fprintf('  p/sqrt(f) (this module''s MItc approximation; consensus level 1.9): Legon free field %.2f, in situ %.2f; Verhagen %.2f and %.2f (0.25 MHz); Braun %.2f; Sato %.2f from the free-field intensity\n', 0.80/sqrt(0.5), 0.80/sqrt(4.05)/sqrt(0.5), 0.88/sqrt(0.25), 1.01/sqrt(0.25), 0.6/sqrt(0.5), sqrt(4.2/0.3*1e4*2*1.5e6)/1e6/sqrt(0.5));
%% Part 3. Heating bound and radiation force
anp = @(f) adb*f*100/8.686;                             % Np/m, absorption taken equal to attenuation (upper bound)
cases = {'Verhagen SMA (I_SPTA 7.2 W/cm^2, 0.25 MHz, 40 s)', 0.25, 7.2e4, 40; 'Legon in situ estimate (2.12 W/cm^2, 0.5 MHz, 0.5 s)', 0.5, 23.87*0.36/4.05*1e4, 0.5; 'Sato (4.2 W/cm^2, 0.5 MHz, 80 ms)', 0.5, 4.2e4, 0.08};
fprintf('Part 3: dT <= 2 alpha I_SPTA t / (rho C), no conduction, no perfusion\n');
for k = 1:3, a = anp(cases{k,2}); fprintf('  %s: alpha %.2f Np/m, bound %.3f K\n', cases{k,1}, a, 2*a*cases{k,3}*cases{k,4}/rhoC); end
a = anp(0.25); fprintf('  conduction time of a 2.5 mm radius focus, r^2/(4 kappa), kappa = 0.5/3.78e6: %.1f s\n', 2.5e-3^2/(4*0.5/rhoC));
fprintf('  radiation-force density 2 alpha I / c during the pulse: Verhagen %.0f N/m^3, Legon in situ %.0f N/m^3\n', 2*anp(0.25)*24.1e4/c, 2*anp(0.5)*23.87e4/4.05/c);
aP1 = adb*f*100/8.686;   % Part 1 protocol (f = 0.5 MHz) repeated every 3 s for 10 min: protocol-average intensity over the total time
fprintf('  Part 1 protocol repeated every 3 s for 10 min: protocol average %.3f W/cm^2, bound %.2f K (one train: %.3f K)\n', Ita/1e4*ttrain/3, 2*aP1*(Ita*ttrain/3)*600/rhoC, 2*aP1*Ita*ttrain/rhoC);
%% Part 4. Intensity envelope of a pulse train: Fourier series of one period
M = 4096; T = 1/1000; s = ((0:M-1)+0.5)/M*T; tau = 0.5e-3;
for rmp = [0 0.1e-3 0.25e-3]
  a = double(s < tau);
  if rmp > 0, up = s < rmp; dn = s > tau-rmp & s < tau; a(up) = 0.5-0.5*cos(pi*s(up)/rmp); a(dn) = 0.5-0.5*cos(pi*(tau-s(dn))/rmp); end
  e = a.^2; C = abs(fft(e))/M;
  fprintf('Part 4: 0.5 ms pulses at 1 kHz, ramps %.2f ms: mean %.3f; lines at 1, 2, 3, 5 kHz: %.4f %.4f %.4f %.4f (%.1f dB at 1 kHz re the rectangular pulse)\n', rmp*1e3, C(1), C(2), C(3), C(4), C(6), 20*log10(C(2)/(1/pi)));
  fprintf('   physical 1 kHz component 2|c1| = %.3f = %.2f x the mean (%+.1f dB)\n', 2*C(2), 2*C(2)/C(1), 20*log10(2*C(2)/C(1)));
end
fprintf('  50 %% duty: even harmonics vanish (sinc(k/2) = 0 for even k); odd lines 1/pi, 1/(3 pi), 1/(5 pi) = %.4f %.4f %.4f\n', 1/pi, 1/(3*pi), 1/(5*pi));
figure; k = 0:12; e = double(s < tau); C = abs(fft(e))/M; stem(k, 20*log10(C(k+1)/C(1) + 1e-6)); xlabel('harmonic of the PRF (1 kHz)'); ylabel('dB re mean (two-sided coefficient)'); title('intensity envelope, 0.5 ms pulses at 1 kHz');

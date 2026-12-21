%% m39_bioheat_lesion.m  -  From a sonication to a lesion: axisymmetric Pennes solver, CEM43 and perfusion
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : (1) solve the Pennes bioheat equation for a Gaussian focal heat source on an (r, z) grid
%           (explicit finite volumes), accumulate the thermal dose CEM43 and measure the 240 CEM43
%           lesion; (2) check the solver against the exact integral for a Gaussian source;
%           (3) sweep perfusion for a short and a long exposure that reach the same unperfused peak.
% Change  : P (acoustic power, W), ton (s), w (perfusion, kg/m^3/s), a_dB (absorption, dB/cm/MHz), depth.
% Expect  : solver within 1 % of the exact integral; a 20 W, 5 s exposure gives about 78 degC and a
%           lesion about 1.9 mm wide and 8 mm long; perfusion matters for the 60 s exposure, not for the 5 s one.
% Note    : linear acoustics, uniform tissue, absorption = attenuation, properties constant with
%           temperature, no boiling. Above 100 degC the model is not valid.
k = 0.5; rhoC = 3.78e6; Cb = 3600; kappa = k/rhoC; T0 = 37;        % W/(m K), J/(m^3 K), J/(kg K), m^2/s, degC
f = 1.2; G = 41.98; Abowl = 34.48e-4; depth = 0.040;             % MHz, focal gain, bowl area (m^2), tissue path (m)
wr = 1.304e-3; wz = 8.40e-3;                                     % intensity FWHM of the focus (m), from m39_bowl_field_rayleigh.m
sr = wr/(2*sqrt(log(2))); sz = wz/(2*sqrt(log(2)));              % 1/e radii of the Gaussian source
a_dB = 0.5; alpha = a_dB*f*100*log(10)/20;                       % Np/m
q0fun = @(P, al) 2*al*P*G^2/Abowl*exp(-2*al*depth);              % W/m^3 at the focus
fprintf('alpha = %.3f Np/m, path loss exp(-2 alpha d) = %.4f, sigma_r = %.3f mm, sigma_z = %.2f mm, tau_r = sigma_r^2/(4 kappa) = %.2f s\n', alpha, exp(-2*alpha*depth), 1e3*sr, 1e3*sz, sr^2/(4*kappa));
% exact focus temperature of a Gaussian source (heating for ton, observed at t)
Tex = @(q0, t, ton, taup) q0/rhoC*integral(@(u) sr^2./(sr^2 + 4*kappa*u).*sz./sqrt(sz^2 + 4*kappa*u).*exp(-u/taup), max(0, t - ton), t, 'RelTol', 1e-10, 'AbsTol', 1e-12);
runs = [20 5 10; 40 2 10; 10 20 10];                              % P (W), ton (s), w
ws = [0 5 18 70]; tons = [5 60]; Psw = zeros(1, 2);
% case table: q0, ton, tend, w, R, Z, nr, nz   (rows 1-3 runs, row 4 solver check, rows 5-12 perfusion sweep)
C = zeros(12, 8);
for ir = 1:3, C(ir, :) = [q0fun(runs(ir,1), alpha) runs(ir,2) runs(ir,2) + 20 runs(ir,3) 12e-3 22e-3 96 176]; end
C(4, :) = [1e8 5 15 0 12e-3 22e-3 96 176];
for it = 1:2
  Psw(it) = 41/Tex(q0fun(1, alpha), tons(it), tons(it), Inf);     % power for a +41 K unperfused peak
  for iw = 1:4, C(4 + 4*(it - 1) + iw, :) = [q0fun(Psw(it), alpha) tons(it) tons(it) + 20 ws(iw) 16e-3 26e-3 128 208]; end
end
Tpk = zeros(1, 12); D0 = Tpk; wd = Tpk; ln = Tpk; chk = zeros(1, 3);
for ic = 1:12
  q0 = C(ic,1); ton = C(ic,2); tend = C(ic,3); w = C(ic,4); R = C(ic,5); Z = C(ic,6); nr = C(ic,7); nz = C(ic,8);
  % --- explicit finite volumes on cell centers r_i = (i - 1/2) dr, z_j = -Z + (j - 1/2) dz; zero rise on the outer boundary
  dr = R/nr; dz = 2*Z/nz; r = ((1:nr) - 0.5)*dr; z = -Z + ((1:nz) - 0.5)*dz; perf = w*Cb/rhoC;
  dt = 0.8/(kappa*(4/dr^2 + 2/dz^2) + perf); non = ceil(ton/dt); dt = ton/non; nst = ceil(tend/dt);   % heating ends exactly on a step
  [Rg, Zg] = ndgrid(r, z); Src = q0/rhoC*exp(-Rg.^2/sr^2 - Zg.^2/sz^2);
  cw = repmat(kappa*dt/dr^2*((0:nr-1)./((1:nr) - 0.5)).', 1, nz); ce = repmat(kappa*dt/dr^2*((1:nr)./((1:nr) - 0.5)).', 1, nz); cz = kappa*dt/dz^2;
  T = zeros(nr, nz); dose = zeros(nr, nz); Tend = T; t = zeros(1, nst + 1); Tc = t; j0 = nz/2;
  for st = 1:nst
    Tw = [T(1,:); T(1:end-1,:)]; Te = [T(2:end,:); zeros(1, nz)]; Ts = [zeros(nr,1) T(:,1:end-1)]; Tn = [T(:,2:end) zeros(nr,1)];
    T = T + cw.*(Tw - T) + ce.*(Te - T) + cz*(Ts + Tn - 2*T) - perf*dt*T + (st <= non)*Src*dt;
    Tabs = T0 + T; Rb = 0.25*ones(size(T)); Rb(Tabs >= 43) = 0.5; m = T > 2; dose(m) = dose(m) + dt/60*Rb(m).^(43 - Tabs(m));
    t(st + 1) = st*dt; Tc(st + 1) = 1.125*mean(T(1, j0:j0+1)) - 0.125*mean(T(2, j0:j0+1));   % extrapolate to r = 0
    if st == non, Tend = T; end
  end
  Tpk(ic) = max(Tc); D0(ic) = 1.125*mean(dose(1, j0:j0+1)) - 0.125*mean(dose(2, j0:j0+1));
  % --- lesion: region with dose >= 240 CEM43, edges interpolated in log dose
  L = log(max(dose, 1e-30)); th = log(240);
  for j = 1:nz
    i = find(L(:, j) < th, 1, 'first');
    if ~isempty(i) && i > 1, wd(ic) = max(wd(ic), 2*(r(i-1) + (L(i-1, j) - th)/(L(i-1, j) - L(i, j))*dr)); end
  end
  c = L(1, :); j1 = find(c >= th, 1, 'first'); j2 = find(c >= th, 1, 'last');
  if ~isempty(j1) && j1 > 1 && j2 < nz
    ln(ic) = (z(j2+1) - (th - c(j2+1))/(c(j2) - c(j2+1))*dz) - (z(j1-1) + (th - c(j1-1))/(c(j1) - c(j1-1))*dz);
  end
  if ic == 1, S1 = struct('r', r, 'z', z, 'Tend', Tend, 'dose', dose, 't', t, 'Tc', Tc); end
  if ic == 4, for q = 1:3, tt = [5 8 15]; [~, it] = min(abs(t - tt(q))); chk(q) = Tc(it); end, end
end
fprintf('\n   P(W) ton(s)  w    I_f(W/cm^2)  rate(K/s)  Tpeak(degC)  exact    diff     dose_focus(CEM43)  lesion width x length (mm)\n');
for ir = 1:3
  q0 = C(ir,1); te = Tex(q0, runs(ir,2), runs(ir,2), rhoC/(runs(ir,3)*Cb));
  fprintf('   %3.0f  %4.0f  %3.0f   %8.0f     %6.1f     %6.1f     %6.1f   %+5.2f %%   %12.3g        %5.2f x %5.2f\n', runs(ir,:), q0/(2*alpha)/1e4, q0/rhoC, T0 + Tpk(ir), T0 + te, 100*(Tpk(ir)/te - 1), D0(ir), 1e3*wd(ir), 1e3*ln(ir));
end
fprintf('\nCheck against the exact integral (q0 = 1e8 W/m^3, 5 s on, no perfusion):\n');
tt = [5 8 15]; for q = 1:3, fprintf('  t = %2d s: solver %.3f K, exact %.3f K (%+.2f %%)\n', tt(q), chk(q), Tex(1e8, tt(q), 5, Inf), 100*(chk(q)/Tex(1e8, tt(q), 5, Inf) - 1)); end
fprintf('\nPerfusion sweep, power set for an unperfused peak rise of 41 K (exact integral):\n   ton(s)  P(W)    peak rise (K) at w = 0, 5, 18, 70 kg/m^3/s      lesion width (mm)\n');
for it = 1:2, ii = 4 + 4*(it - 1) + (1:4); fprintf('   %4.0f   %5.2f   %6.1f  %6.1f  %6.1f  %6.1f                 %5.2f %5.2f %5.2f %5.2f\n', tons(it), Psw(it), Tpk(ii), 1e3*wd(ii)); end
fprintf('Perfusion time constants rhoC/(w Cb): w = 5: %.0f s, 18: %.0f s, 70: %.0f s; perfusion lengths sqrt(k/(w Cb)): %.1f, %.1f, %.1f mm\n', rhoC./(ws(2:4)*Cb), 1e3*sqrt(k./(ws(2:4)*Cb)));
%% Dose arithmetic
fprintf('\nTime to reach 240 CEM43 at constant temperature: 43 degC %.0f min, 50 degC %.1f s, 56 degC %.2f s, 60 degC %.3f s\n', 240, 240*60/2^7, 240*60/2^13, 240*60/2^17);
fprintf('Arrhenius activation energy equivalent to R = 0.5 at 43 degC: Ea = R_g T^2 ln 2 = %.0f kJ/mol\n', 8.314*316.15^2*log(2)/1e3);
%% Figure: temperature at the end of heating and the 240 CEM43 contour, focus history
figure('Position', [100 100 950 340]);
subplot(1,2,1); imagesc(1e3*S1.z, 1e3*[-fliplr(S1.r) S1.r], T0 + [fliplr(S1.Tend.') S1.Tend.'].'); axis xy; colorbar; hold on;
contour(1e3*S1.z, 1e3*[-fliplr(S1.r) S1.r], [fliplr(S1.dose.') S1.dose.'].', [240 240], 'w', 'LineWidth', 1.5);
xlabel('z - z_F (mm)'); ylabel('r (mm)'); title('T at end of 20 W, 5 s; white: 240 CEM43'); xlim([-12 12]); ylim([-4 4]);
subplot(1,2,2); plot(S1.t, T0 + S1.Tc, 'b-', 'LineWidth', 1.3); grid on; xlabel('t (s)'); ylabel('focus temperature (degC)'); title('Focus temperature');

%% m39_bowl_field_rayleigh.m  -  Focused bowl: Rayleigh integral against O'Neil, focal gain and spot size
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : (1) integrate the Rayleigh integral over a spherical bowl and compare the on-axis pressure
%           with O'Neil's closed form; (2) check the focal gain G = k h; (3) measure the focal widths
%           and compare them with the paraxial rules 1.41 lambda F# (lateral) and 9.65 lambda F#^2 (axial).
% Change  : the rows of 'cases' (f in MHz, aperture diameter and focal length in mm), c, nth, nph.
% Expect  : on-axis difference below 1e-4 of G; lateral rule within 3 %; axial rule always long: about 4-15 % for these five bowls (F# 0.75 to 1.33); it grows to 23 % at F# 0.64.
% Note    : linear, lossless, uniform normal velocity. O'Neil's integral treats each surface element as if
%           it were in a plane baffle, which is accurate when the aperture is many wavelengths wide.
c = 1540;                                      % m/s
cases = [1.2 64 64; 1.0 60 80; 0.65 100 100; 2.0 40 30; 3.0 30 40];
nth = 400; nph = 360;                          % quadrature points in polar and azimuth angle
fprintf('  f(MHz)  D(mm)  F(mm)   F#   G=kh  ka^2/2F  Rayleigh  axis err    lat -6dB (mm)  rule    ax -6dB (mm)  rule   I_f/P (W/cm^2 per W)\n');
for ic = 1:size(cases,1)
  f = cases(ic,1)*1e6; a = cases(ic,2)/2e3; F = cases(ic,3)/1e3;
  lam = c/f; k = 2*pi/lam; h = F - sqrt(F^2 - a^2); Fn = F/(2*a); G = k*h;
  thmax = asin(a/F); th = ((1:nth) - 0.5)*thmax/nth; ph = ((1:nph) - 0.5)*2*pi/nph;
  [TH, PH] = ndgrid(th, ph); dS = F^2*sin(TH)*(thmax/nth)*(2*pi/nph);
  xs = F*sin(TH).*cos(PH); ys = F*sin(TH).*sin(PH); zs = F - F*cos(TH);
  ray = @(x, z) abs(1i*k/(2*pi)*sum(sum(exp(-1i*k*sqrt((x - xs).^2 + ys.^2 + (z - zs).^2))./sqrt((x - xs).^2 + ys.^2 + (z - zs).^2).*dS)));
  oneil = @(z) abs(2*sin(k*(sqrt((z - h).^2 + a^2) - z)/2)./(1 - z/F));
  % (1) on-axis comparison at five depths around the focus, and at the focus itself
  zt = [0.6 0.8 0.9 1.1 1.3]*F; e = 0;
  for z = zt, e = max(e, abs(ray(0, z) - oneil(z))/G); end
  pF = ray(0, F);
  % (2) lateral -6 dB pressure width in the focal plane (Rayleigh integral, bisection)
  lo = 0.2*lam*Fn; hi = 1.5*lam*Fn;
  for it = 1:40, mid = (lo + hi)/2; if ray(mid, F)/pF > 0.5, lo = mid; else, hi = mid; end, end
  w6 = 2*lo;
  % (3) axial -6 dB pressure length from the O'Neil curve
  z = linspace(0.5*F, 1.8*F, 40001); p = oneil(z); [pk, ip] = max(p);
  i1 = find(p(1:ip) < pk/2, 1, 'last'); i2 = ip + find(p(ip:end) < pk/2, 1, 'first') - 1;
  l6 = z(i2) - z(i1);
  IfP = G^2/(2*pi*F*h)/1e4;                    % focal intensity per watt, W/cm^2 per W
  fprintf('  %5.2f   %4.0f   %4.0f  %5.3f %6.2f  %6.2f   %7.3f  %8.1e   %7.3f      %6.3f   %7.2f     %6.2f   %7.1f\n', ...
    f/1e6, 2e3*a, 1e3*F, Fn, G, k*a^2/(2*F), pF, e, 1e3*w6, 1e3*1.41*lam*Fn, 1e3*l6, 1e3*9.65*lam*Fn^2, IfP);
  if ic == 1, ref = struct('z', z, 'p', p, 'F', F, 'G', G, 'lam', lam, 'Fn', Fn, 'ray', ray, 'pF', pF, 'pk', pk, 'zpk', z(ip), 'h', h, 'a', a); end
end
%% Reference bowl in detail: -3 dB pressure widths (= intensity FWHM) and the peak position
r = ref; x = linspace(0, 3e-3, 121); px = zeros(size(x)); for i = 1:numel(x), px(i) = r.ray(x(i), r.F)/r.pF; end
w3 = 2*interp1(px(1:40), x(1:40), 1/sqrt(2));
i1 = find(r.p(1:find(r.p == r.pk)) < r.pk/sqrt(2), 1, 'last'); i2 = find(r.z > r.zpk & r.p < r.pk/sqrt(2), 1, 'first');
fprintf('\nReference bowl (1.2 MHz, 64 mm, F# 1): lambda = %.4f mm, h = %.3f mm, G = %.2f\n', 1e3*r.lam, 1e3*r.h, r.G);
fprintf('  intensity FWHM: lateral %.3f mm (rule 1.03 lambda F# = %.3f), axial %.2f mm (rule 7.09 lambda F#^2 = %.2f)\n', 1e3*w3, 1e3*1.029*r.lam*r.Fn, 1e3*(r.z(i2) - r.z(i1)), 1e3*7.09*r.lam*r.Fn^2);
fprintf('  axial maximum at z/F = %.4f, %.2f %% above the value at the geometric focus\n', r.zpk/r.F, 100*(r.pk/r.G - 1));
fprintf('  100 W acoustic: bowl surface intensity %.2f W/cm^2, focal intensity %.0f W/cm^2, focal pressure %.2f MPa (rho c = 1.617 MRayl)\n', ...
  100/(2*pi*r.F*r.h)/1e4, 100*r.G^2/(2*pi*r.F*r.h)/1e4, 1e-6*sqrt(2*1050*1540*100*r.G^2/(2*pi*r.F*r.h)));
%% Figure
figure('Position', [100 100 900 330]);
subplot(1,2,1); plot(1e3*r.z, r.p, 'b-', 'LineWidth', 1.3); hold on; plot(1e3*r.F, r.G, 'ro'); grid on;
xlabel('z (mm)'); ylabel('|p| / (\rho c u_0)'); title('On-axis pressure (O''Neil)'); xlim([30 110]);
subplot(1,2,2); plot(1e3*x, px, 'b-', 'LineWidth', 1.3); hold on; j = 2*besselj(1, 2*pi*x/(2*r.lam*r.Fn) + 1e-12)./(2*pi*x/(2*r.lam*r.Fn) + 1e-12); plot(1e3*x, abs(j), 'r--'); grid on;
xlabel('x (mm)'); ylabel('|p| / |p_F|'); title('Focal plane: Rayleigh (solid), 2J_1(X)/X (dashed)'); legend('Rayleigh integral', 'jinc rule');

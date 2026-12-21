%% m39_lesion_packing.m  -  Packing lesions into a target: coverage, treatment time and near-field heating
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : (1) place ellipsoidal lesions on a hexagonal raster and compute the covered fraction of the
%           target for several pitches; (2) count sonications and treatment time for a 3 cm target;
%           (3) estimate how near-field heat accumulates between sonications and what cooling time it needs.
% Change  : lesion width wl and length ll (mm), pitch factors, ton, tcool, power P, depth, F-number.
% Expect  : full coverage needs a lateral pitch near 0.75 of the lesion width when layers are half a
%           length apart; a 3 cm sphere then needs more than a thousand 2 mm lesions and several hours;
%           the near field gains a few tenths of a kelvin per sonication and loses it over minutes.
% Note    : lesions are treated as fixed, identical ellipsoids. Real lesions grow when neighbors pre-heat
%           the tissue, which is why clinical systems scan the focus and plan on accumulated dose.
wl = 2.0; ll = 8.6;                              % lesion width and length, mm (20 W, 5 s case of m39_bioheat_lesion.m)
fprintf('Single lesion: %.1f x %.1f mm ellipsoid, volume %.1f mm^3\n', wl, ll, pi/6*wl^2*ll);
%% (1) coverage of a hexagonal raster (pitch p in the focal plane, layers dz apart, alternate layers shifted)
pf = [1.0 0.866 0.8 0.75 0.7 0.6]; zf = [1.0 0.75 0.5];
n = 60; cov = zeros(numel(zf), numel(pf)); dens = cov;
for iz = 1:numel(zf)
  for ip = 1:numel(pf)
    p = pf(ip)*wl; dz = zf(iz)*ll;
    % sample one periodic cell: x in [0,p), y in [0,sqrt(3) p), z in [0, 2 dz)
    [X, Y, Z] = ndgrid(((1:n) - 0.5)*p/n, ((1:n) - 0.5)*sqrt(3)*p/n, ((1:n) - 0.5)*2*dz/n);
    in = false(size(X));
    for L = -2:3                                 % layers
      sh = mod(L, 2)*[p/2, p/(2*sqrt(3))];       % alternate layers sit over the gaps
      for i = -3:3
        for j = -3:3
          cx = i*p + j*p/2 + sh(1); cy = j*sqrt(3)/2*p + sh(2); cz = L*dz;
          in = in | (((X - cx).^2 + (Y - cy).^2)/(wl/2)^2 + (Z - cz).^2/(ll/2)^2 <= 1);
        end
      end
    end
    cov(iz, ip) = mean(in(:)); dens(iz, ip) = 1/(sqrt(3)/2*p^2*dz)*1e3;   % lesions per cm^3
  end
end
fprintf('\nCovered fraction (%%); columns: lateral pitch / lesion width = '); fprintf('%.3f ', pf); fprintf('\n');
for iz = 1:numel(zf), fprintf('  layer spacing %.2f x length: ', zf(iz)); fprintf('%6.1f ', 100*cov(iz, :)); fprintf('\n'); end
fprintf('Lesions per cm^3 at layer spacing 0.5 x length: '); fprintf('%.0f ', dens(3, :)); fprintf('\n');
% same raster with the layers NOT shifted over the gaps (layer spacing 0.5 x length): coverage is lower
covA = zeros(1, numel(pf));
for ip = 1:numel(pf)
  p = pf(ip)*wl; dz = 0.5*ll;
  [X, Y, Z] = ndgrid(((1:n) - 0.5)*p/n, ((1:n) - 0.5)*sqrt(3)*p/n, ((1:n) - 0.5)*2*dz/n); in = false(size(X));
  for L = -2:3, for i = -3:3, for j = -3:3
    cx = i*p + j*p/2; cy = j*sqrt(3)/2*p; cz = L*dz;
    in = in | (((X - cx).^2 + (Y - cy).^2)/(wl/2)^2 + (Z - cz).^2/(ll/2)^2 <= 1);
  end, end, end
  covA(ip) = mean(in(:));
end
fprintf('Covered fraction (%%), layers 0.5 x length apart, NOT shifted: '); fprintf('%6.1f ', 100*covA); fprintf('\n');
%% (2) treatment time for a 3 cm sphere
V = pi/6*3^3;                                    % cm^3
ton = 5; tcool = [0 10 20 60];
N = ceil(V*dens(3, 4));                          % pitch 0.75 w, layers 0.5 l
fprintf('\nTarget: 3 cm sphere, %.1f cm^3. Raster with pitch 0.75 w and layer spacing 0.5 l: %d sonications (%.0f times the count by volume ratio)\n', V, N, N/(V*1e3/(pi/6*wl^2*ll)));
for tc = tcool, fprintf('  ton %d s + cooling %2d s: %.1f h\n', ton, tc, N*(ton + tc)/3600); end
%% (3) near-field heating: wide beam at the skin, 2D conduction only
k = 0.5; rhoC = 3.78e6; kappa = k/rhoC; alpha = 6.908;      % W/(m K), J/(m^3 K), m^2/s, Np/m (0.5 dB/cm/MHz at 1.2 MHz)
P = 20; depth = 0.040; Fn = 1.0; Rs = depth/(2*Fn);        % W, m, -, beam radius at the skin (m)
Is = P/(pi*Rs^2);                                           % W/m^2, mean intensity at the skin
dT1 = 2*alpha*Is*ton/rhoC;                                  % K per sonication, no conduction
fprintf('\nNear field: beam radius at the skin %.0f mm, intensity %.2f W/cm^2, rise per %d s sonication %.3f K, conduction time R^2/(4 kappa) = %.0f s\n', 1e3*Rs, Is/1e4, ton, dT1, Rs^2/(4*kappa));
fprintf('  focal rise for the same sonication is about 40 K: ratio focus/near field = %.0f\n', 40.3/dT1);
fprintf('  accumulated near-field rise after N sonications (each pulse decays as 1/(1 + 4 kappa t/R^2)):\n   period(s)    N = 10     50     200    1000     N to reach +6 K\n');
for trep = [5 15 25 65]
  acc = @(N) dT1*sum(1./(1 + 4*kappa*(0:N-1)*trep/Rs^2));
  N6 = 1; while acc(N6) < 6 && N6 < 1e5, N6 = N6 + 1; end
  fprintf('   %5d     %6.2f  %6.2f  %6.2f  %6.2f       %d\n', trep, acc(10), acc(50), acc(200), acc(1000), N6);
end
%% Figure: coverage against pitch
figure('Position', [100 100 560 330]); plot(pf, 100*cov.', 'o-', 'LineWidth', 1.3); grid on; set(gca, 'XDir', 'reverse');
xlabel('lateral pitch / lesion width'); ylabel('covered fraction (%)'); legend('layers 1.0 l apart', '0.75 l', '0.5 l', 'Location', 'southeast'); title('Hexagonal raster of ellipsoidal lesions');

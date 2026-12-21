%% m38_patch_exposure.m  Fleet exposure after a vulnerability disclosure; credential search space
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : Sections 38.7 and 38.11 of Module 38 (SIMULATION, illustrative assumptions).
%   Block 1: a vulnerability becomes known on day 0. The fix is built and validated by day
%   tFix. Two release policies:
%     regular       : the fix waits for the next scheduled release; releases every 90 days,
%                     at a phase that is uniform relative to day 0 (averaged over disclosures);
%     out-of-cycle  : the fix ships on day tFix (here 30), as section 524B(b)(2)(B) asks for
%                     critical vulnerabilities that could cause uncontrolled risk.
%   After release each device installs after a delay: a fraction pNet of the fleet is connected
%   and installs after an exponential delay with mean muNet days; the rest is updated only at a
%   service visit, uniform over the next visitDays days. These are ASSUMPTIONS, not field data.
%   Output: percent of the fleet still exposed at days 30, 60, 90 and 180, and exposed
%   device-days per device over 180 days.
%   Block 2: credential search space. Bits = log2(alphabet^length); time to exhaust the space
%   at an online guess rate (unthrottled login, no lockout) and an offline rate (fast hash on a GPU rig).
% Change  : tFix, cycle, pNet, muNet, visitDays, nDev, nDisc, the rates and the policies.
% Expected (closed form, exact): mean release day 75.0 (regular) and 30.0; exposed at day 60:
%           83.8 % (regular) and 26.1 % (out-of-cycle); at day 90: 56.7 % and 14.4 %; at day 180: 8.5 %
%           and 3.3 %; device-days per device over 180 days: 100.7 and 58.7 (41.7 % fewer).
%           The simulation (GNU Octave 8, seed 38, release phase stratified over the cycle) agrees within
%           0.2 points: regular 83.9 % and 56.8 % at days 60 and 90, out of cycle 26.0 % at day 60, and
%           100.7 and 58.7 device-days. MATLAB draws different random numbers from the same seed, so its
%           last digits can differ.
% Base MATLAB / GNU Octave only. Deterministic (fixed seed). Runtime about 1 s.
clear; close all;
rand('seed', 38); randn('seed', 38);   % legacy generators: repeatable within MATLAB and within Octave (the two draw different streams)

%% Block 1: assumptions
tFix = 30;          % days from disclosure to a validated fix
cycle = 90;         % regular release cadence, days
pNet = 0.80;        % fraction of the fleet connected to an update service
muNet = 14;         % mean install delay of connected devices after release, days
visitDays = 180;    % unconnected devices: updated at a service visit, uniform over this many days
nDev = 2000;        % devices per simulated fleet
nDisc = 200;        % simulated disclosures (release phase varies for the regular policy)
H = 180; t = 0:H;   % horizon, days

exposed = zeros(2, numel(t)); devDays = zeros(2, 1); relDay = zeros(2, nDisc);
for pol = 1:2
  for d = 1:nDisc
    if pol == 1
      phase = cycle * (d - 0.5) / nDisc;                  % first scheduled release after day 0, stratified over the cycle (a random phase would add about 2 points of noise)
      rel = phase + cycle * ceil(max(0, tFix - phase) / cycle);   % first release on or after tFix
    else
      rel = tFix;
    end
    relDay(pol, d) = rel;
    net = rand(nDev, 1) < pNet;
    delay = net .* (-muNet * log(rand(nDev, 1))) + (~net) .* (visitDays * rand(nDev, 1));
    tInst = rel + delay;
    exposed(pol, :) = exposed(pol, :) + mean(bsxfun(@gt, tInst, t), 1);
    devDays(pol) = devDays(pol) + mean(min(tInst, H));
  end
end
exposed = 100 * exposed / nDisc; devDays = devDays / nDisc;

names = {'regular 90-day cycle', 'out-of-cycle at day 30'};
fprintf('Fleet exposure after disclosure (simulation; %d disclosures x %d devices)\n', nDisc, nDev);
fprintf('Assumptions: fix validated on day %d; %.0f %% of devices connected, install delay exponential, mean %d d;\n', tFix, 100 * pNet, muNet);
fprintf('             the other %.0f %% updated at a service visit, uniform over %d d; release cadence %d d.\n', 100 * (1 - pNet), visitDays, cycle);
fprintf('%-24s %9s %8s %8s %8s %8s %14s\n', 'policy', 'release', 'day 30', 'day 60', 'day 90', 'day 180', 'device-days');
for pol = 1:2
  fprintf('%-24s %8.1fd %7.1f%% %7.1f%% %7.1f%% %7.1f%% %14.1f\n', names{pol}, mean(relDay(pol, :)), ...
          exposed(pol, t == 30), exposed(pol, t == 60), exposed(pol, t == 90), exposed(pol, t == 180), devDays(pol));
end
fprintf('Curve (percent exposed) every 15 days, for plotting:\n  day     ');
fprintf('%6d', t(1:15:end)); fprintf('\n');
short = {'regular', 'oocycle'};
for pol = 1:2, fprintf('  %-7s ', short{pol}); fprintf('%6.1f', exposed(pol, 1:15:end)); fprintf('\n'); end
fprintf('Out-of-cycle release cuts exposed device-days by %.0f %%.\n', 100 * (1 - devDays(2) / devDays(1)));
fprintf('Even a fix released on day 30 leaves %.1f %% of the fleet exposed on day 60: release is not installation.\n', exposed(2, t == 60));

%% Block 1b: closed form (exact) for the same assumptions, to compare with the simulation
% A device released to on day r is exposed at day t >= r with probability
%   E(t - r) = pNet exp(-(t - r)/muNet) + (1 - pNet) (1 - (t - r)/visitDays),  0 <= t - r <= visitDays
% (1 before release, 0 after the service interval). Regular cycle: r uniform on [tFix, tFix + cycle].
rg = linspace(tFix, tFix + cycle, 9001);
Ef = @(u) (u < 0) + (u >= 0) .* (pNet * exp(-max(u, 0) / muNet) + (1 - pNet) * max(0, 1 - max(u, 0) / visitDays));
ex = zeros(2, numel(t));
for k = 1:numel(t), ex(1, k) = 100 * mean(Ef(t(k) - rg)); ex(2, k) = 100 * Ef(t(k) - tFix); end
ddx = [trapz(t, ex(1, :)), trapz(t, ex(2, :))] / 100;
fprintf('\nClosed form (exact) for the same assumptions\n');
for pol = 1:2
  fprintf('%-24s %8.1fd %7.1f%% %7.1f%% %7.1f%% %7.1f%% %14.1f\n', names{pol}, [(tFix + cycle / 2), tFix](pol), ...
          ex(pol, t == 30), ex(pol, t == 60), ex(pol, t == 90), ex(pol, t == 180), ddx(pol));
end
fprintf('Closed form: out-of-cycle release cuts exposed device-days by %.1f %%.\n', 100 * (1 - ddx(2) / ddx(1)));
fprintf('Largest difference between simulation and closed form: %.1f points (curves, every day).\n', max(abs(exposed(:) - ex(:))));

% Sensitivity of the out-of-cycle policy to each lever (closed form), one change at a time
fprintf('\nOut-of-cycle release on day %d: one change at a time (closed form)\n', tFix);
fprintf('%-34s %9s %9s %12s\n', 'change', 'day 60', 'day 90', 'device-days');
sens = {'baseline', pNet, muNet, visitDays; 'connected share 0.95', 0.95, muNet, visitDays; ...
        'install delay halved (7 d)', pNet, muNet / 2, visitDays; 'service interval halved (90 d)', pNet, muNet, visitDays / 2; ...
        'every device connected', 1, muNet, visitDays};
for k = 1:size(sens, 1)
  pk = sens{k, 2}; mk = sens{k, 3}; vk = sens{k, 4};
  Ek = @(u) (u < 0) + (u >= 0) .* (pk * exp(-max(u, 0) / mk) + (1 - pk) * max(0, 1 - max(u, 0) / vk));
  fprintf('%-34s %8.1f%% %8.1f%% %12.1f\n', sens{k, 1}, 100 * Ek(60 - tFix), 100 * Ek(90 - tFix), trapz(t, Ek(t - tFix)));
end

%% Block 2: credential search space (bits and time to exhaust)
pol2 = {'4-digit PIN', 10, 4; '8 lower-case letters', 26, 8; '4 random words (7776-word list)', 7776, 4; '128-bit device-unique key', 2, 128};
rOn = 10;           % online guesses per second (unthrottled login, no lockout)
rOff = 1e10;        % offline guesses per second (fast unsalted hash on a GPU rig)
fprintf('\nCredential search space (assumed rates: online %g guesses/s, offline %g guesses/s)\n', rOn, rOff);
fprintf('%-34s %7s %16s %16s\n', 'policy', 'bits', 'online exhaust', 'offline exhaust');
fmt = @(s) sprintf('%s', s);
for k = 1:size(pol2, 1)
  bits = pol2{k, 3} * log2(pol2{k, 2});
  N = pol2{k, 2} ^ pol2{k, 3};
  tt = [N / rOn, N / rOff];
  str = cell(1, 2);
  for j = 1:2
    s = tt(j);
    if s < 120, str{j} = sprintf('%.3g s', s);
    elseif s < 2 * 86400, str{j} = sprintf('%.3g h', s / 3600);
    elseif s < 2 * 365.25 * 86400, str{j} = sprintf('%.3g days', s / 86400);
    else, str{j} = sprintf('%.3g years', s / (365.25 * 86400)); end
  end
  fprintf('%-34s %7.1f %16s %16s\n', pol2{k, 1}, bits, str{1}, str{2});
end

figure('Color', 'w');
plot(t, exposed(1, :), 'LineWidth', 1.6); hold on; plot(t, exposed(2, :), 'LineWidth', 1.6);
plot([30 30], [0 100], 'k:'); plot([60 60], [0 100], 'k:');
xlabel('days after the manufacturer learns of the vulnerability'); ylabel('fleet still exposed, %');
legend(names, 'Location', 'southwest'); title('Release is not installation: fleet exposure (illustrative)'); grid on;

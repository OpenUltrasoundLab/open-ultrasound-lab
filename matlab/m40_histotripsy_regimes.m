% m40_histotripsy_regimes.m  -  Module 40, Sections 40.5 and 40.6
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Shock heating, time to boil and the mean heating of a pulse train (equations 40.9, 40.10),
% and the classification used by Demo 40.4: no boiling / boiling histotripsy / thermal dose,
% plus the dose of one pulse that stops short of boiling.
% Part 1: heating rate (weak-shock term (39.16) alone, as in Module 39) and time to boil, without
%         conduction and with conduction out of the shocked zone.
% Part 2: the mean-heating law (40.9) against the exact solution for a train of pulses,
%         for a long Gaussian zone (the law is exact on average) and for a short one (upper estimate).
% Part 3: regime table for six pulse sequences, with the dose of one pulse at the center of the zone.
% Part 4: the shortest pulse whose own dose reaches 240 CEM43 although it does not boil.
% Base MATLAB / Octave, no toolboxes.
clear; close all;
c = 1540; rho = 1050; rhoC = 3.78e6; kth = 0.5; kap = kth/rhoC; beta = 4.0; T0 = 37;
sh = 0.10e-3;                                 % 1/e radius of the shocked zone (ASSUMED), m
Texp = 20;                                    % exposure time at one position, s

Hs = @(A, f) beta*f.*A.^3/(6*rho^2*c^4);                       % weak-shock heating (39.16), W/m^3
Ht = Hs;                                                       % heating rate used below (no second term, see 40.10)
tc = sh^2/(4*kap);                                             % conduction time of the shocked zone (40.9), s
tb0 = @(A, f) rhoC*(100 - T0)./Ht(A, f);                       % time to boil without conduction (40.10), s
tb = @(A, f) tc*(exp(tb0(A, f)/tc) - 1);                       % time to boil with conduction out of the zone, s

% ---------- Part 1 ----------
fprintf('Part 1: heating and time to boil (40.10), zone radius %.2f mm, tau_c = %.1f ms\n   A_s (MPa)  f (MHz)   H (kW/cm3)   H/rhoC (K/s)   t_b no conduction (ms)   t_b with conduction (ms)   t_b/tau_c   deposit (K)\n', sh*1e3, tc*1e3);
S = [70 2; 98 1; 80 1; 50 1; 66 3.4; 40 1; 30 1; 20 1; 120 1];
for i = 1:size(S, 1)
    A = S(i, 1)*1e6; f = S(i, 2)*1e6;
    fprintf('   %7.0f   %6.1f   %10.2f   %12.0f   %18.2f   %22.4g   %12.3f   %9.1f\n', S(i, 1), S(i, 2), Ht(A, f)/1e9, Ht(A, f)/rhoC, tb0(A, f)*1e3, tb(A, f)*1e3, tb0(A, f)/tc, Ht(A, f)/rhoC*tb(A, f));
end
fprintf('   (the last column is the heating up to the time of boiling: 63 K plus what conduction removes meanwhile; use t_b without conduction only when t_b/tau_c is below about 0.25)\n');

% ---------- Part 2: mean-heating law against the exact pulse train ----------
% One pulse heats the zone at the rate m_p (K/s) for the time th.  For a Gaussian zone of 1/e radius sh
% and 1/e half-length sz, the center temperature at a time u after an instantaneous deposit dT is
%     dT / ((1 + u/tc) sqrt(1 + u/tz)),   tc = sh^2/(4 kappa), tz = sz^2/(4 kappa).
% The exact train is the sum over pulses of the integral of this kernel over the heating time.
A = 70e6; f = 2e6; tau = 10e-3; th = min(tau, tb(A, f)); mp = Ht(A, f)/rhoC;       % boiling pulse: heats until it boils (with conduction)
fprintf('\nPart 2: 70 MPa shock at 2 MHz, 10 ms pulses; heating stops at t_b = %.2f ms; zone radius %.2f mm, tau_c = %.1f ms\n', th*1e3, sh*1e3, tc*1e3);
fprintf('   pulses/s   law (40.9)   exact, long zone: mean of last period   just before a pulse   exact, zone 10 radii long (mean)\n');
figure; hold on;
for prf = [1 2 3]
    mbar = mp*th*prf; law = mbar*tc*log(1 + Texp/tc);
    np = round(Texp*prf); tk = (0:np-1)/prf;                       % pulse start times
    te = linspace(Texp - 1/prf, Texp, 2001);                       % last period
    Tl = zeros(size(te)); Ts = Tl; tz = (10*sh)^2/(4*kap);
    for k = 1:np
        u1 = te - tk(k); u0 = max(u1 - th, 0); on = u1 > 0;        % time since the start and the end of the heating of pulse k
        Tl = Tl + on.*mp*tc.*(log(1 + max(u1, 0)/tc) - log(1 + u0/tc));
        % short zone: integrate the kernel numerically (substitution-free Simpson on 200 intervals)
        for q = find(on)
            uu = linspace(u0(q), u1(q), 201); g = 1./((1 + uu/tc).*sqrt(1 + uu/tz)); w = ones(1, 201); w(2:2:200) = 4; w(3:2:199) = 2;
            Ts(q) = Ts(q) + mp*sum(w.*g)*(uu(2) - uu(1))/3;
        end
    end
    fprintf('   %5.0f   %9.2f K   %14.2f K   %24.2f K   %18.2f K\n', prf, law, mean(Tl(1:end-1)), Tl(1), mean(Ts(1:end-1)));
    plot(te - te(1), Tl, 'LineWidth', 1.3);
end
grid on; xlabel('time within the last period (s)'); ylabel('focus temperature rise (K)'); title('Exact pulse train, long zone: 1, 2 and 3 pulses per second');
fprintf('   (the law gives the time average of the exact long-zone solution; a short zone is cooler, so the law is an upper estimate)\n');

% ---------- Part 3: regime table (Demo 40.4) ----------
% thermal dose CEM43 of the mean temperature (22.4): R = 0.5 above 43 C, 0.25 below
tt = ((1:400) - 0.5)/400*Texp;
dose = @(mbar) sum((0.5*(T0 + mbar*tc*log(1 + tt/tc) >= 43) + 0.25*(T0 + mbar*tc*log(1 + tt/tc) < 43)).^(43 - (T0 + mbar*tc*log(1 + tt/tc))))*Texp/400/60;
lo = -3; hi = 5; for it = 1:60, mid = 0.5*(lo + hi); if dose(10^mid) >= 240, hi = mid; else, lo = mid; end, end
mstar = 10^hi;
cem = @(T) (0.5*(T >= 43) + 0.25*(T < 43)).^(43 - T);
Tu = @(u, tau, mp) T0 + mp*tc*(log(1 + u/tc) - (u > tau).*log(1 + max(u - tau, 0)/tc));      % center of the zone: source on from 0 to tau
ua1 = @(tau) [linspace(0, tau, 201), tau + 1e-6*(2e7).^((1:300)/300)];                       % heating phase, then log-spaced cool-down to 20 s
dose1 = @(tau, mp) sum(cem(Tu(0.5*(ua1(tau)(1:end-1) + ua1(tau)(2:end)), tau, mp)).*diff(ua1(tau)))/60;   % CEM43 of one pulse incl. cool-down
fprintf('\nPart 3: zone radius %.2f mm, %d s per position: 240 CEM43 needs a mean heating of %.1f K/s (%.2f boiling pulses per second at the deposit of 70 MPa, 2 MHz)\n', sh*1e3, Texp, mstar, mstar/(Ht(70e6, 2e6)/rhoC*tb(70e6, 2e6)));
fprintf('   A_s   f    pulse      rate     duty     t_b      one pulse: rise  CEM43     mean T    CEM43(mean)  regime\n');
seq = [70 2 10e-3 1; 70 2 10e-3 3; 70 2 1e-3 1; 80 1 5e-6 200; 80 1 5e-6 1000; 40 1 10e-3 1];
for i = 1:size(seq, 1)
    A = seq(i, 1)*1e6; f = seq(i, 2)*1e6; tau = seq(i, 3); prf = seq(i, 4);
    t_b = tb(A, f); mp = Ht(A, f)/rhoC; mbar = mp*min(tau, t_b)*prf; dT = mbar*tc*log(1 + Texp/tc); D = dose(mbar);
    boils = tau >= t_b; therm = D >= 240;
    if boils, rise1 = NaN; D1 = NaN; coag = false; else, rise1 = mp*tc*log(1 + tau/tc); D1 = dose1(tau, mp); coag = D1 >= 240; end
    if boils && therm, r = 'boiling + thermal dose'; elseif therm, r = 'thermal dose'; elseif boils, r = 'boiling histotripsy'; elseif coag, r = 'no boiling, each pulse coagulates the zone'; else, r = 'no boiling, no thermal dose'; end
    if boils, s1 = sprintf('%9s  ', 'boils'); s2 = sprintf('%9s', 'boils'); else, s1 = sprintf('%7.3f K  ', rise1); s2 = sprintf('%9.2e', D1); end
    fprintf('   %3.0f  %3.1f  %8.3f ms  %5.0f Hz  %6.3f %%  %6.2f ms  %s%s  %6.1f C  %9.2e  %s\n', seq(i, 1), seq(i, 2), tau*1e3, prf, 100*tau*prf, t_b*1e3, s1, s2, T0 + dT, D, r);
end

% ---------- Part 4: how long can a pulse be before it coagulates without boiling? ----------
A = 70e6; f = 2e6; mp = Ht(A, f)/rhoC; lo = log(1e-6); hi = log(tb(A, f));
for it = 1:40, mid = 0.5*(lo + hi); if dose1(exp(mid), mp) >= 240, hi = mid; else, lo = mid; end, end
fprintf('\nPart 4: 70 MPa at 2 MHz, zone radius %.2f mm: one pulse of %.3f ms (rise %.1f K at the center) already gives 240 CEM43; boiling needs %.2f ms\n', sh*1e3, exp(hi)*1e3, mp*tc*log(1 + exp(hi)/tc), tb(A, f)*1e3);

% m40_keller_miksis_collapse.m  -  Module 40, Sections 40.3 and 40.4
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Keller-Miksis equation (40.8) for a free gas nucleus in water, integrated with an
% adaptive Runge-Kutta-Fehlberg 4(5) method written out below (base MATLAB / Octave).
% Checks: (1) Rayleigh collapse time of an empty cavity (40.6); (2) Blake threshold (40.3)
% against a slow pressure ramp; (3) a 2.5 nm nucleus in one tensile half-cycle;
% (4) a bubble in a lithotripter pulse (40.11); (5) the probability curve (40.4), (40.5).
% Gas law: isothermal for R >= R0, adiabatic (1.4) for R < R0.  Not valid at the last
% instant of a violent collapse (see the note of equation 40.8).
clear; close all;
L.rho = 998; L.c = 1482; L.p0 = 101325; L.pv = 2339; L.sig = 0.0728; L.mu = 1.0e-3; L.gam = 1.4;
E = L; E.sig = 0; E.mu = 0; E.c = 1e12; E.pv = 0;                    % ideal liquid for the empty-cavity test
rayl  = @(Rmax) 0.91468*Rmax*sqrt(L.rho/(L.p0 - L.pv));              % (40.6)
blake = @(R0) L.p0 - L.pv + 4*L.sig/3*sqrt(2*L.sig./(3*(L.p0 + 2*L.sig./R0 - L.pv).*R0.^3));   % (40.3)
rcrit = @(R0) sqrt(3*(L.p0 + 2*L.sig./R0 - L.pv).*R0.^3/(2*L.sig));
% drive pressures: each returns [p, dp/dt]
p_none  = @(t) [0 0];
p_ramp  = @(t, pa, Tr) [-pa*min(t/Tr, 1), -pa/Tr*(t < Tr)];
p_half  = @(t, pa, f) (t > 0 && t < 0.5/f)*[-pa*sin(2*pi*f*t), -pa*2*pi*f*cos(2*pi*f*t)];
tL = 1.1e-6; fL = 83.3e3; wL = 2*pi*fL;
p_litho = @(t, pp) (t > 0)*2*pp*exp(-t/tL)*[cos(wL*t + pi/3), -cos(wL*t + pi/3)/tL - wL*sin(wL*t + pi/3)];

% ---------- list of runs: {label, R0, drive, T, liquid, gas on, tolerance, start radius, start time} ----------
Rm = 100e-6; tRe = 0.91468*Rm*sqrt(E.rho/E.p0);
runs = {};
runs{end+1} = {'empty', Rm, p_none, 0.9995*tRe, E, 0, 1e-9, Rm, 0};
for R0 = [0.5e-6 5e-6]
    Tr = 400*R0*sqrt(L.rho/L.p0) + 2e-6;
    runs{end+1} = {'ramp99',  R0, @(t) p_ramp(t, 0.99*blake(R0), Tr), 3*Tr, L, 1, 1e-8, R0, 0};
    runs{end+1} = {'ramp102', R0, @(t) p_ramp(t, 1.02*blake(R0), Tr), 3*Tr, L, 1, 1e-8, R0, 0};
end
% a 2.5 nm nucleus is stiff and overdamped: start the dynamic run when the tension reaches 0.98 p_B,
% from the quasi-static radius at that moment (as the page does)
R0n = 2.5e-9; pan = 28e6; fn = 1.1e6; pBn = blake(R0n);
t0n = asin(0.98*pBn/pan)/(2*pi*fn);
Rsn = fzero(@(R) (L.p0 + 2*L.sig/R0n - L.pv)*(R0n/R)^3 + L.pv - 2*L.sig/R - L.p0 + 0.98*pBn, [R0n, rcrit(R0n)]);
runs{end+1} = {'nucleus', R0n, @(t) p_half(t, pan, fn), 45e-6, L, 1, 1e-7, Rsn, t0n};
for R0 = [1e-6 3e-6 10e-6]
    runs{end+1} = {'litho', R0, @(t) p_litho(t, 40e6), 200e-6, L, 1, 1e-7, R0, 0};
end

% ---------- Keller-Miksis (40.8), adaptive Runge-Kutta-Fehlberg 4(5) ----------
res = cell(size(runs));
for q = 1:numel(runs)
    c = runs{q}; R0 = c{2}; pac = c{3}; T = c{4}; Q = c{5}; gas = c{6}; rtol = c{7};
    pg0 = gas*(Q.p0 + 2*Q.sig/R0 - Q.pv); pvq = gas*Q.pv;
    % wall acceleration; gas isothermal for R >= R0, adiabatic below
    acc = @(t, R, U, a) (-1.5*U^2*(1 - U/(3*Q.c)) ...
        + (1 + U/Q.c)*(pg0*(R0/R)^(3*(1 + (Q.gam-1)*(R < R0))) + pvq - 2*Q.sig/R - 4*Q.mu*U/R - Q.p0 - a(1))/Q.rho ...
        + R/(Q.rho*Q.c)*((-3*(1 + (Q.gam-1)*(R < R0))*pg0*(R0/R)^(3*(1 + (Q.gam-1)*(R < R0)))/R + 2*Q.sig/R^2 + 4*Q.mu*U/R^2)*U - a(2))) ...
        /((1 - U/Q.c)*R + 4*Q.mu/(Q.rho*Q.c));
    t = c{9}; R = c{8}; U = 0; h = 1e-12; n = 1; cap = 300000; Rpk = R; ts = zeros(1, cap); Rs = ts; ts(1) = t; Rs(1) = R;
    while t < T && n < cap
        h = min(h, T - t);
        k1R = U;   k1U = acc(t, R, U, pac(t));
        R2 = R + h*k1R/4;  U2 = U + h*k1U/4;
        k2R = U2;  k2U = acc(t + h/4, R2, U2, pac(t + h/4));
        R3 = R + h*(3*k1R + 9*k2R)/32;  U3 = U + h*(3*k1U + 9*k2U)/32;
        k3R = U3;  k3U = acc(t + 3*h/8, R3, U3, pac(t + 3*h/8));
        R4 = R + h*(1932*k1R - 7200*k2R + 7296*k3R)/2197;  U4 = U + h*(1932*k1U - 7200*k2U + 7296*k3U)/2197;
        k4R = U4;  k4U = acc(t + 12*h/13, R4, U4, pac(t + 12*h/13));
        R5 = R + h*(439*k1R/216 - 8*k2R + 3680*k3R/513 - 845*k4R/4104);  U5 = U + h*(439*k1U/216 - 8*k2U + 3680*k3U/513 - 845*k4U/4104);
        k5R = U5;  k5U = acc(t + h, R5, U5, pac(t + h));
        R6 = R + h*(-8*k1R/27 + 2*k2R - 3544*k3R/2565 + 1859*k4R/4104 - 11*k5R/40);  U6 = U + h*(-8*k1U/27 + 2*k2U - 3544*k3U/2565 + 1859*k4U/4104 - 11*k5U/40);
        k6R = U6;  k6U = acc(t + h/2, R6, U6, pac(t + h/2));
        Rn = R + h*(16*k1R/135 + 6656*k3R/12825 + 28561*k4R/56430 - 9*k5R/50 + 2*k6R/55);
        Un = U + h*(16*k1U/135 + 6656*k3U/12825 + 28561*k4U/56430 - 9*k5U/50 + 2*k6U/55);
        eR = h*(k1R/360 - 128*k3R/4275 - 2197*k4R/75240 + k5R/50 + 2*k6R/55);
        eU = h*(k1U/360 - 128*k3U/4275 - 2197*k4U/75240 + k5U/50 + 2*k6U/55);
        if min([R2 R3 R4 R5 R6 Rn]) > 0 && isfinite(Un)
            err = max(abs(eR)/(rtol*max(abs(R), abs(Rn))), abs(eU)/(rtol*max([abs(U), abs(Un), 1e-3])));
        else
            err = 1e6;
        end
        if err <= 1, t = t + h; R = Rn; U = Un; n = n + 1; ts(n) = t; Rs(n) = R; end
        Rpk = max(Rpk, R);
        if Rpk > 20*R0 && R < 0.02*Rpk, break; end          % collapsed to 2 % of the largest radius: stop (the time left is below 1e-4 of the collapse time)
        h = h*min(5, max(0.2, 0.9*max(err, 1e-10)^(-0.2)));
        if h < 1e-22, break; end
    end
    ts = ts(1:n); Rs = Rs(1:n); [Rmax, im] = max(Rs); j = im; while j < n && Rs(j+1) <= Rs(j), j = j + 1; end
    tmax = ts(im);
    if im > 1 && im < n                                    % the maximum is flat: locate it with a parabola through three steps
        pf = polyfit(ts(im-1:im+1) - ts(im), Rs(im-1:im+1), 2); tmax = ts(im) - pf(2)/(2*pf(1)); Rmax = polyval(pf, tmax - ts(im));
    end
    res{q} = struct('t', ts, 'R', Rs, 'Rmax', Rmax, 'tmax', tmax, 'tmin', ts(j), 'n', n, 'j', j);
end

% ---------- (1) empty cavity ----------
r = res{1}; k = r.n; a = r.R(k)^2.5; b = r.R(k-20)^2.5;       % R ~ (tc - t)^(2/5) near the end
tc = r.t(k) + a*(r.t(k) - r.t(k-20))/(b - a);
fprintf('(1) empty cavity: collapse time / (Rmax sqrt(rho/p)) = %.5f  (Rayleigh: 0.91468)\n', tc/(Rm*sqrt(E.rho/E.p0)));
fprintf('    in water at 1 atm: %.4f us per um; 100 um -> %.2f us, 1 mm -> %.1f us\n', rayl(1e-6)*1e6, rayl(100e-6)*1e6, rayl(1e-3)*1e6);
% ---------- (2) Blake threshold ----------
fprintf('(2) Blake threshold (40.3) and small-nucleus form 0.77 sigma/R0:\n');
for R0 = [2e-9 2.5e-9 10e-9 100e-9 1e-6 10e-6]
    fprintf('    R0 = %8.1f nm: p_B = %7.3f MPa, 0.77 sigma/R0 = %7.3f MPa, critical radius %.2f R0\n', R0*1e9, blake(R0)/1e6, 0.7698*L.sig/R0/1e6, rcrit(R0)/R0);
end
fprintf('    slow ramp to 0.99 and 1.02 of p_B (largest radius / R0):\n');
for m = 1:2
    a = res{2*m}; b = res{2*m+1}; R0 = runs{2*m}{2};
    fprintf('    R0 = %6.0f nm: 0.99 p_B -> %.2f R0 (bounded), 1.02 p_B -> %.0f R0 (runs away)\n', R0*1e9, a.Rmax/R0, b.Rmax/R0);
end
% ---------- (3) nanometer nucleus ----------
r = res{6};
fprintf('(3) R0 = 2.5 nm, 28 MPa half-cycle, 1.1 MHz: Rmax = %.1f um at %.2f us; collapse %.2f us later;\n', r.Rmax*1e6, r.tmax*1e6, (r.tmin - r.tmax)*1e6);
fprintf('    Rayleigh time %.2f us, ratio %.4f; stored energy %.2e J\n', rayl(r.Rmax)*1e6, (r.tmin - r.tmax)/rayl(r.Rmax), 4/3*pi*r.Rmax^3*(L.p0 - L.pv));
figure; semilogy(r.t(1:r.j)*1e6, r.R(1:r.j)*1e6, 'LineWidth', 1.4); grid on; xlabel('time (\mus)'); ylabel('radius (\mum)');
title('2.5 nm nucleus, one tensile half-cycle of 28 MPa at 1.1 MHz');
% ---------- (4) lithotripter pulse (40.11) ----------
tt = (0:1e-9:20e-6); p = 2*exp(-tt/tL).*cos(wL*tt + pi/3);
[pmin, imin] = min(p); izero = find(p < 0, 1);
fprintf('(4) pulse (40.11): zero crossing %.2f us, tensile peak %.3f p+ at %.2f us; int p^2 dt = %.4f (p+)^2 us\n', tt(izero)*1e6, pmin, tt(imin)*1e6, sum(p.^2)*1e-9*1e6);
fprintf('    p+ = 40 MPa: tensile peak %.1f MPa, PII = %.3f mJ/mm^2\n', pmin*40, sum(p.^2)*1e-9*(40e6)^2/1.5e6*1e-3);
for m = 7:9
    r = res{m};
    fprintf('    R0 = %4.0f um: Rmax = %.0f um, collapse %.0f us after arrival (2 Rayleigh times: %.0f us)\n', runs{m}{2}*1e6, r.Rmax*1e6, r.tmin*1e6, 2*rayl(r.Rmax)*1e6);
end
% ---------- (5) probability of cavitation (40.4), (40.5): Maxwell et al. 2013, Table 2 ----------
pt = 27.4; st = 1.3;                                      % distilled water, MPa
P = @(p) 0.5*(1 + erf((p - pt)/(sqrt(2)*st)));
p1 = fzero(@(p) P(p) - 0.01, pt - 3); p99 = fzero(@(p) P(p) - 0.99, pt + 3);
fprintf('(5) water: P(pt - s) = %.4f, P(pt + s) = %.4f; 1 %% at %.2f MPa, 99 %% at %.2f MPa (span %.2f)\n', P(pt-st), P(pt+st), p1, p99, p99-p1);
fprintf('    24 MPa: one pulse %.4f, 100 pulses %.3f, 1000 pulses %.3f\n', P(24), 1-(1-P(24))^100, 1-(1-P(24))^1000);

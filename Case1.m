%% Aashna Gajaria HW1 Case 1: Earth and 99942 Apophis 

clear; clc;

% Convert
AU_to_km = 149597870.7;

% Keplarian Orbital Elements on 01/01/2026
% Earth
a1 = 1.4765067E+08; % km
e1 = 9.1669995E-03;
i1 = deg2rad(4.2422693E-03);
w1 = deg2rad(66.4375167);
O1 = deg2rad(14.760836);

% Apophis
a2 = 1.3793939E+08; % km
e2 = 1.9097084E-01;
i2 = deg2rad(3.3356539);
w2 = deg2rad(129.19949);
O2 = deg2rad(203.81969);

% Position Vector r(f)
get_r = @(f, a, e, i, w, O) ( (a*(1-e^2))/(1+e*cos(f)) ) * ...
    [cos(O)*cos(w+f) - sin(O)*sin(w+f)*cos(i);
     sin(O)*cos(w+f) + cos(O)*sin(w+f)*cos(i);
     sin(w+f)*sin(i)];

% Distance Squared 
distSq = @(f) norm(get_r(f(1), a1, e1, i1, w1, O1) - ...
                   get_r(f(2), a2, e2, i2, w2, O2))^2;

% Global Minimum 
N = 200; 
f_range = linspace(0, 2*pi, N);
[F1, F2] = meshgrid(f_range, f_range);
D_grid = zeros(N, N);

for m = 1:N
    for n = 1:N
        D_grid(m,n) = distSq([F1(m,n), F2(m,n)]);
    end
end

[minSqVal, idx] = min(D_grid(:));
[row, col] = ind2sub(size(D_grid), idx);
f_guess = [F1(row,col), F2(row,col)];

% Optimization
options = optimset('TolX', 1e-12, 'TolFun', 1e-12, 'Display', 'off');
[f_min, d2_min] = fminsearch(distSq, f_guess, options);

% Results
moid_km = sqrt(d2_min);
moid_au = moid_km / AU_to_km;

fprintf('\n--- Results of Case 1: Earth & 99942 Apophis ---\n');
fprintf('True Anomaly Earth (f1):   %.6f rad\n', mod(f_min(1), 2*pi));
fprintf('True Anomaly Apophis (f2): %.6f rad\n', mod(f_min(2), 2*pi));
fprintf('MOID (km):                 %.4f km\n', moid_km);
fprintf('MOID (AU):                 %.10f AU\n', moid_au);
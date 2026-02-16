%% Aashna Gajaria HW1 Case 4: Earth and 3I/ATLAS 

clear; clc;

% Convert
AU_to_km = 149597870.7;

% Keplarian Orbital Elements on 01/01/2026
% Earth 
a1 = 1.4765067E+08; 
e1 = 9.1669995E-03;
i1 = deg2rad(4.2422693E-03);
w1 = deg2rad(66.4375167);
O1 = deg2rad(14.760836);

% 3I/ATLAS
a2 = -3.9552667E+07; 
e2 = 6.1469268;
i2 = deg2rad(175.12507);
w2 = deg2rad(128.17255);
O2 = deg2rad(322.28906);

% Position Vector r(f)
get_r = @(f, a, e, i, w, O) ( (a*(1-e^2))/(1+e*cos(f)) ) * ...
    [cos(O)*cos(w+f) - sin(O)*sin(w+f)*cos(i);
     sin(O)*cos(w+f) + cos(O)*sin(w+f)*cos(i);
     sin(w+f)*sin(i)];

% Distance Squared  
distSq = @(f) norm(get_r(f(1), a1, e1, i1, w1, O1) - ...
                   get_r(f(2), a2, e2, i2, w2, O2))^2;

% Hyperbolic Bound
f2_limit = acos(-1/e2); % Asymptote limit

% Global Minimum 
N = 300;
f1_range = linspace(0, 2*pi, N);
f2_range = linspace(-f2_limit + 0.01, f2_limit - 0.01, N); 
[F1, F2] = meshgrid(f1_range, f2_range);
D_grid = zeros(N, N);

for m = 1:N
    for n = 1:N
        D_grid(m,n) = distSq([F1(m,n), F2(m,n)]);
    end
end

[~, idx] = min(D_grid(:));
[row, col] = ind2sub(size(D_grid), idx);
f_guess = [F1(row,col), F2(row,col)];

% Optimization
options = optimset('TolX', 1e-12, 'TolFun', 1e-12, 'Display', 'off');
[f_min, d2_min] = fminsearch(distSq, f_guess, options);

% Results
moid_km = sqrt(d2_min);
moid_au = moid_km / AU_to_km;

fprintf('\n--- Results of Case 4: Earth & 3I/ATLAS ---\n');
fprintf('True Anomaly Earth (f1):    %.6f rad\n', mod(f_min(1), 2*pi));
fprintf('True Anomaly 3I/ATLAS (f2): %.6f rad\n', f_min(2));
fprintf('MOID (km):                  %.4f km\n', moid_km);
fprintf('MOID (AU):                  %.10f AU\n', moid_au);
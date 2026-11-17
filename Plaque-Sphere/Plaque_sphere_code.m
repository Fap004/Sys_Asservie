clc; close all; clear;

nom_modele = 'Plaque_sphere_simulink';         % nom du .slx (sans extension)

%% ===================== 1. IDENTIFICATION DU MOTEUR =====================
load('data_1v_4-09_100hz.mat');
t_omega = tsimu(1:end-1) + diff(tsimu)/2;
t0      = tsimu(find(Vm > 0.5, 1));
idx     = t_omega >= t0 + 0.5;
K_omega = mean(omega_c(idx));                  % gain statique (deg/s)
K_rad   = K_omega*(pi/180);

omega_63 = 0.63*K_omega;
i2 = find(t_omega >= t0 & omega_c >= omega_63, 1);
i1 = max(1, i2-1);
t_63 = t_omega(i1) + (omega_63 - omega_c(i1))*(t_omega(i2)-t_omega(i1)) ...
       /(omega_c(i2)-omega_c(i1));
tau  = t_63 - t0;

%% ===================== 2. PARAMETRES PLAQUE-SPHERE =====================
n_m = 0.69;  K_t = 0.0076830;  K_m = 0.0076776;
J_eq = 0.0017728;  n_g = 0.9;  K_g = 70;  J_m = 3.9001e-7;
B_eq = J_eq/tau;
R_m  = (n_m*K_t*n_g*K_g)/(K_rad*B_eq);
A_m  = (n_m*K_t*n_g*K_g)/R_m;

m_s = 0.0030;
r_s = 0.019625;
J_s = (2/3)*m_s*r_s^2;                         % sphere creuse
g   = 9.81;

L_plaque = 0.2750;
L_levier = L_plaque/2;                         % support au centre
r_arm    = 0.0254;

fac  = m_s/(m_s + J_s/r_s^2);                  % 3/5 pour sphere creuse
K_bb = fac*g*r_arm/L_levier;

%% ===================== 3. MODELE D'ETAT : UN AXE =====================
A = [0 1 0 0;
     0 0 K_bb 0;
     0 0 0 1;
     0 0 0 -B_eq/J_eq];
B = [0; 0; 0; A_m/J_eq];
C = [1 0 0 0;
     0 0 1 0];
D = [0; 0];

%% ===================== 4. BOUCLE INTERNE =====================
zeta  = 0.8;
K_int = B_eq^2/(4*zeta^2*J_eq*A_m);            % bloc K_int dans Simulink

A_int = A - B*K_int*C(2,:);
B_int = B*K_int;
sys_int = ss(A_int, B_int, C, D);
G_int   = tf(sys_int);

Gx_int = G_int(1);                             % theta_cd_x -> x
Gy_int = G_int(1);                             % theta_cd_y -> y
Gth_int = G_int(2);

%% ===================== 5. BOUCLE EXTERNE : COMPENSATEURS =====================
Mp = 0.05;  ts = 4;
wn_mod = 0.5;  zeta_mod = 0.2;                 % ajustements temporel
PM_des = 45;  BW_des = 2.5;
wn2_mod = 0.1;  marge_PM = 0;                  % ajustements frequentiel

Ga_temp_x = conc_temp(Gx_int, Mp, ts, wn_mod, zeta_mod);
Ga_temp_y = conc_temp(Gy_int, Mp, ts, wn_mod, zeta_mod);
Ga_freq_x = conc_freq(Gx_int, PM_des, BW_des, wn2_mod, marge_PM);
Ga_freq_y = conc_freq(Gy_int, PM_des, BW_des, wn2_mod, marge_PM);

compensateur = 'temp';                         % 'temp' ou 'freq'
switch compensateur
    case 'temp', Gcx = Ga_temp_x;  Gcy = Ga_temp_y;
    case 'freq', Gcx = Ga_freq_x;  Gcy = Ga_freq_y;
end
[num_ax, den_ax] = tfdata(Gcx, 'v');           % bloc H(s)_temp_x
[num_ay, den_ay] = tfdata(Gcy, 'v');           % bloc H(s)_temp1 (axe y)

%% ===================== 6. SIMULATION LINEAIRE =====================
FTBO_x = Gcx*Gx_int;   FTBF_x = feedback(FTBO_x, 1);
FTBO_y = Gcy*Gy_int;   FTBF_y = feedback(FTBO_y, 1);

x_d = 0.05;  y_d = 0.05;                       % echelons de 5 cm
t   = (0:0.001:10)';
yx_lin = lsim(FTBF_x, x_d*ones(size(t)), t);
yy_lin = lsim(FTBF_y, y_d*ones(size(t)), t);

%% ===================== 7. SIMULATION NON LINEAIRE =====================
flg_in = 0; retard = 0; bruit_P = 0;
sim(nom_modele);
% Variables To Workspace : t_nl, t_nl1, x_nl, y_nl, thcd_nl_x, thcd_nl_y,
%                          Vm_bl_x, Vm_bl_y, theta_c_x, theta_c_y
t_nl = t_nl(:);  t_nl1 = t_nl1(:);
x_nl = x_nl(:);  y_nl = y_nl(:);
thcd_nl_x = thcd_nl_x(:);  thcd_nl_y = thcd_nl_y(:);
Vm_bl_x   = Vm_bl_x(:);    Vm_bl_y   = Vm_bl_y(:);

%% ===================== 8. VERIFICATION DES CRITERES =====================
info_x = stepinfo(x_nl, t_nl,  x_d);
info_y = stepinfo(y_nl, t_nl1, y_d);
[GM_x, PM_x] = margin(FTBO_x);
[GM_y, PM_y] = margin(FTBO_y);

fprintf('--- Axe x ---\n');
fprintf('Mp = %.1f %% | ts = %.2f s | PM = %.1f deg | GM = %.1f dB | BW = %.2f rad/s\n', ...
    info_x.Overshoot, info_x.SettlingTime, PM_x, 20*log10(GM_x), bandwidth(FTBF_x));
fprintf('thcd max = %.1f deg (< 56) | Vm max = %.2f V (< 10)\n', ...
    max(abs(thcd_nl_x))*180/pi, max(abs(Vm_bl_x)));

fprintf('--- Axe y ---\n');
fprintf('Mp = %.1f %% | ts = %.2f s | PM = %.1f deg | GM = %.1f dB | BW = %.2f rad/s\n', ...
    info_y.Overshoot, info_y.SettlingTime, PM_y, 20*log10(GM_y), bandwidth(FTBF_y));
fprintf('thcd max = %.1f deg (< 56) | Vm max = %.2f V (< 10)\n', ...
    max(abs(thcd_nl_y))*180/pi, max(abs(Vm_bl_y)));

%% ===================== 9. GRAPHIQUES =====================
figure;
subplot(2,1,1);
plot(t, yx_lin, 'b', t_nl, x_nl, 'r--', 'LineWidth', 1.2); hold on;
yline(1.02*x_d, 'k:'); yline(0.98*x_d, 'k:'); grid on;
xlabel('Temps (s)'); ylabel('Position x (m)');
legend('Lineaire', 'Non lineaire', '\pm2 %', 'Location', 'best');
title('Echelon de 5 cm - axe x');

subplot(2,1,2);
plot(t, yy_lin, 'b', t_nl1, y_nl, 'r--', 'LineWidth', 1.2); hold on;
yline(1.02*y_d, 'k:'); yline(0.98*y_d, 'k:'); grid on;
xlabel('Temps (s)'); ylabel('Position y (m)');
legend('Lineaire', 'Non lineaire', '\pm2 %', 'Location', 'best');
title('Echelon de 5 cm - axe y');

figure;
plot(x_nl*100, y_nl*100, 'LineWidth', 1.2); grid on; axis equal;
xlabel('x (cm)'); ylabel('y (cm)'); title('Trajectoire de la sphere');

%% ===================== 10. ROBUSTESSE =====================
for retard = [0 0.02 0.05 0.1]
    sim(nom_modele);
    ix = stepinfo(x_nl(:), t_nl(:),  x_d);
    iy = stepinfo(y_nl(:), t_nl1(:), y_d);
    fprintf('retard = %.2f s | x: Mp = %5.1f %%, ts = %5.2f s | y: Mp = %5.1f %%, ts = %5.2f s\n', ...
        retard, ix.Overshoot, ix.SettlingTime, iy.Overshoot, iy.SettlingTime);
end
retard = 0;

for bruit_P = [0 1e-8 1e-7 1e-6]
    sim(nom_modele);
    fprintf('sigma = %4.1f mm | RMS x = %.2f mm | RMS y = %.2f mm\n', ...
        sqrt(bruit_P/0.01)*1000, ...
        rms(x_nl(t_nl > 6) - x_d)*1000, rms(y_nl(t_nl1 > 6) - y_d)*1000);
end
bruit_P = 0;

%% ===================== 11. SAUVEGARDE =====================
save('param_plaque.mat', 'K_int', 'num_ax', 'den_ax', 'num_ay', 'den_ay');

%% ===================== FONCTIONS LOCALES (a la fin du script) =====================
function Ga = conc_temp(Gint, Mp, ts, wn_mod, zeta_mod)
    phi  = atan(-pi/log(Mp));
    z    = cos(phi) + zeta_mod;
    wn   = 4/(z*ts) + wn_mod;
    sd   = -z*wn + 1j*wn*sqrt(1 - z^2);
    [num, den] = tfdata(Gint, 'v');
    Gsd  = polyval(num, sd)/polyval(den, sd);
    dphi = mod(-180 - rad2deg(angle(Gsd)), 360);
    alp  = rad2deg(angle(sd));
    za = real(sd) - imag(sd)/tand((alp + dphi)/2);
    pa = real(sd) - imag(sd)/tand((alp - dphi)/2);
    ka = 1/abs((sd - za)/(sd - pa)*Gsd);
    Ga = ka*tf([1 -za], [1 -pa]);
end

function Ga = conc_freq(Gint, PM_des, BW_des, wn_mod, marge)
    z   = 0.5*sqrt(tand(PM_des)*sind(PM_des));
    wn  = BW_des/sqrt((1-2*z^2) + sqrt(4*z^4 - 4*z^2 + 2)) + wn_mod;
    wg  = wn*sqrt(sqrt(1+4*z^4) - 2*z^2);
    [mag, pha] = bode(Gint, wg);
    Kdes = 1/mag;
    dphi = PM_des - (pha + 180) + marge;
    a   = (1 - sind(dphi))/(1 + sind(dphi));
    T   = 1/(wg*sqrt(a));
    Ga  = (Kdes/sqrt(a))*tf([1 1/T], [1 1/(a*T)]);
end
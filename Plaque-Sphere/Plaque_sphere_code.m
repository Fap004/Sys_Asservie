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
%K_int = B_eq^2/(4*zeta^2*J_eq*A_m);            % bloc K_int dans Simulink
K_int = 9.17;
A_int = A - B*K_int*C(2,:);
B_int = B*K_int;
sys_int = ss(A_int, B_int, C, D);
G_int   = tf(sys_int);

Gx_int = G_int(1)                            % theta_cd_x -> x
Gy_int = G_int(1)                            % theta_cd_y -> y
Gth_int = G_int(2)

%  ===================== 5. BOUCLE EXTERNE : COMPENSATEURS =====================
%% ---- Compensateur temporel ----
Mp = 0.05;
ts = 3;
sigma_aj = -12;
wa_aj = -0;

theta = atan(-pi/log(Mp));
zeta = cos(theta);
wn = 4/(zeta*ts);
sigma = -(zeta*wn) + sigma_aj
wa = wn*sin(theta) + wa_aj
sd = sigma + 1j*wa;

[num, den] = tfdata(Gx_int, 'v');
Gsd   = polyval(num, sd)/polyval(den, sd);
dphi  = mod(-180 - rad2deg(angle(Gsd)), 360);
alpha = rad2deg(angle(sd));
za = real(sd) - imag(sd)/tand((alpha + dphi)/2);
pa = real(sd) - imag(sd)/tand((alpha - dphi)/2);
ka = 1/abs((sd - za)/(sd - pa)*Gsd);
Ga = ka*tf([1 -za], [1 -pa]);

FTBO_temp = Ga*Gx_int;
FTBF_temp = feedback(FTBO_temp, 1);

% Lieu des racines
figure; hold on;
rlocus(Gx_int);
rlocus(FTBO_temp);
grid on;

 %% ---- Compensateur frequentiel ----
% PM_des    = 45;
% BW_des    = 2.3;
% marge_PM  = 0;
% wn2_modif = 0.2211;
% 
% zeta2  = 1/2*sqrt(tand(PM_des)*sind(PM_des));
% wn2    = (BW_des/sqrt((1 - 2*zeta2^2) + sqrt(4*zeta2^4 - 4*zeta2^2 + 2))) + wn2_modif
% wg_des = wn2*sqrt(sqrt(1 + 4*zeta2^4) - 2*zeta2^2);
% 
% [mag, pha] = bode(Gx_int, wg_des);
% Kdes   = 1/mag;
% PM2    = pha + 180;
% dphi2  = PM_des - PM2 + marge_PM;
% alpha2 = (1 - sind(dphi2))/(1 + sind(dphi2));
% T      = 1/(wg_des*sqrt(alpha2));
% Ka2    = Kdes/sqrt(alpha2);
% Ga2    = Ka2*tf([1 1/T], [1 1/(alpha2*T)]);
% 
% FTBO_freq = Ga2*Gx_int;
% FTBF_freq = feedback(FTBO_freq, 1);
% BW_freq = bandwidth(FTBF_freq)
% [GM2, PM2_m] = margin(FTBO_freq);
% GM2_dB = 20*log10(GM2)        % plus grand que 12 dB
% PM2_m                         % plus grand que 45 deg

%% ---- Choix du compensateur (meme pour x et y) ----
compensateur = 'temp';        % 'temp' ou 'freq'
switch compensateur
    case 'temp', Gcx = Ga;   Gcy = Ga;
    case 'freq', Gcx = Ga2;  Gcy = Ga2;
end
[num_ax, den_ax] = tfdata(Gcx, 'v');           % bloc H(s)_temp_x
[num_ay, den_ay] = tfdata(Gcy, 'v');           % bloc H(s)_temp1 (axe y)
%% ===================== 6. SIMULATION LINEAIRE =====================
FTBO_x = Gcx*Gx_int;   FTBF_x = feedback(FTBO_x, 1);
FTBO_y = Gcy*Gy_int;   FTBF_y = feedback(FTBO_y, 1);

x_d = 0.05;  y_d = 0.05;                       % echelons de 5 cm
t   = (0:0.001:10)';
A_cm   = 3;                    % amplitude (cm) -> a mettre dans le bloc Simulink
w_ref  = 10;                  % rad/s (choisir < bande passante de la FTBF)
f_ref  = w_ref/(2*pi);  
ref = (A_cm/100)*sin(w_ref*t);% Hz si le bloc est en Hertz
yx_lin = lsim(FTBF_x, (ones(size(t)))/100, t);
yy_lin = lsim(FTBF_y, (y_d*ref)/100, t);

%% ===================== 7. SIMULATION NON LINEAIRE =====================
Ts_ref  = 0.01;
R       = 3*sqrt(2);                 % cercle passant par (+-3,+-3)
T_lap   = 20;                        % duree d'un tour complet (s), a ajuster
w       = 2*pi/T_lap;                % rad/s
T_arc   = 0.75*T_lap;                % 3/4 de tour : (3,3) -> (3,-3)

T_hold0 = 5;  T_go = 5;  T_pause = 2;  T_ret = 5;  T_hold1 = 5;
t1 = T_hold0;  t2 = t1 + T_go;  t3 = t2 + T_pause;
t4 = t3 + T_arc;  t5 = t4 + T_ret;  T_fin = t5 + T_hold1;

t_ref = (0:Ts_ref:T_fin)';
ref_x = zeros(size(t_ref));  ref_y = zeros(size(t_ref));
smooth = @(tau) 10*tau.^3 - 15*tau.^4 + 6*tau.^5;   % 0 -> 1 sans a-coup

P1 = [ 3  3];   P4 = [ 3 -3];

% 1) origine -> (3,3)
m = t_ref >= t1 & t_ref < t2;  tau = (t_ref(m)-t1)/T_go;
ref_x(m) = P1(1)*smooth(tau);  ref_y(m) = P1(2)*smooth(tau);

% 2) pause a (3,3)
m = t_ref >= t2 & t_ref < t3;
ref_x(m) = P1(1);  ref_y(m) = P1(2);

% 3) arc sinusoidal : theta de 45 deg a 315 deg
m = t_ref >= t3 & t_ref < t4;  th = pi/4 + w*(t_ref(m)-t3);
ref_x(m) = R*cos(th);  ref_y(m) = R*sin(th);

% 4) retour (3,-3) -> origine
m = t_ref >= t4 & t_ref < t5;  tau = (t_ref(m)-t4)/T_ret;
ref_x(m) = P4(1)*(1-smooth(tau));  ref_y(m) = P4(2)*(1-smooth(tau));

% 5) maintien a l'origine : deja a zero

% Verifications
vit_max = R*w                         % cm/s
t_pts   = t3 + (0:3)*T_arc/3          % instants (3,3),(-3,3),(-3,-3),(3,-3)

set_param(nom_modele, 'StopTime', num2str(T_fin));  

flg_in = 0; retard = 0; bruit_P = 0;
sim(nom_modele);
% Variables To Workspace : t_nl, t_nl1, x_nl, y_nl, thcd_nl_x, thcd_nl_y,
%                          Vm_bl_x, Vm_bl_y, theta_c_x, theta_c_y
t_nl = t_nl(:);  t_nl1 = t_nl1(:);
x_nl = x_nl(:);  y_nl = y_nl(:);
thcd_nl_x = thcd_nl_x(:);  thcd_nl_y = thcd_nl_y(:);
Vm_bl_x   = Vm_bl_x(:);    Vm_bl_y   = Vm_bl_y(:);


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
% save('param_plaque.mat', 'K_int', 'num_ax', 'den_ax', 'num_ay', 'den_ay');

%% ===================== FONCTIONS LOCALES (a la fin du script) =====================
% function Ga = conc_temp(Gint, Mp, ts, wn_mod, zeta_mod)
%     phi  = atan(-pi/log(Mp));
%     z    = cos(phi) + zeta_mod;
%     wn   = 4/(z*ts) + wn_mod;
%     sd   = -z*wn + 1j*wn*sqrt(1 - z^2);
%     [num, den] = tfdata(Gint, 'v');
%     Gsd  = polyval(num, sd)/polyval(den, sd);
%     dphi = mod(-180 - rad2deg(angle(Gsd)), 360);
%     alp  = rad2deg(angle(sd));
%     za = real(sd) - imag(sd)/tand((alp + dphi)/2);
%     pa = real(sd) - imag(sd)/tand((alp - dphi)/2);
%     ka = 1/abs((sd - za)/(sd - pa)*Gsd);
%     Ga = ka*tf([1 -za], [1 -pa]);
% end
% 
% function Ga = conc_freq(Gint, PM_des, BW_des, wn_mod, marge)
%     z   = 0.5*sqrt(tand(PM_des)*sind(PM_des));
%     wn  = BW_des/sqrt((1-2*z^2) + sqrt(4*z^4 - 4*z^2 + 2)) + wn_mod;
%     wg  = wn*sqrt(sqrt(1+4*z^4) - 2*z^2);
%     [mag, pha] = bode(Gint, wg);
%     Kdes = 1/mag;
%     dphi = PM_des - (pha + 180) + marge;
%     a   = (1 - sind(dphi))/(1 + sind(dphi));
%     T   = 1/(wg*sqrt(a));
%     Ga  = (Kdes/sqrt(a))*tf([1 1/T], [1 1/(a*T)]);
% end

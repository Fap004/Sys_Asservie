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
%sys_int = ss(A_int, B_int, C, D);
%G_int   = tf(sys_int);
%Gx_int = G_int(1)                            % theta_cd_x -> x
%Gy_int = G_int(1)                            % theta_cd_y -> y
%Gth_int = G_int(2)

sys_int = ss(A_int,B_int,C,D);

[num_int,den_int] = ss2tf(A_int,B_int,C,D);

Gx_int  = tf(num_int(1,:),den_int)
Gy_int  = Gx_int;
Gth_int = tf(num_int(2,:),den_int)

%  ===================== 5. BOUCLE EXTERNE : COMPENSATEURS =====================
%% ---- Compensateur temporel ----
Mp = 0.05;
ts = 3;
sigma_aj = -0;%10.5;
wa_aj = -0;

theta = atan(-pi/log(Mp));
zeta = cos(theta);
wn = 4/(zeta*ts)
sigma = -(zeta*wn) + sigma_aj
wa = wn*sin(theta) + wa_aj
sd = sigma + 1j*wa;

delta_za = -1.25;
delta_pa = -20;

[num, den] = tfdata(Gx_int, 'v');
Gsd   = polyval(num, sd)/polyval(den, sd);
dphi  = mod(-180 - rad2deg(angle(Gsd)), 360);
alpha = rad2deg(angle(sd));
za = real(sd) - imag(sd)/tand((alpha + dphi)/2);
pa = real(sd) - imag(sd)/tand((alpha - dphi)/2);

za = za + delta_za
pa = pa + delta_pa

ka = 1/abs((sd - za)/(sd - pa)*Gsd);
Ga = ka*tf([1 -za], [1 -pa])

FTBO_temp = Ga*Gx_int;
FTBF_temp = feedback(FTBO_temp, 1);

% Lieu des racines
figure; hold on;
rlocus(Gx_int);
rlocus(FTBO_temp);
grid on;
 
 
 %% ---- Compensateur frequentiel ----
PM_des    = 55;
BW_des    = 3.5;
marge_PM = 8;

zeta2  = 1/2*sqrt(tand(PM_des)*sind(PM_des));
wn2    = (BW_des/sqrt((1 - 2*zeta2^2) + sqrt(4*zeta2^4 - 4*zeta2^2 + 2)));
wg_des = wn2*sqrt(sqrt(1 + 4*zeta2^4) - 2*zeta2^2);

[mag, pha] = bode(Gx_int, wg_des);
Kdes   = 1/mag;
PM2    = pha + 180;
dphi2  = PM_des - PM2 + marge_PM;
alpha2 = (1 - sind(dphi2))/(1 + sind(dphi2));
T      = 1/(wg_des*sqrt(alpha2));
Ka2    = Kdes/sqrt(alpha2);
za2 = 1/T;
pa2 = 1/(alpha2*T)+10;

Ga2 = Ka2*tf([1 za2], [1 pa2])                     
FTBO_freq = Ga2*Gx_int;
FTBF_freq = feedback(FTBO_freq, 1);
BW_freq = bandwidth(FTBF_freq);
[GM2, PM2_m] = margin(FTBO_freq);
GM2_dB = 20*log10(GM2)        % plus grand que 12 dB
PM2_m                         % plus grand que 45 deg

% Lieu des racines
figure; hold on;
rlocus(Gx_int);
rlocus(FTBO_freq);
% rlocus(Ga2)
grid on;

%% ---- Choix du compensateur (meme pour x et y) ----
compensateur = ['temp'];        % 'temp' ou 'freq'
switch compensateur
    case 'temp', Gcx = Ga;   Gcy = Ga;
    case 'freq', Gcx = Ga2;  Gcy = Ga2;
end
[num_ax, den_ax] = tfdata(Gcx, 'v');           % bloc H(s)_temp_x
[num_ay, den_ay] = tfdata(Gcy, 'v');           % bloc H(s)_temp1 (axe y)

%% ===================== 6. BOUCLES FERMEES =====================

FTBO_x = Gcx*Gx_int;
FTBF_x = feedback(FTBO_x,1);

FTBO_y = Gcy*Gy_int;
FTBF_y = feedback(FTBO_y,1);

%% Verification de la stabilite

assert(isstable(FTBF_x),'Systeme x instable');
assert(isstable(FTBF_y),'Systeme y instable');


%% ===================== 7. GENERATION TRAJECTOIRE =====================

run('plaque_sphere_Trajectoire.m');

% run('Plaque_sphere_trajectoire_bonus.m');


%% ===================== 8. SIMULATION LINEAIRE =====================

% Les positions doivent etre en metres pour lsim

yx_lin = lsim(FTBF_x,ref_x_m,t_ref);

yy_lin = lsim(FTBF_y,ref_y_m,t_ref);


%% ===================== SIMULATION NON LINEAIRE =====================

load_system(nom_modele);

% Selection de la trajectoire From Workspace

flg_in = 0;

% Conditions nominales

retard = 0;
bruit_P = 1e-8;

% Duree de la simulation

set_param(nom_modele,'StopTime',num2str(T_fin));

set_param(nom_modele,'ReturnWorkspaceOutputs','off');

% Format des sorties Simulink

blocs = find_system(nom_modele, ...
                    'BlockType','ToWorkspace');

for i = 1:length(blocs)
    set_param(blocs{i},'SaveFormat','Array');
end

%% Lancement de la simulation

sim(nom_modele);

%% Recuperation des variables

t_nl = t_nl(:);
t_nl1 = t_nl1(:);

x_nl = x_nl(:);
y_nl = y_nl(:);

thcd_nl_x = thcd_nl_x(:);
thcd_nl_y = thcd_nl_y(:);

Vm_bl_x = Vm_bl_x(:);
Vm_bl_y = Vm_bl_y(:);

%% ===================== 9. VALIDATION TRAJECTOIRE =====================

% Suppression des temps dupliques

[tx,ix] = unique(t_nl,'last');
[ty,iy] = unique(t_nl1,'last');

% Base temporelle commune

idx = t_ref >= max(tx(1),ty(1)) & ...
      t_ref <= min(tx(end),ty(end));

t_mes = t_ref(idx);

% Interpolation des mesures

x_mes = interp1(tx,x_nl(ix),t_mes,'linear');

y_mes = interp1(ty,y_nl(iy),t_mes,'linear');

% Positions desirees

x_des = ref_x_m(idx);
y_des = ref_y_m(idx);

% Tableau des mesures - ST-8

Traj_mes = [t_mes x_mes y_mes];
% Erreurs de suivi - ST-9

Erreur_x = x_mes-x_des;
Erreur_y = y_mes-y_des;

N_mes = length(t_mes);

E_x = sum(Erreur_x.^2);
E_y = sum(Erreur_y.^2);

RMS_x = sqrt(E_x/N_mes);
RMS_y = sqrt(E_y/N_mes);

% Resultats en millimetres

RMS_x_mm = RMS_x*1000

RMS_y_mm = RMS_y*1000

Erreur_max_x_mm = max(abs(Erreur_x))*1000

Erreur_max_y_mm = max(abs(Erreur_y))*1000
% Comparaison des trajectoires - ST-1

figure;

plot(ref_x,ref_y,'k--','LineWidth',1.5);
hold on;

plot(yx_lin*100,yy_lin*100,'b','LineWidth',1.5);

plot(x_mes*100,y_mes*100,'r','LineWidth',1.5);

plot(Points(:,1)*100,Points(:,2)*100,'ko');

grid on;
axis equal;

xlabel('Position x (cm)');
ylabel('Position y (cm)');

title('Suivi de trajectoire plaque-sphere');

legend('Desiree','Lineaire','Non lineaire', ...
       'Points de passage');
% Position selon le temps

figure;

subplot(2,1,1);

plot(t_ref,ref_x,'k--');
hold on;
plot(t_ref,yx_lin*100,'b');
plot(t_mes,x_mes*100,'r');

grid on;
xlabel('Temps (s)');
ylabel('Position x (cm)');
title('Suivi de trajectoire - Axe x');
legend('Desiree','Lineaire','Non lineaire');

subplot(2,1,2);

plot(t_ref,ref_y,'k--');
hold on;
plot(t_ref,yy_lin*100,'b');
plot(t_mes,y_mes*100,'r');

grid on;
xlabel('Temps (s)');
ylabel('Position y (cm)');
title('Suivi de trajectoire - Axe y');
legend('Desiree','Lineaire','Non lineaire');

% Erreurs de suivi

figure;

subplot(2,1,1);

plot(t_mes,Erreur_x*1000,'b');
yline(0,'k--');
grid on;

xlabel('Temps (s)');
ylabel('Erreur x (mm)');
title('Erreur de suivi - Axe x');

subplot(2,1,2);

plot(t_mes,Erreur_y*1000,'r');
yline(0,'k--');
grid on;

xlabel('Temps (s)');
ylabel('Erreur y (mm)');
title('Erreur de suivi - Axe y');

%% ===================== 10. SATURATIONS =====================

% Tensions demandees avant saturation

Vm_max_x = max(abs(Vm_bl_x))

Vm_max_y = max(abs(Vm_bl_y))

% Angles demandes avant saturation

Theta_max_x = max(abs(thcd_nl_x))*180/pi

Theta_max_y = max(abs(thcd_nl_y))*180/pi

% Verification des limites

Sat_Vm_x = Vm_max_x > 10

Sat_Vm_y = Vm_max_y > 10

Sat_theta_x = max(abs(thcd_nl_x)) > 0.9774

Sat_theta_y = max(abs(thcd_nl_y)) > 0.9774
% Robustesse de la trajectoire au retard

Retards = [0 0.02 0.05 0.1];

RMS_retard_x = zeros(size(Retards));
RMS_retard_y = zeros(size(Retards));

for i = 1:length(Retards)

    retard = Retards(i);

    sim(nom_modele);

    [tx,ix] = unique(t_nl(:),'last');
    [ty,iy] = unique(t_nl1(:),'last');

    idx = t_ref >= max(tx(1),ty(1)) & ...
          t_ref <= min(tx(end),ty(end));

    t_test = t_ref(idx);

    x_test = interp1(tx,x_nl(ix),t_test,'linear');
    y_test = interp1(ty,y_nl(iy),t_test,'linear');

    ex = x_test-ref_x_m(idx);
    ey = y_test-ref_y_m(idx);

    RMS_retard_x(i) = sqrt(mean(ex.^2))*1000;
    RMS_retard_y(i) = sqrt(mean(ey.^2))*1000;

end

retard = 0;

% Tableau de resultats

Resultats_retard = table(Retards', ...
                         RMS_retard_x', ...
                         RMS_retard_y', ...
                         'VariableNames', ...
                         {'Retard_s','RMS_x_mm','RMS_y_mm'})

% Graphique

figure;

plot(Retards,RMS_retard_x,'b-o');
hold on;
plot(Retards,RMS_retard_y,'r-o');

grid on;
xlabel('Retard (s)');
ylabel('Erreur RMS (mm)');
title('Robustesse du suivi de trajectoire');

legend('Axe x','Axe y');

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

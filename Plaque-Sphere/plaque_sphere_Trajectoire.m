%% ================= TRAJECTOIRE PLAQUE-SPHERE =================
% Specifications du client : ST-3 a ST-7
% Toutes les distances sont en metres

%% 1. Parametres fournis par le client

Ts_ref = 0.01;             % Pas temporel (s)
v_ref = 0.015;             % Vitesse desiree (m/s)

T_hold0 = 5;               % Stabilisation initiale
T_hold1 = 5;               % Stabilisation finale

%% 2. Points de passage

R = sqrt(3^2+3^2)/100;

Points = [0       0;
          0.03    0.03;
          0       R;
         -0.03    0.03;
         -0.03   -0.03;
          0      -R;
          0.03   -0.03;
          0       0];

Ni = size(Points,1)

P1 = Points(2,:);
P4 = Points(end-1,:);

%% 3. Calcul des angles du parcours circulaire

theta_i = unwrap(atan2(Points(2:end-1,2), ...
                       Points(2:end-1,1)));

theta_debut = theta_i(1);
theta_fin = theta_i(end);

R = norm(P1);

% Verification du rayon des points circulaires
rayons = sqrt(sum(Points(2:end-1,:).^2,2));

assert(all(abs(rayons-R)<1e-8), ...
       'Les points ne sont pas sur le meme cercle');

assert(all(diff(theta_i)>0), ...
       'Les angles doivent etre croissants');

delta_theta = theta_fin-theta_debut;

%% 4. Calcul des longueurs

L_go = norm(P1-Points(1,:));

L_arc = R*delta_theta;

L_ret = norm(Points(end,:)-P4);

L_total = L_go+L_arc+L_ret

%% 5. Nombre d'intervalles

N_go = max(1,round(L_go/(v_ref*Ts_ref)));

N_arc = max(1,round(L_arc/(v_ref*Ts_ref)));

N_ret = max(1,round(L_ret/(v_ref*Ts_ref)));

%% 6. Durees reelles

T_go = N_go*Ts_ref;

T_arc = N_arc*Ts_ref;

T_ret = N_ret*Ts_ref;

%% 7. Vitesses reelles

Vr_go = L_go/T_go

Vr_arc = L_arc/T_arc

Vr_ret = L_ret/T_ret

w_ref = Vr_arc/R;

%% 8. Stabilisation initiale

N_hold0 = round(T_hold0/Ts_ref);

Traj0 = zeros(N_hold0+1,2);

%% 9. Origine vers premier point

u = (1:N_go)'/N_go;

Traj1 = Points(1,:) + u*(P1-Points(1,:));

%% 10. Trajectoire circulaire

t_arc = (1:N_arc)'*Ts_ref;

theta = theta_debut+w_ref*t_arc;

x_arc = R*cos(theta);
y_arc = R*sin(theta);

Traj2 = [x_arc y_arc];

%% 11. Retour vers origine

u = (1:N_ret)'/N_ret;

Traj3 = P4+u*(Points(end,:)-P4);

%% 12. Stabilisation finale

N_hold1 = round(T_hold1/Ts_ref);

Traj4 = zeros(N_hold1,2);

%% 13. Assemblage de la trajectoire

Traj = [Traj0;
        Traj1;
        Traj2;
        Traj3;
        Traj4];

t_ref = (0:size(Traj,1)-1)'*Ts_ref;

T_fin = t_ref(end);

%% 14. Tableaux pour Simulink

% Positions en metres pour les calculs MATLAB

ref_x_m = Traj(:,1);
ref_y_m = Traj(:,2);

% Positions en cm pour Simulink

ref_x = ref_x_m*100;
ref_y = ref_y_m*100;

% Tableau de reference en metres - ST-7

Traj_ref = [t_ref ref_x_m ref_y_m];

% Entrees Simulink en cm

Reference_x = [t_ref ref_x];
Reference_y = [t_ref ref_y];

%% 15. Graphique de la trajectoire desiree

figure;

plot(ref_x,ref_y,'b','LineWidth',1.5);
hold on;

plot(Points(:,1)*100,Points(:,2)*100, ...
     'ro','MarkerSize',8);

grid on;
axis equal;

xlabel('Position x (cm)');
ylabel('Position y (cm)');
title('Trajectoire desiree plaque-sphere');

legend('Trajectoire desiree','Points de passage');

%% 16. Positions desirees en fonction du temps

figure;

subplot(2,1,1);
plot(t_ref,ref_x,'b','LineWidth',1.5);
grid on;
xlabel('Temps (s)');
ylabel('Position x (cm)');
title('Consigne axe x');

subplot(2,1,2);
plot(t_ref,ref_y,'r','LineWidth',1.5);
grid on;
xlabel('Temps (s)');
ylabel('Position y (cm)');
title('Consigne axe y');

%% 
ftbf=tf([1 25], [1 25 32]);
margin(ftbf)
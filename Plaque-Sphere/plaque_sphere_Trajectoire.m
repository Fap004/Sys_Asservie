%% ================= TRAJECTOIRE PLAQUE-SPHERE =================

%% 1. Parametres et points de passage
Ts_ref = 1/36;
v_ref = 0.015;
T_hold0 = 5;
T_hold1 = 5;

R = sqrt(3^2+3^2)/100;
Points = [0       0;
          0.03    0.03;
          0       R;
         -0.03    0.03;
          -R       0
         -0.03   -0.03;
         0        -R;
          0.03   -0.03;
          0       0];

%% 2. Decoupage de la trajectoire

Sections = {1:5, 5:9};
Ns = length(Sections);

Traj_deplacement = [];

Pi_sections = cell(Ns,1);
Ltr_sections = cell(Ns,1);

E_sections = zeros(Ns,1);
Vr_sections = zeros(Ns,1);
tt_sections = zeros(Ns,1);
L_sections = zeros(Ns,1);

%% 3. Interpolation des sections

for k_sec = 1:Ns

    P = Points(Sections{k_sec},:);

    [Pi_sections{k_sec}, Ltr_sections{k_sec}, ...
     E_sections(k_sec), Vr_sections(k_sec), ...
     Traj_sec, tt_sections(k_sec)] = ...
        Interpolation(P,v_ref,Ts_ref);

    L_sections(k_sec) = Ltr_sections{k_sec}(end,2);

    if k_sec == 1
        Traj_deplacement = Traj_sec;
    else
        Traj_deplacement = ...
            [Traj_deplacement; Traj_sec(2:end,:)];
    end

end

L_total = sum(L_sections)
E_total_estimee = sum(E_sections)
T_deplacement = sum(tt_sections)
Vr_sections

%% 4. Stabilisation initiale et finale
N_hold0 = round(T_hold0/Ts_ref);
N_hold1 = round(T_hold1/Ts_ref);

Traj0 = repmat(Points(1,:),N_hold0,1);
Traj4 = repmat(Points(end,:),N_hold1,1);

Traj = [Traj0; Traj_deplacement; Traj4];
t_ref = (0:size(Traj,1)-1)'*Ts_ref;
T_fin = t_ref(end)

%% 5. Tableaux pour MATLAB et Simulink
ref_x_m = Traj(:,1);
ref_y_m = Traj(:,2);

ref_x = 100*ref_x_m;
ref_y = 100*ref_y_m;

Traj_ref = [t_ref ref_x_m ref_y_m];
Reference_x = [t_ref ref_x];
Reference_y = [t_ref ref_y];

%% 6. Graphiques
figure;
plot(ref_x,ref_y,'b','LineWidth',1.5);
hold on;
plot(Points(:,1)*100,Points(:,2)*100,'ro','MarkerSize',8);
grid on;
axis equal;
xlabel('Position x (cm)');
ylabel('Position y (cm)');
title('Trajectoire desiree - Interpolation par sections');
legend('Trajectoire interpolee','Points de passage');

figure;
subplot(2,1,1);
plot(t_ref,ref_x,'b','LineWidth',1.5);
grid on;
xlabel('Temps (s)');
ylabel('Position x (cm)');
subplot(2,1,2);
plot(t_ref,ref_y,'r','LineWidth',1.5);
grid on;
xlabel('Temps (s)');
ylabel('Position y (cm)');

function [Pi,Ltr,E,Vr,Traj,tt] = Interpolation(Points,v,Ts)

    %% 1. Points de passage

    x = Points(:,1);
    y = Points(:,2);

    Ni = size(Points,1);

    u = linspace(0,1,Ni)';

    %% 2. Interpolation polynomiale

    X = zeros(Ni,Ni);

    for k = 1:Ni
        X(:,k) = u.^(k-1);
    end

    Cx = X\x;
    Cy = X\y;

    Pi = [Cx Cy];

    Px = flipud(Cx).';
    Py = flipud(Cy).';

    % Derivees premieres
    dPx = polyder(Px);
    dPy = polyder(Py);

    % Derivees secondes
    ddPx = polyder(dPx);
    ddPy = polyder(dPy);

    %% 3. Longueur par la methode des trapezes

    M = 101;

    um = linspace(0,1,M)';
    h = um(2)-um(1);

    dx = polyval(dPx,um);
    dy = polyval(dPy,um);

    g = sqrt(dx.^2+dy.^2);

    assert(all(g>1e-12), ...
        'Derivee parametrique nulle : modifier la section.');

    L = zeros(M,1);

    for k = 2:M
        L(k) = L(k-1)+h*(g(k-1)+g(k))/2;
    end

    Ltr = [um L];

    L_total = L(end);

    %% 4. Estimation de l'erreur d'integration

    ddx = polyval(ddPx,um);
    ddy = polyval(ddPy,um);

    gp = (dx.*ddx+dy.*ddy)./g;

    E = abs(h^2/12*(gp(end)-gp(1)));

    %% 5. Echantillonnage a distance constante

    N = max(1,round(L_total/(v*Ts)));

    O = N+1;

    tt = N*Ts;

    Vr = L_total/tt;

    ds = L_total/N;

    %% 6. Newton-Raphson

    u_interp = zeros(O,1);

    u_interp(end) = 1;

    for k = 2:O-1

        s_des = (k-1)*ds;

        q = u_interp(k-1);

        qmin = q;
        qmax = 1;

        for it = 1:100

            j = find(um<=q,1,'last');
            j = min(j,M-1);

            dq = q-um(j);

            pente = (g(j+1)-g(j))/h;

            gq = g(j)+pente*dq;

            Lq = L(j)+dq*(g(j)+gq)/2;

            F = Lq-s_des;

            if abs(F)<1e-12
                break;
            end

            if F>0
                qmax = q;
            else
                qmin = q;
            end

            q_new = q-F/gq;

            if q_new<=qmin || q_new>=qmax
                q_new = (qmin+qmax)/2;
            end

            q = q_new;

        end

        assert(abs(F)<1e-12, ...
            'Newton-Raphson : convergence non atteinte.');

        u_interp(k) = q;

    end

    %% 7. Calcul des coordonnees interpolees

    x_interp = polyval(Px,u_interp);
    y_interp = polyval(Py,u_interp);

    Traj = [x_interp y_interp];

    Traj(1,:) = Points(1,:);
    Traj(end,:) = Points(end,:);

end

%% 8. Enregistrement des points de reference

Temps = t_ref;
X_des = ref_x;
Y_des = ref_y;

save('Trajectoire.mat','Temps','X_des','Y_des');
clear;clc; close all;
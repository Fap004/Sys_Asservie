%% ================= TRAJECTOIRE PLAQUE-SPHERE =================

%% 1. Parametres et points de passage

Ts_ref = 1/36;
v_ref = 0.05;

T_hold0 = 5;
T_hold1 = 5;

R = sqrt(3^2+3^2)/100;

Points = [ 0       0;
           0.03    0.03;
           0       R;
          -0.03    0.03;
          -R       0;
          -0.03  -0.03;
           0     -R;
           0.03  -0.03;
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

%% 4. Somme des longueurs, erreurs et durees

L_total = 0;
E_total_estimee = 0;
T_deplacement = 0;

for k = 1:Ns

    L_total = L_total + L_sections(k);

    E_total_estimee = E_total_estimee + E_sections(k);

    T_deplacement = T_deplacement + tt_sections(k);

end

L_total
E_total_estimee
T_deplacement
Vr_sections

%% 5. Stabilisation initiale et finale

N_hold0 = round(T_hold0/Ts_ref);
N_hold1 = round(T_hold1/Ts_ref);

Traj0 = zeros(N_hold0,2);
Traj4 = zeros(N_hold1,2);

for k = 1:N_hold0

    Traj0(k,:) = Points(1,:);

end

for k = 1:N_hold1

    Traj4(k,:) = Points(end,:);

end

Traj = [Traj0; Traj_deplacement; Traj4];

%% 6. Creation du vecteur temps

N_total = size(Traj,1);

t_ref = zeros(N_total,1);

for k = 1:N_total

    t_ref(k) = (k-1)*Ts_ref;

end

T_fin = t_ref(end)

%% 7. Tableaux pour MATLAB et Simulink

ref_x_m = Traj(:,1);
ref_y_m = Traj(:,2);

ref_x = 100*ref_x_m;
ref_y = 100*ref_y_m;

Traj_ref = [t_ref ref_x_m ref_y_m];

Reference_x = [t_ref ref_x];
Reference_y = [t_ref ref_y];

%% 8. Graphique de la trajectoire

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

%% 9. Positions en fonction du temps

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

%% 10. Enregistrement des trois tableaux

Temps = t_ref;
X_des = ref_x;
Y_des = ref_y;

save('Trajectoire.mat','Temps','X_des','Y_des');

function [Pi,Ltr,E,Vr,Traj,tt] = Interpolation(Points,v,Ts)

    %% 1. Points de passage

    x = Points(:,1);
    y = Points(:,2);

    Ni = size(Points,1);

    %% 2. Creation du vecteur parametrique

    u = zeros(Ni,1);

    for k = 1:Ni

        u(k) = (k-1)/(Ni-1);

    end

    %% 3. Interpolation polynomiale

    % Construction de la matrice de Vandermonde

    X = zeros(Ni,Ni);

    for i = 1:Ni

        for j = 1:Ni

            X(i,j) = u(i)^(j-1);

        end

    end

    % Resolution des equations matricielles

    Cx = X\x;
    Cy = X\y;

    Pi = [Cx Cy];

    %% 4. Evaluation du polynome sur 101 points

    M = 101;

    um = zeros(M,1);

    for k = 1:M

        um(k) = (k-1)/(M-1);

    end

    h = um(2)-um(1);

    % Construction de la matrice d'evaluation

    Xm = zeros(M,Ni);

    for i = 1:M

        for j = 1:Ni

            Xm(i,j) = um(i)^(j-1);

        end

    end

    % Positions interpolees

    x_tab = Xm*Cx;
    y_tab = Xm*Cy;

    %% 5. Derivation numerique

    % Derivee de x : difference avant

    dxdu = zeros(M,1);
    dydu = zeros(M,1);

    dxdu(1) = (x_tab(2)-x_tab(1))/h;

    dydu(1) = (y_tab(2)-y_tab(1))/h;

    % Derivees centrales

    for k = 2:M-1

        dxdu(k) = (x_tab(k+1)-x_tab(k-1))/(2*h);

        dydu(k) = (y_tab(k+1)-y_tab(k-1))/(2*h);

    end

    % Derivees arriere

    dxdu(M) = (x_tab(M)-x_tab(M-1))/h;

    dydu(M) = (y_tab(M)-y_tab(M-1))/h;

    %% 6. Calcul de la longueur elementaire

    g = zeros(M,1);

    for k = 1:M

        g(k) = sqrt(dxdu(k)^2+dydu(k)^2);

    end

    for k = 1:M

        if g(k) <= 1e-12

            error('Derivee nulle : modifier la section.');

        end

    end

    %% 7. Integration numerique : methode des trapezes

    L = zeros(M,1);

    L(1) = 0;

    for j = 2:M

        somme = 0;

        for i = 2:j-1

            somme = somme + g(i);

        end

        L(j) = (h/2)*(g(1)+g(j)+2*somme);

    end

    Ltr = [um L];

    L_total = L(M);

    %% 8. Estimation de l'erreur d'integration

    % Difference avant au debut

    fpa = (g(2)-g(1))/h;

    % Difference arriere a la fin

    fpb = (g(M)-g(M-1))/h;

    % Erreur de la methode trapezoidale

    E = abs((h^2/12)*(fpa-fpb))

    %% 9. Echantillonnage a distance constante

    N = round(L_total/(v*Ts));

    if N < 1

        N = 1;

    end

    O = N+1;

    tt = N*Ts;

    Vr = L_total/tt;

    ds = L_total/N;

    %% 10. Newton-Raphson

    u_interp = zeros(O,1);

    u_interp(1) = 0;
    u_interp(O) = 1;

    tol = 1e-12;

    for k = 2:O-1

        s_des = (k-1)*ds;

        % Point initial de Newton-Raphson

        q = u_interp(k-1);

        F = 2*tol;

        it = 0;

        while abs(F) > tol && it < 100

            % Recherche de l'intervalle contenant q

            j = 1;

            while j < M-1 && um(j+1) < q

                j = j+1;

            end

            % Verification de q

            if q < 0 || q > 1

                error('Newton-Raphson hors de lintervalle.');

            end

            % Interpolation lineaire de g(q)

            dq = q-um(j);

            pente = (g(j+1)-g(j))/h;

            gq = g(j)+pente*dq;

            % Integration trapezoidale partielle

            Lq = L(j)+dq*(g(j)+gq)/2;

            % Fonction a annuler

            F = Lq-s_des;

            % Derivee de F

            Fp = gq;

            % Verification de la derivee

            if Fp <= 1e-12

                error('Derivee trop petite dans Newton-Raphson.');

            end

            % Equation de Newton-Raphson

            if abs(F) > tol

                q = q-F/Fp;

            end

            it = it+1;

        end

        if abs(F) > tol

            error('Convergence Newton-Raphson non atteinte.');

        end

        u_interp(k) = q;

    end

    %% 11. Calcul des coordonnees interpolees

    X_interp = zeros(O,Ni);

    for i = 1:O

        for j = 1:Ni

            X_interp(i,j) = u_interp(i)^(j-1);

        end

    end

    x_interp = X_interp*Cx;
    y_interp = X_interp*Cy;

    Traj = [x_interp y_interp];

    % Correction des extremites

    Traj(1,:) = Points(1,:);
    Traj(O,:) = Points(end,:);

end

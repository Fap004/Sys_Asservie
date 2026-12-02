%% ================= TRAJECTOIRE PLAQUE-SPHERE =================
% Interpolation polynomiale par sections (Annexe B)
% Toutes les distances sont en metres, sauf les entrees Simulink en cm.
% Ne pas utiliser clear : ce script est appele par le code principal.

%% 1. Parametres et points de passage
Ts_ref = 0.01;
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
          0      -R;
          0.03   -0.03;
          0       0];

%% 2. Decoupage de la trajectoire
% Les sections partagent leur point de jonction.
% Modifier ces indices si la disposition ou le nombre de points change.
Sections = {1:2, 2:4, 4:6, 6:8, 8:9};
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

    [Pi_sections{k_sec}, Ltr_sections{k_sec}, E_sections(k_sec), ...
     Vr_sections(k_sec), Traj_sec, tt_sections(k_sec)] = ...
        Interpolation(P,v_ref,Ts_ref);

    L_sections(k_sec) = Ltr_sections{k_sec}(end,2);

    % Ne pas ajouter deux fois le point commun a deux sections.
    if k_sec == 1
        Traj_deplacement = Traj_sec;
    else
        Traj_deplacement = [Traj_deplacement; Traj_sec(2:end,:)];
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

%% ================= FONCTION D'INTERPOLATION =================
function [Pi,Ltr,E,Vr,Traj,tt] = Interpolation(Points,v,Ts)
% Une section : y = f(x), ou x = f(y) si x ne convient pas.
% Pi : coefficients en puissances croissantes de la variable independante.
% Ltr : [variable independante, longueur cumulative].
% E : estimation de l'erreur des trapezes (m).
% Vr : vitesse reelle (m/s), Traj : [x y] (m), tt : duree (s).

    %% 1. Choix de la variable independante
    x = Points(:,1);
    y = Points(:,2);

    if all(diff(x)>0) || all(diff(x)<0)
        z = x;
        Y = y;
        inverse_axes = false;
    elseif all(diff(y)>0) || all(diff(y)<0)
        z = y;
        Y = x;
        inverse_axes = true;
    else
        error('Section non monotone : modifier le decoupage.');
    end

    %% 2. Polynome d'interpolation : Y = X*Pi
    Ni = length(z);
    X = zeros(Ni,Ni);

    for k = 1:Ni
        X(:,k) = z.^(k-1);
    end

    Pi = X\Y; % Equivalent a inv(X)*Y, mais numeriquement preferable

    P = flipud(Pi).'; % Ordre decroissant pour polyval et polyder
    dP = polyder(P);
    ddP = polyder(dP);

    %% 3. Longueur par la methode des trapezes (M = 101)
    M = 101;
    sens = sign(z(end)-z(1));

    % q est la distance parcourue sur l'axe independant (toujours croissante).
    % z = z(1) + sens*q : ce n'est pas un second polynome.
    qm = linspace(0,abs(z(end)-z(1)),M)';
    zm = z(1)+sens*qm;
    h = qm(2)-qm(1);

    fp = polyval(dP,zm);
    g = sqrt(1+fp.^2);

    L = zeros(M,1);
    for k = 2:M
        L(k) = L(k-1)+h*(g(k-1)+g(k))/2;
    end

    Ltr = [zm L];
    L_total = L(end);

    %% 4. Estimation de l'erreur d'integration
    fpp = polyval(ddP,zm);
    gp = sens*fp.*fpp./g;
    E = abs(h^2/12*(gp(end)-gp(1)));

    %% 5. Echantillonnage a distance d'arc constante
    N = max(1,round(L_total/(v*Ts)));
    O = N+1;
    tt = N*Ts;
    Vr = L_total/tt;
    ds = L_total/N;

    %% 6. Newton-Raphson pour chaque point
    q_interp = zeros(O,1);
    q_interp(end) = qm(end);

    for k = 2:O-1
        s_des = (k-1)*ds;
        q = q_interp(k-1); % Depart au point precedent
        qmin = q;
        qmax = qm(end);

        for it = 1:100
            % Intervalle du tableau des trapezes contenant q
            j = find(qm<=q,1,'last');
            j = min(j,M-1);

            dq = q-qm(j);
            pente = (g(j+1)-g(j))/h;
            gq = g(j)+pente*dq;

            % Longueur cumulative jusqu'a q : trapeze partiel
            Lq = L(j)+dq*(g(j)+gq)/2;
            F = Lq-s_des;

            if abs(F)<1e-12
                break;
            end

            % Newton-Raphson : F'(q) = gq
            if F>0
                qmax = q;
            else
                qmin = q;
            end

            q_new = q-F/gq;

            % Garde le calcul dans l'intervalle admissible
            if q_new<=qmin || q_new>=qmax
                q_new = (qmin+qmax)/2;
            end
            q = q_new;
        end

        assert(abs(F)<1e-12,'Newton-Raphson : convergence non atteinte.');
        q_interp(k) = q;
    end

    %% 7. Calcul des coordonnees interpolees
    z_interp = z(1)+sens*q_interp;
    Y_interp = polyval(P,z_interp);

    if inverse_axes
        Traj = [Y_interp z_interp];
    else
        Traj = [z_interp Y_interp];
    end

    % Assure les coordonnees exactes aux jonctions (arrondis numeriques).
    Traj(1,:) = Points(1,:);
    Traj(end,:) = Points(end,:);
end

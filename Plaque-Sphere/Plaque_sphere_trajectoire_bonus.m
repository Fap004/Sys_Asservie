%% TRAJECTOIRE BONUS PLAQUE-SPHERE

%% 1. Parametres et points de passage

Ts_ref = 1/36;

R = sqrt(3^2+3^2);

t1 = [0; 10; 20; 30; 40; 50; 60; 70];

x1 = [0; 3; 0; -3; -3;  0;  3; 0]/100;
y1 = [0; 3; R;  3; -3; -R; -3; 0]/100;
% 
% t1 = [0; 10; 20; 30; 40; 50; 60];
% 
% x1 = [0; 3; 3; 0; -3;  -3; 0]/100;
% y1 = [0; 2; -2;  0; 2; -2; 0]/100;

% t2 = [0; 10; 20; 30; 40; 50; 60];
% 
% x2 = [0; 3; 0; -3; 0; -3; 0]/100;
% y2 = [0; 3; -0; 0; 0; -3; 0]/100;

Points = [x1 y1];

Ni = length(t1);

%% 2. Interpolation polynomiale

% Normalisation du temps
u1 = (t1-t1(1))/(t1(end)-t1(1));

X = zeros(Ni,Ni);

for k = 1:Ni
    X(:,k) = u1.^(k-1);
end

Cx = X\x1;
Cy = X\y1;

%% 3. Calcul des points interpoles

t_ref = (t1(1):Ts_ref:t1(end))';

u = (t_ref-t1(1))/(t1(end)-t1(1));

X_interp = zeros(length(t_ref),Ni);

for k = 1:Ni
    X_interp(:,k) = u.^(k-1);
end

ref_x_m = X_interp*Cx;
ref_y_m = X_interp*Cy;

Traj = [ref_x_m ref_y_m];

T_fin = t_ref(end);

%% 4. Tableaux pour Simulink

ref_x = ref_x_m*100;
ref_y = ref_y_m*100;

Traj_ref = [t_ref ref_x_m ref_y_m];

Reference_x = [t_ref ref_x];
Reference_y = [t_ref ref_y];

%% 5. Graphique de la trajectoire

figure;

plot(ref_x,ref_y,'b','LineWidth',1.5);
hold on;

plot(x1*100,y1*100,'ro','MarkerSize',8);

grid on;
axis equal;

xlabel('Position x (cm)');
ylabel('Position y (cm)');
title('Trajectoire bonus plaque-sphere');

legend('Trajectoire interpolee','Points de passage');

%% 6. Positions en fonction du temps

figure;

subplot(2,1,1);
plot(t_ref,ref_x,'b',t1,x1*100,'ro');
grid on;
xlabel('Temps (s)');
ylabel('Position x (cm)');
title('Interpolation de x(t)');

subplot(2,1,2);
plot(t_ref,ref_y,'b',t1,y1*100,'ro');
grid on;
xlabel('Temps (s)');
ylabel('Position y (cm)');
title('Interpolation de y(t)');

%% 7. Enregistrement des points de reference

Temps = t_ref;
X_des = ref_x;
Y_des = ref_y;

save('Trajectoire_Bonus.mat','Temps','X_des','Y_des');
clc;close all;clear;
% reconstruction du compensateur
% Mp = 0.05;
% ts = 3;
% sigma_aj = -7;
% wa_aj = -0.4;
% 
% theta = atan(-pi/log(Mp));
% zeta = cos(theta);
% wn = 4/(zeta*ts)
% sigma = -(zeta*wn) + sigma_aj
% wa = wn*sin(theta) + wa_aj
% sd = sigma + 1j*wa;
% 
% delta_za = 0;
% delta_pa = -0;
% num = [0 0 0 0 571.4402];
% den = [1 35.3807 525.5567 0 0];
% Gsd   = polyval(num, sd)/polyval(den, sd);
% dphi  = mod(-180 - rad2deg(angle(Gsd)), 360);
% alpha = rad2deg(angle(sd));
% za = real(sd) - imag(sd)/tand((alpha + dphi)/2);
% pa = real(sd) - imag(sd)/tand((alpha - dphi)/2);
% 
% za = za + delta_za;
% pa = pa + delta_pa;
% 
% ka = 1/abs((sd - za)/(sd - pa)*Gsd);
% Ga = ka*tf([1 -za], [1 -pa]);

load('comp_temp_za-2_pa-60.mat');

figure;
hold on
plot(Time,Xpos(:,2),'r-')
plot(Time,Xpos(:,1),'b--')
grid on
legend('mes','cmd')
title('Position X')

figure;
hold on
plot(Time,Ypos(:,2),'r-')
plot(Time,Ypos(:,1),'b--')
grid on
legend('mes','cmd')
title('Position Y')

figure;
hold on
plot(Xpos(:,2),Ypos(:,2),'r-')
plot(Xpos(:,1),Ypos(:,1),'b--')
grid on
legend('mes','cmd')
title('Position XY')
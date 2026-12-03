%% Power curve of a wind turbine with a home-made BEM code
% For each mean wind speed U, runBEM chooses the rotor speed and the pitch
% angle, then computes power, thrust, torque and the coefficients Cp, Ct
% and Cq. See runBEM.m for the model and its options.
%
% The turbine is chosen by the name of its folder (next to runBEM.m):
%   '15MW' : IEA 15 MW reference wind turbine
%   '5MW'  : NREL 5 MW reference wind turbine
%
% Requires MATLAB R2019b or newer (arguments block, tiledlayout).

clearvars; close all; clc;
clear runBEM   % forget the blade data kept in memory by a previous run

%% BEM calculation for each wind speed
turbine = '15MW';   % turbine folder
U = 3:0.5:25;       % mean wind speeds (m/s)

tic
for ii = 1:numel(U)
    data(ii) = runBEM(U(ii), turbine);
end
toc

%% Plot P, coefficients, T and operating parameters vs the mean wind speed
% data is a structure array: [data.P] collects P of all wind speeds
R      = data(1).R;               % rotor radius (m)
Prated = data(1).Prated/1e6;      % rated power (MW)

figure
t = tiledlayout(2,2,"TileSpacing","tight");
title(t, data(1).turbine)

nexttile
plot([data.meanU], [data.P]/1e6, 'linewidth', 1.5)
hold on
P1 = 1/2*1.225*(pi*R.^2).*[data.Cp].*[data.meanU].^3;
plot([data.meanU], P1/1e6, 'r--','linewidth',1.5)
plot([U(1) U(end)], [Prated Prated], 'k--','linewidth',1.5)
grid on; axis tight; ylim([0 1.2*Prated])
xlabel('U (m/s)'); ylabel('P (MW)')
legend('BEM', '\rho A U^3 C_p/2', 'Rated', 'Location', 'southeast')

nexttile
plot([data.meanU], [data.Ct],'linewidth',1.5)
hold on
plot([data.meanU], [data.Cp],'linewidth',1.5)
plot([data.meanU], [data.Cq],'linewidth',1.5)
legend('C_t', 'C_p', 'C_q')
grid on; axis tight
xlabel('U (m/s)')

nexttile
plot([data.meanU], [data.T]/1e6,'linewidth',1.5)
grid on; axis tight
xlabel('U (m/s)'); ylabel('T (MN)')

nexttile
plot([data.meanU], [data.TSR],'linewidth',1.5)
hold on
plot([data.meanU], [data.RPM],'linewidth',1.5)
plot([data.meanU], [data.pitch],'linewidth',1.5)
legend('TSR (-)', 'RPM', 'Pitch (deg)', 'Location', 'northeast')
grid on; axis tight
xlabel('U (m/s)')
set(findall(gcf,'-property','FontSize'),'FontSize',14,'FontName','Times')
%% Spanwise distributions for a few wind speeds
figure
t = tiledlayout(1,2,"TileSpacing","tight");
title(t, data(1).turbine)
Uplot = [5 9 15 25];   % wind speeds to show (m/s)
for k = 1:numel(Uplot)
    ii = find(U == Uplot(k));
    nexttile(1); plot(data(ii).r, data(ii).a, 'linewidth', 1.5); hold on
    nexttile(2); plot(data(ii).r, data(ii).alpha, 'linewidth', 1.5); hold on
end
nexttile(1); grid on; xlabel('r (m)'); ylabel('Axial induction a (-)')
legend("U = " + Uplot + " m/s", 'Location', 'best')
nexttile(2); grid on; xlabel('r (m)'); ylabel('Angle of attack \alpha (deg)')
set(findall(gcf,'-property','FontSize'),'FontSize',14,'FontName','Times')
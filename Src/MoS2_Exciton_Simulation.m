
clear;
clc;
close all;

%% 1. Physical Parameters

C = 1.43996448;
hbar2_2m0 = 0.0380998;

me = 0.47;
mh = 0.54;
mu = (me*mh)/(me+mh);

kappa = 2.45;
r0 = 3.30;

Rmax = 100;
N = 5000;

outputFolder = 'Results';

if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end

blue = [0.09 0.36 0.62];
teal = [0.00 0.55 0.55];
orange = [0.88 0.43 0.10];
purple = [0.48 0.32 0.70];
dark = [0.16 0.19 0.23];
gray = [0.82 0.84 0.87];

fprintf('\nMoS2 EXCITON SIMULATION\n');
fprintf('-----------------------\n');
fprintf('Electron mass       : %.4f m0\n',me);
fprintf('Hole mass           : %.4f m0\n',mh);
fprintf('Reduced mass        : %.4f m0\n',mu);
fprintf('Dielectric constant : %.4f\n',kappa);
fprintf('Screening length    : %.4f nm\n',r0);
fprintf('Maximum radius      : %.2f nm\n',Rmax);
fprintf('Number of points    : %d\n',N);

%% 2. Ground State Calculation

[E0,psi,r,V,P] = solveExciton(N,Rmax,C,...
    hbar2_2m0,mu,kappa,r0);

Eb = -E0;
dr = Rmax/N;

normalization = 2*pi*sum(r.*abs(psi).^2)*dr;
P_integral = sum(P)*dr;

[Pmax,index] = max(P);
r_peak = r(index);

fprintf('\nGROUND STATE RESULTS\n');
fprintf('--------------------\n');
fprintf('Ground-state energy      : %.8f eV\n',E0);
fprintf('Binding energy            : %.8f eV\n',Eb);
fprintf('Binding energy            : %.5f meV\n',Eb*1000);
fprintf('Normalization             : %.8f\n',normalization);
fprintf('Probability integral      : %.8f\n',P_integral);
fprintf('Most probable separation  : %.4f nm\n',r_peak);

%% 01. Interaction Potential

fig = figure('Color','w','Position',[100 100 950 680]);

plot(r,V,'Color',blue,'LineWidth',2.8);
hold on;

V_C = -C./(kappa*r);
V_C(r < 8) = NaN;

plot(r,V_C,'--','Color',orange,'LineWidth',2);

xlabel('Electron-Hole Separation, r (nm)','FontSize',15);
ylabel('Interaction Potential, V(r) (eV)','FontSize',15);

title('Rytova-Keldysh Interaction Potential',...
    'FontSize',17,'FontWeight','bold');

legend('Rytova-Keldysh Potential',...
    'Coulomb Asymptote',...
    'Location','best',...
    'FontSize',11);

text(0.96,0.94,...
    sprintf('\\kappa = %.2f\nr_0 = %.2f nm',kappa,r0),...
    'Units','normalized',...
    'HorizontalAlignment','right',...
    'VerticalAlignment','top',...
    'FontSize',13,...
    'FontWeight','bold',...
    'BackgroundColor','w',...
    'EdgeColor',gray,...
    'Margin',9);

xlim([0 20]);

applyStyle(gca,dark,gray);

saveFigure(fig,outputFolder,'01_Interaction_Potential');

%% 02. Ground-State Wavefunction

fig = figure('Color','w','Position',[100 100 950 680]);

plot(r,psi,'Color',blue,'LineWidth',2.8);

xlabel('Electron-Hole Separation, r (nm)','FontSize',15);
ylabel('Wavefunction, \psi(r) (nm^{-1})','FontSize',15);

title('Exciton Ground-State Wavefunction',...
    'FontSize',17,'FontWeight','bold');

xlim([0 20]);

applyStyle(gca,dark,gray);

saveFigure(fig,outputFolder,'02_Ground_State_Wavefunction');

%% 03. Radial Probability Density

fig = figure('Color','w','Position',[100 100 950 680]);

plot(r,P,'Color',teal,'LineWidth',2.8);
hold on;

plot(r_peak,Pmax,'o',...
    'MarkerSize',9,...
    'MarkerFaceColor',orange,...
    'MarkerEdgeColor','w',...
    'LineWidth',1.2);

xline(r_peak,'--','Color',orange,'LineWidth',1.5);

text(r_peak+0.5,Pmax,...
    sprintf('r_{peak} = %.3f nm',r_peak),...
    'Color',orange,...
    'FontSize',12,...
    'FontWeight','bold');

xlabel('Electron-Hole Separation, r (nm)','FontSize',15);
ylabel('Radial Probability Density, P(r) (nm^{-1})','FontSize',15);

title('Radial Probability Density of MoS_2 Exciton',...
    'FontSize',17,'FontWeight','bold');

xlim([0 20]);

applyStyle(gca,dark,gray);

saveFigure(fig,outputFolder,'03_Radial_Probability_Density');

%% 04. Binding Energy vs Dielectric Constant

kappa_values = [1.5 2.0 2.45 3.0 4.0];
Eb_kappa = zeros(size(kappa_values));

for j = 1:length(kappa_values)

    Ej = solveExcitonEnergy(N,Rmax,C,...
        hbar2_2m0,mu,kappa_values(j),r0);

    Eb_kappa(j) = -Ej*1000;

end

fig = figure('Color','w','Position',[100 100 950 680]);

plot(kappa_values,Eb_kappa,'o-',...
    'Color',purple,...
    'LineWidth',2.8,...
    'MarkerSize',9,...
    'MarkerFaceColor',purple,...
    'MarkerEdgeColor','w');

xlabel('Dielectric Constant, \kappa','FontSize',15);
ylabel('Binding Energy, E_b (meV)','FontSize',15);

title('Exciton Binding Energy vs Dielectric Constant',...
    'FontSize',17,'FontWeight','bold');

applyStyle(gca,dark,gray);

saveFigure(fig,outputFolder,'04_Binding_Energy_vs_Kappa');

%% 05. Numerical Convergence: Grid Resolution

N_values = [200 400 600 800 1200 1600 2400 3200 4800];

Eb_convergence = zeros(size(N_values));

fprintf('\nGRID CONVERGENCE\n');
fprintf('----------------\n');
fprintf('Grid Points       Binding Energy (meV)\n');

for j = 1:length(N_values)

    Ej = solveExcitonEnergy(N_values(j),Rmax,C,...
        hbar2_2m0,mu,kappa,r0);

    Eb_convergence(j) = -Ej*1000;

    fprintf('%5d             %.6f\n',...
        N_values(j),Eb_convergence(j));

end

reference_Eb = Eb_convergence(end);

relative_error = abs(Eb_convergence-reference_Eb)...
    /reference_Eb*100;

fprintf('\nRELATIVE DIFFERENCE FROM FINEST GRID\n');

for j = 1:length(N_values)

    fprintf('N = %5d : %.6f %%\n',...
        N_values(j),relative_error(j));

end

fprintf('\nDifference between last two grids: %.6f meV\n',...
    abs(Eb_convergence(end)-Eb_convergence(end-1)));

%% 05A. Binding Energy Convergence Plot

fig = figure('Color','w','Position',[100 100 950 680]);

plot(N_values,Eb_convergence,'o-',...
    'Color',orange,...
    'LineWidth',2.8,...
    'MarkerSize',9,...
    'MarkerFaceColor',orange,...
    'MarkerEdgeColor','w');

hold on;

yline(reference_Eb,'--',...
    'Color',dark,...
    'LineWidth',1.5);

xlabel('Number of Grid Points, N','FontSize',15);
ylabel('Binding Energy, E_b (meV)','FontSize',15);

title('Numerical Convergence of Exciton Binding Energy',...
    'FontSize',17,'FontWeight','bold');

legend('Numerical Results','Finest-Grid Reference',...
    'Location','northeast','FontSize',11);

applyStyle(gca,dark,gray);

saveFigure(fig,outputFolder,'05_Numerical_Convergence');

%% 06. Relative Convergence Error

fig = figure('Color','w','Position',[100 100 950 680]);

valid = relative_error > 0 & isfinite(relative_error);

semilogy(N_values(valid),relative_error(valid),'o-',...
    'Color',blue,...
    'LineWidth',2.8,...
    'MarkerSize',9,...
    'MarkerFaceColor',blue,...
    'MarkerEdgeColor','w');

xlabel('Number of Grid Points, N','FontSize',15);
ylabel('Relative Difference (%)','FontSize',15);

title('Relative Numerical Convergence Error',...
    'FontSize',17,'FontWeight','bold');

ylim([1e-3 10]);

applyStyle(gca,dark,gray);

saveFigure(fig,outputFolder,'06_Relative_Convergence_Error');

%% 07. Domain-Size Convergence

Rmax_values = [60 80 100 120 150];

target_dr = 0.02;

N_Rmax = round(Rmax_values/target_dr);

Eb_Rmax = zeros(size(Rmax_values));

fprintf('\nDOMAIN-SIZE CONVERGENCE\n');
fprintf('-----------------------\n');
fprintf('Rmax (nm)    N       Binding Energy (meV)\n');

for j = 1:length(Rmax_values)

    Ej = solveExcitonEnergy(N_Rmax(j),Rmax_values(j),C,...
        hbar2_2m0,mu,kappa,r0);

    Eb_Rmax(j) = -Ej*1000;

    fprintf('%7.1f   %5d       %.6f\n',...
        Rmax_values(j),N_Rmax(j),Eb_Rmax(j));

end

reference_Rmax_Eb = Eb_Rmax(end);

Rmax_error = abs(Eb_Rmax-reference_Rmax_Eb)...
    /reference_Rmax_Eb*100;

fprintf('\nRELATIVE DIFFERENCE FROM LARGEST DOMAIN\n');

for j = 1:length(Rmax_values)

    fprintf('Rmax = %5.1f nm : %.6f %%\n',...
        Rmax_values(j),Rmax_error(j));

end

fprintf('\nDifference between last two domains: %.6f meV\n',...
    abs(Eb_Rmax(end)-Eb_Rmax(end-1)));

%% 07A. Domain-Size Convergence Plot

fig = figure('Color','w','Position',[100 100 950 680]);

plot(Rmax_values,Eb_Rmax,'o-',...
    'Color',teal,...
    'LineWidth',2.8,...
    'MarkerSize',9,...
    'MarkerFaceColor',teal,...
    'MarkerEdgeColor','w');

hold on;

yline(reference_Rmax_Eb,'--',...
    'Color',dark,...
    'LineWidth',1.5);

xlabel('Maximum Radial Distance, R_{max} (nm)','FontSize',15);
ylabel('Binding Energy, E_b (meV)','FontSize',15);

title('Domain-Size Convergence of Exciton Binding Energy',...
    'FontSize',17,'FontWeight','bold');

legend('Numerical Results','Largest-Domain Reference',...
    'Location','best','FontSize',11);

applyStyle(gca,dark,gray);

saveFigure(fig,outputFolder,'07_Domain_Size_Convergence');


fprintf('\nDOMAIN-SIZE CONVERGENCE\n');
fprintf('-----------------------\n');
fprintf('Rmax (nm)    N       Binding Energy (meV)\n');

for j = 1:length(Rmax_values)

    fprintf('%7.1f   %5d       %.12f\n',...
        Rmax_values(j),N_Rmax(j),Eb_Rmax(j));

end

fprintf('\nDIFFERENCES FROM LARGEST DOMAIN\n');

for j = 1:length(Rmax_values)

    fprintf('Rmax = %5.1f nm : %.12e meV\n',...
        Rmax_values(j),...
        abs(Eb_Rmax(j)-Eb_Rmax(end)));

end
%% 8. Save Results

Results.me = me;
Results.mh = mh;
Results.mu = mu;

Results.kappa = kappa;
Results.r0 = r0;

Results.Rmax = Rmax;
Results.N = N;

Results.r = r;
Results.V = V;
Results.psi = psi;
Results.P = P;

Results.E0 = E0;
Results.Eb = Eb;

Results.normalization = normalization;
Results.P_integral = P_integral;
Results.r_peak = r_peak;

Results.kappa_values = kappa_values;
Results.Eb_kappa = Eb_kappa;

Results.N_values = N_values;
Results.Eb_convergence = Eb_convergence;
Results.relative_error = relative_error;

Results.Rmax_values = Rmax_values;
Results.N_Rmax = N_Rmax;
Results.Eb_Rmax = Eb_Rmax;
Results.Rmax_error = Rmax_error;

save(fullfile(outputFolder,'Exciton_Results.mat'),'Results');

fprintf('\nALL CALCULATIONS COMPLETED\n');
fprintf('--------------------------\n');
fprintf('Figures saved in: %s\n',outputFolder);
fprintf('Numerical data saved successfully.\n');

%% Functions

function [E0,psi,r,V,P] = solveExciton(N,Rmax,C,...
    hbar2_2m0,mu,kappa,r0)

    dr = Rmax/N;
    r = ((1:N)'-0.5)*dr;

    V = calculateRK(r,C,kappa,r0);

    alpha = hbar2_2m0/mu;
    weights = r*dr;

    K = sparse(N,N);

    for i = 1:N-1

        K(i,i) = K(i,i)+i;
        K(i+1,i+1) = K(i+1,i+1)+i;

        K(i,i+1) = -i;
        K(i+1,i) = -i;

    end

    K(N,N) = K(N,N)+2*N;

    M = spdiags(weights,0,N,N);

    A = alpha*K+spdiags(V.*weights,0,N,N);

    options.tol = 1e-10;
    options.maxit = 3000;

    [psi,E_matrix] = eigs(A,M,1,'sa',options);

    E0 = real(E_matrix(1,1));
    psi = real(psi);

    if psi(1) < 0
        psi = -psi;
    end

    normalization = sqrt(2*pi*sum(r.*abs(psi).^2)*dr);

    psi = psi/normalization;

    P = 2*pi*r.*abs(psi).^2;

end

function E0 = solveExcitonEnergy(N,Rmax,C,...
    hbar2_2m0,mu,kappa,r0)

    [E0,~,~,~,~] = solveExciton(N,Rmax,C,...
        hbar2_2m0,mu,kappa,r0);

end

function V = calculateRK(r,C,kappa,r0)

    u = linspace(0,10,2001);

    x = r/r0;

    integrand = exp(-x*sinh(u));

    integralValue = trapz(u,integrand,2);

    H0_minus_Y0 = (2/pi)*integralValue;

    V = -(pi*C/(2*kappa*r0))*H0_minus_Y0;

end

function applyStyle(ax,dark,gray)

    set(ax,...
        'FontName','Arial',...
        'FontSize',13,...
        'LineWidth',1.2,...
        'TickDir','out',...
        'Box','off',...
        'XColor',dark,...
        'YColor',dark,...
        'GridColor',gray,...
        'GridAlpha',0.35,...
        'Layer','top');

    grid(ax,'on');

end

function saveFigure(fig,folder,name)

    exportgraphics(fig,...
        fullfile(folder,[name '.png']),...
        'Resolution',600);

    exportgraphics(fig,...
        fullfile(folder,[name '.pdf']),...
        'ContentType','vector');

end
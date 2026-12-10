params = struct();
%bats and Virus
params.muB      = 1.3699e-4;
params.LambdaB  = 0.411;
params.muBV     = 6.22043e-4;
params.tauB     = 1e-6;
params.re       = 0.5;
params.rd       = 0.1;

% Pigs
params.LambdaP  = 300.3;
params.muP      = 0.002747;
params.muPV     = 0.000374955;
params.lambdaP  = 1.20377e-7;
params.lambdaB  = 1.67739e-6;
params.lambdaV  = 5e-7;

% Humans
params.LambdaH  = 6.69852;
params.muH      = 3.79e-5;
params.sigma    = 1/8.34;
params.eta      = 1;
params.deltaI   = 0.04;
params.deltaH   = 0.06;
params.rI       = 0.02;
params.rH       = 0.04;
params.theta    = 1/1.71;
params.betaV    = 2e-11;
params.betaB    = 3.7756e-7;
params.betaP    = 4.52495e-6;
params.betaI    = 5.93e-7;
params.betaD    = 5.08e-7;
params.qL       = 0.7;
params.qU       = 0.3;
params.kI       = 0.5;
params.kD       = 0.3;
params.M        = 2000;
params.rho_NL   = 0.2;
params.rho_LN   = 0.2;
params.rho_LU   = 0.1;
params.rho_UL   = 0.1;
params.xiN      = 0.01;
params.xiL      = 0.01;
params.xiU      = 0.01;


SB0 = params.LambdaB / params.muB;
SP0 = params.LambdaP / params.muP;
SH0 = params.LambdaH / params.muH;
X0 = zeros(14,1);
X0(1) = 0.99 * SB0;
X0(2) = 0.01 * SB0;
X0(4) = SP0;
X0(6) = SH0;

tspan = (0:0.025:1000)';
opts = odeset('RelTol',1e-8,'AbsTol',1e-10);

k_pairs = [
    0.0,   0.0;
    0.02,  0.01;
    0.1,   0.05;
    0.5,   0.3;
    2.5,   1.5;
    10.0,  6.0
];
line_styles = {'-', '--', '-.', ':', '-', '--'};
num_cases = size(k_pairs,1);
colors = lines(num_cases);
legend_labels = cell(num_cases,1);
peak_Hi = zeros(num_cases,1);
peak_time = zeros(num_cases,1);


fig_m  = figure('Name','Information Function m(t)','NumberTitle','off','Color','w');
ax_m = axes('Parent',fig_m); hold(ax_m,'on');
fig_Hi = figure('Name','Infectious Humans Hi(t)','NumberTitle','off','Color','w');
ax_Hi = axes('Parent',fig_Hi); hold(ax_Hi,'on');
fig_D  = figure('Name','Cumulative Deaths D(t)','NumberTitle','off','Color','w');
ax_D = axes('Parent',fig_D); hold(ax_D,'on');

for idx = 1:num_cases
    par_temp = params;
    par_temp.kI = k_pairs(idx,1);
    par_temp.kD = k_pairs(idx,2);

    [t_sim,X_sim] = ode45(@(t,X) nipah_ode(t,X,par_temp),tspan,X0,opts);

    Hh_sim = X_sim(:,13);
    Hd_sim = X_sim(:,12);

    m_sim = (par_temp.kI*Hh_sim + par_temp.kD*Hd_sim) ./ ...
        (par_temp.M + par_temp.kI*Hh_sim + par_temp.kD*Hd_sim);

    Hi_sim = X_sim(:,11);
    D_sim = X_sim(:,14);

    [peak_Hi(idx),peak_idx] = max(Hi_sim);
    peak_time(idx) = t_sim(peak_idx);

    legend_labels{idx} = sprintf('k_I = %.2g, k_D = %.2g', ...
        par_temp.kI,par_temp.kD);

    plot(ax_m,t_sim,m_sim,'LineStyle',line_styles{idx}, ...
        'Color',colors(idx,:),'LineWidth',1.8);

    plot(ax_Hi,t_sim,Hi_sim,'LineStyle',line_styles{idx}, ...
        'Color',colors(idx,:),'LineWidth',1.8);

    plot(ax_D,t_sim,D_sim,'LineStyle',line_styles{idx}, ...
        'Color',colors(idx,:),'LineWidth',1.8);
end

%% Figure 1
xlim(ax_m,[0 1000]); ylim(ax_m,[0 1.05]);
xlabel(ax_m,'Time (days)'); ylabel(ax_m,'m(t)');
legend(ax_m,legend_labels,'Location','best'); grid(ax_m,'on');

%% Figure 2
xlim(ax_Hi,[0 1000]);
xlabel(ax_Hi,'Time (days)'); ylabel(ax_Hi,'H_i(t)');
legend(ax_Hi,legend_labels,'Location','northeast'); grid(ax_Hi,'on');

%% Figure 3
xlim(ax_D,[0 1000]);
xlabel(ax_D,'Time (days)'); ylabel(ax_D,'D(t)');
legend(ax_D,legend_labels,'Location','southeast'); grid(ax_D,'on');

%% Figure 4
fig_peak = figure('Name','Peak Infectious Population', ...
    'NumberTitle','off','Color','w','Position',[100 100 1000 480]);
ax_peak = axes('Parent',fig_peak); hold(ax_peak,'on'); box(ax_peak,'on');
plot(ax_peak,1:num_cases,peak_Hi,'-o', ...
    'Color',[0 0.4470 0.7410],'LineWidth',1.8, ...
    'MarkerSize',7,'MarkerFaceColor',[0 0.4470 0.7410]);

xticks(ax_peak,1:num_cases);
pair_labels = arrayfun(@(j) sprintf('(%g,%g)',k_pairs(j,1),k_pairs(j,2)), ...
    1:num_cases,'UniformOutput',false);
xticklabels(ax_peak,pair_labels);
xlabel(ax_peak,'$(k_I,k_D)$','Interpreter','latex');
ylabel(ax_peak,'$\max H_i(t)$','Interpreter','latex');
xlim(ax_peak,[0.65 num_cases+0.35]);
span = max(max(peak_Hi)-min(peak_Hi),1);
pad = max(60,0.15*span);
ylim(ax_peak,[max(0,min(peak_Hi)-pad),max(peak_Hi)+pad]);
set(ax_peak,'FontSize',12,'Layer','top');
grid(ax_peak,'off');

PeakTable = table(k_pairs(:,1),k_pairs(:,2),peak_Hi,peak_time, ...
    'VariableNames',{'kI','kD','Peak_Hi','Peak_Time_days'});
disp(PeakTable);
writetable(PeakTable,'Hi_peak_sensitivity.csv');
[bestPeak,bestIdx] = min(peak_Hi);
fprintf('Lowest sampled peak: %.6f at (kI,kD)=(%g,%g), day %.3f.\n', ...
    bestPeak,k_pairs(bestIdx,1),k_pairs(bestIdx,2),peak_time(bestIdx));
fprintf('Simulation finished. Peak results saved to CSV.\n');

figures = {fig_m, fig_Hi, fig_D, fig_peak};
filenames = {'m_sensitivity.png','Hi_sensitivity.png', ...
             'D_sensitivity.png','Hi_peak_sensitivity.png'};
export_ok = true;
for j = 1:numel(figures)
    try
        drawnow;
        exportgraphics(figures{j},filenames{j},'Resolution',300);
        fprintf('Saved %s\n',filenames{j});
    catch ME
        export_ok = false;
        warning('Could not export %s: %s',filenames{j},ME.message);
    end
end
try
    drawnow;
    exportgraphics(fig_peak,'Hi_peak_sensitivity.pdf','ContentType','vector');
    fprintf('Saved Hi_peak_sensitivity.pdf\n');
catch ME
    export_ok = false;
    warning('Could not export Hi_peak_sensitivity.pdf: %s',ME.message);
end
if export_ok
    fprintf('All four figures exported successfully.\n');
else
    fprintf('One or more exports failed. See the warning messages above.\n');
end


function dX = nipah_ode(~,X,par)
Bs = X(1);  Bi = X(2);  V = X(3);
Ps = X(4);  Pi = X(5);
HN = X(6);  HL = X(7);  HU = X(8);
Hr = X(9);  E = X(10);
Hi = X(11); Hd = X(12); Hh = X(13);

m = (par.kI*Hh + par.kD*Hd)/(par.M + par.kI*Hh + par.kD*Hd);
g1 = par.rho_NL*m;
g2 = par.rho_LN*(1-m);
g3 = par.rho_LU*m;
g4 = par.rho_UL*(1-m);
lambdaH = par.betaV*V + par.betaB*Bi + par.betaP*Pi + par.betaI*Hi + par.betaD*Hd;

dX = zeros(14,1);
dX(1) = par.LambdaB - par.tauB*V*Bs - par.muB*Bs;
dX(2) = par.tauB*V*Bs - (par.muB + par.muBV)*Bi;
dX(3) = par.re*Bi - par.rd*V;
dX(4) = par.LambdaP - (par.muP + par.lambdaP*Pi + par.lambdaB*Bi + par.lambdaV*V)*Ps;
dX(5) = (par.lambdaP*Pi + par.lambdaB*Bi + par.lambdaV*V)*Ps - (par.muP + par.muPV)*Pi;
dX(6) = par.LambdaH + par.xiN*Hr + g2*HL - (par.muH + lambdaH + g1)*HN;
dX(7) = g1*HN + g4*HU + par.xiL*Hr - (g2 + g3 + par.muH + par.qL*lambdaH)*HL;
dX(8) = g3*HL + par.xiU*Hr - (g4 + par.qU*lambdaH + par.muH)*HU;
dX(9) = par.rI*Hi + par.rH*Hh - (par.xiU + par.xiN + par.xiL + par.muH)*Hr;
dX(10) = lambdaH*HN + par.qU*lambdaH*HU + par.qL*lambdaH*HL - (par.muH + par.sigma)*E;
dX(11) = par.sigma*E - (par.eta + par.deltaI + par.rI)*Hi;
dX(12) = par.deltaI*Hi + par.deltaH*Hh - par.theta*Hd;
dX(13) = par.eta*Hi - (par.deltaH + par.rH)*Hh;
dX(14) = par.deltaI*Hi + par.deltaH*Hh;
end

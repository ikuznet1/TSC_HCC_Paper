% Figure S2B: Exponential kinetic fit for iLID optogenetic recruitment of TFE3
% to the lysosome (LAMP1-iLID anchor).
%
% Requires MATLAB with the Curve Fitting Toolbox.
% Run from figureS2_ilid_optogenetics/scripts/.

script_dir = fileparts(mfilename('fullpath'));
data_path = fullfile(script_dir, '..', 'data', 'Data_All.xlsx');

data = readtable(data_path, 'Sheet', 'Raw_Data');
time = data{:, 1};
t = time(1:48);
d = data{1:48, 17};

%% Nonlinear least-squares exponential fit: y = 1 - exp(-t / tau)
fo = fitoptions('Method', 'NonlinearLeastSquares', ...
                'Lower', [0], ...
                'Upper', [Inf], ...
                'StartPoint', [1]);
ft = fittype('(1-exp(-x/a))', 'options', fo);

[cf, gof2] = fit(t, d, ft);
ci = confint(cf);
fitfun = @(t, a) 1 - exp(-t ./ a);
tc = cf.a;
fprintf('Fitted time constant tau = %.3f (95%% CI: [%.3f, %.3f]), R^2 = %.4f\n', ...
        tc, ci(1), ci(2), gof2.rsquare);

bordt = [t; flipud(t)];
bord = [fitfun(t, ci(1)); flipud(fitfun(t, ci(2)))];

figure('Color', 'w');
plot(t(1:8), mean(reshape(d, [8, 6])'), 'ok', 'MarkerFaceColor', 'k', 'MarkerSize', 10);
hold on;
plot(t(1:8), cf(t(1:8)), 'k', 'LineWidth', 2);
ylim([0, 1.1]);
fill(bordt, bord, 'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
box off;
set(gca, 'linew', 2);
set(gca, 'tickdir', 'out');
set(gca, 'fontsize', 20);
xlabel('Time (min)');
ylabel('Normalized pTFE3 (S320)');

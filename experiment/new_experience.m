% =========================
% Original experiment logic (DO NOT CHANGE) + 5 trials per dimension
% =========================

clear; clc; close all;

numN = 50;
numR = 5;

% Preallocate (numR x numN)
errorE_2norm      = zeros(numR, numN);
errorF_2norm      = zeros(numR, numN);
errorvalue_2norm  = zeros(numR, numN);
runtim            = zeros(numR, numN);
itertime          = zeros(numR, numN);

n_list = (1:numN) * 20;

h = waitbar(0, 'Running experiments...', 'Name', 'QR Schur Experiments');
step = 0;
total_steps = numN * numR;

for j = 1:numN
    n = j*20;

    for r = 1:numR
        % --- keep your original sampling logic (new matrix each run) ---
        A = randi([1,1000], n, n);
        n = length(A);
        B = A;

        t = cputime;

        % 注意：你原主程序这里用的是 [time,A,Q,L]，严格保留
        [time, A, Q, L] = QR_nonsymmetric(A);  % A为Schur形式(拟上三角)，L含复特征值等(按你实现)

        k = length(L);
        i = 1;

        itertime(r, j) = time;

        % 你原来的：遍历Schur对角块补充实特征值（严格保留）
        while (i <= n)
            if (i == n)
                if (A(i, i-1) == 0)
                    k = k + 1;
                    L(k) = A(i, i);
                end
                break;
            else
                if (A(i+1, i) == 0)
                    k = k + 1;
                    L(k) = A(i, i);
                    i = i + 1;
                else
                    % 跳过次对角元不为0的（共轭复特征值，已经加入L中）
                    i = i + 2;
                end
            end
        end

        t = cputime - t;

        % 你原来的误差计算方式（严格保留：默认2范数、这个表达式形式不改）
        errorE_2norm(r, j) = norm(B - Q'*A*Q) / norm(B);
        errorF_2norm(r, j) = norm(Q*Q' - eye(n));
        errorvalue_2norm(r, j) = norm( ...
            (sort(L','descend') - sort(eig(B),'descend')) ./ sort(eig(B),'descend') ...
        );

        runtim(r, j) = t;

        % progress update (outside timing)
        step = step + 1;
        waitbar(step/total_steps, h, sprintf('n = %d (%d/%d), trial %d/%d', n, j, numN, r, numR));
    end
end
close(h);

% =========================
% Plotting (ICML-style): median + IQR band
%   Error figs: optional faint scatter + band + median, log-y
%   Runtime/iters: band + median, fit on median, show equation
% =========================

% Assumes you already have:
%   n_list (1 x numN)
%   errorE_2norm (numR x numN)
%   errorF_2norm (numR x numN)
%   errorvalue_2norm (numR x numN)
%   runtim (numR x numN)
%   itertime (numR x numN)

outdir = fullfile(pwd, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end

% ---- global style (paper-friendly) ----
set(groot, 'defaultAxesFontName', 'Times New Roman');
set(groot, 'defaultTextFontName', 'Times New Roman');
set(groot, 'defaultAxesFontSize', 12);
set(groot, 'defaultTextFontSize', 12);
set(groot, 'defaultLineLineWidth', 1.6);

save_pdf = @(fig, name) exportgraphics(fig, fullfile(outdir, name), 'ContentType','vector');

% toggle: show faint scatter for error figures
show_scatter = true;

% ---- 1) Forward error ----
plot_error_band(n_list, errorE_2norm, ...
    'Forward error (2-norm)', ...
    'Forward error vs. matrix dimension', ...
    fullfile(outdir, 'forward_error.pdf'), ...
    show_scatter);

% ---- 2) Orthogonality error ----
plot_error_band(n_list, errorF_2norm, ...
    'Orthogonality error (2-norm)', ...
    'Orthogonality error vs. matrix dimension', ...
    fullfile(outdir, 'orthogonality_error.pdf'), ...
    show_scatter);

% ---- 3) Eigenvalue relative error ----
plot_error_band(n_list, errorvalue_2norm, ...
    'Relative eigenvalue error (2-norm)', ...
    'Eigenvalue error vs. matrix dimension', ...
    fullfile(outdir, 'eig_rel_error.pdf'), ...
    show_scatter);

% ---- 4) Runtime: band + median + quadratic fit (on median) ----
plot_curve_band_with_fit(n_list, runtim, ...
    'Runtime (seconds)', ...
    'Runtime vs. matrix dimension', ...
    fullfile(outdir, 'runtime.pdf'), ...
    2);  % quadratic

% ---- 5) Iterations: band + median + linear fit (on median) ----
plot_curve_band_with_fit(n_list, itertime, ...
    'Iteration count', ...
    'Iteration count vs. matrix dimension', ...
    fullfile(outdir, 'double_shift_iters.pdf'), ...
    1);  % linear

fprintf('All figures saved to: %s\n', outdir);

% =========================
% local functions
% =========================

function plot_error_band(x, Y, ylab, ttl, outpath, show_scatter)
% Error plot: optional faint scatter + median line + IQR band, log-y.
% x: 1xN
% Y: R x N

x = x(:)';          % row
R = size(Y,1);
N = numel(x);

% quantiles per n
q1  = quantile(Y, 0.25, 1);
med = median(Y, 1);
q3  = quantile(Y, 0.75, 1);

fig = figure('Color','w'); hold on;

% optional scatter: all samples (faint)
if show_scatter
    x_all = repmat(x(:), R, 1);
    y_all = Y(:);
    scatter(x_all, y_all, 18, 'filled', ...
        'MarkerFaceAlpha', 0.18, 'MarkerEdgeAlpha', 0.18);
end

% IQR band
fill([x fliplr(x)], [q1 fliplr(q3)], [0.75 0.75 0.75], ...
    'EdgeColor','none', 'FaceAlpha',0.35);

% median curve
plot(x, med, 'LineWidth', 2);

grid on; box on;
xlabel('Matrix dimension $n$', 'Interpreter','latex');
ylabel(ylab, 'Interpreter','none');
title(ttl, 'Interpreter','none');

set(gca, 'YScale', 'log');

legend_entries = {};
if show_scatter
    legend_entries{end+1} = 'Samples (5 trials each $n$)';
end
legend_entries{end+1} = 'IQR band (Q1–Q3)';
legend_entries{end+1} = 'Median';

legend(legend_entries, 'Interpreter','latex', 'Location','best');

exportgraphics(fig, outpath, 'ContentType','vector');
close(fig);
end

function plot_curve_band_with_fit(x, Y, ylab, ttl, outpath, fit_order)
% Runtime/iters: median curve + IQR band + polynomial fit on median, show equation.
% x: 1xN
% Y: R x N

x = x(:)';          % row

q1  = quantile(Y, 0.25, 1);
med = median(Y, 1);
q3  = quantile(Y, 0.75, 1);

fig = figure('Color','w'); hold on;

% IQR band
fill([x fliplr(x)], [q1 fliplr(q3)], [0.75 0.75 0.75], ...
    'EdgeColor','none', 'FaceAlpha',0.35);

% median curve
plot(x, med, 'LineWidth', 2);

% fit on median
p = polyfit(x, med, fit_order);
yfit = polyval(p, x);
plot(x, yfit, 'LineWidth', 1.8);

grid on; box on;
xlabel('Matrix dimension $n$', 'Interpreter','latex');
ylabel(ylab, 'Interpreter','none');
title(ttl, 'Interpreter','none');

legend({'IQR band (Q1–Q3)', 'Median', 'Fit (on median)'}, ...
    'Interpreter','latex', 'Location','northwest');

% equation text
if fit_order == 2
    eqtxt = sprintf('Quadratic fit: y = %.4g x^2 %+ .4g x %+ .4g', p(1), p(2), p(3));
elseif fit_order == 1
    eqtxt = sprintf('Linear fit: y = %.4g x %+ .4g', p(1), p(2));
else
    eqtxt = sprintf('Poly(%d) fit', fit_order);
end

text(x(round(0.08*numel(x))), max(med)*0.85, eqtxt, 'FontSize', 11);

exportgraphics(fig, outpath, 'ContentType','vector');
close(fig);
end

% =========================
% Result saving (same as before, but now matrices are 5x50)
% =========================

save(fullfile(outdir, 'results.mat'), ...
    'n_list', ...
    'errorE_2norm', ...
    'errorF_2norm', ...
    'errorvalue_2norm', ...
    'runtim', ...
    'itertime', ...
    'numR', 'numN');

% long-format CSV: one row = (n, trial)
n_col = repmat(n_list(:), numR, 1);
trial_col = repelem((1:numR)', numN);

results_table = table( ...
    n_col, ...
    trial_col, ...
    errorE_2norm(:), ...
    errorF_2norm(:), ...
    errorvalue_2norm(:), ...
    runtim(:), ...
    itertime(:), ...
    'VariableNames', { ...
        'n', 'trial', ...
        'forward_error_2norm', ...
        'orthogonality_error_2norm', ...
        'eigenvalue_error_2norm', ...
        'runtime_seconds', ...
        'iteration_count' ...
    } ...
);

writetable(results_table, fullfile(outdir, 'results_table.csv'));

fprintf('Results saved:\n');
fprintf('  - %s\n', fullfile(outdir, 'results.mat'));
fprintf('  - %s\n', fullfile(outdir, 'results_table.csv'));

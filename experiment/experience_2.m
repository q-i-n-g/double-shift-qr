% =========================
% Robustness to Ill-Conditioning Test
% 测试病态矩阵的鲁棒性：Hilbert, Frank, Grcar 矩阵
% =========================

clear; clc; close all;

% 测试维度
n_list = [5, 10, 50, 100, 500, 1000];
numN = length(n_list);

% 矩阵类型
matrix_types = {'Hilbert', 'Frank', 'Grcar'};
numTypes = length(matrix_types);

% 预分配结果矩阵 (numTypes x numN)
errorE_2norm      = zeros(numTypes, numN);
errorF_2norm      = zeros(numTypes, numN);
errorvalue_2norm  = zeros(numTypes, numN);
runtim            = zeros(numTypes, numN);
itertime          = zeros(numTypes, numN);
condition_numbers = zeros(numTypes, numN);

fprintf('开始病态矩阵鲁棒性测试...\n');
fprintf('测试矩阵类型: %s\n', strjoin(matrix_types, ', '));
fprintf('测试维度: %s\n', mat2str(n_list));
fprintf('========================================\n\n');

h = waitbar(0, 'Running experiments...', 'Name', 'Ill-Conditioning Test');
step = 0;
total_steps = numTypes * numN;

for type_idx = 1:numTypes
    matrix_type = matrix_types{type_idx};
    fprintf('测试矩阵类型: %s\n', matrix_type);
    
    for n_idx = 1:numN
        n = n_list(n_idx);
        
        % 生成不同类型的病态矩阵
        switch matrix_type
            case 'Hilbert'
                A = hilb(n);
            case 'Frank'
                A = gallery('frank', n);
            case 'Grcar'
                A = gallery('grcar', n);
            otherwise
                error('Unknown matrix type: %s', matrix_type);
        end
        
        % 保存原始矩阵
        B = A;
        
        % 计算条件数
        condition_numbers(type_idx, n_idx) = cond(A);
        
        % 执行 QR Schur 分解
        t = cputime;
        [time, A_schur, Q, L] = QR_nonsymmetric(A);
        t = cputime - t;
        
        itertime(type_idx, n_idx) = time;
        runtim(type_idx, n_idx) = t;
        
        % 提取实数特征值（参考 main.m 的逻辑）
        k = length(L);
        i = 1;
        while(i <= n)
            if(i == n)
                if(A_schur(i, i-1) == 0)
                    k = k + 1;
                    L(k) = A_schur(i, i);
                end
                break;
            else
                if(A_schur(i+1, i) == 0)
                    k = k + 1;
                    L(k) = A_schur(i, i);
                    i = i + 1;
                else
                    % 跳过次对角元不为0的（共轭复特征值，已经加入L中）
                    i = i + 2;
                end
            end
        end
        
        % 计算误差（参考 main.m 的计算方式）
        % 向前误差：Q*B*Q' 应该等于 A_schur
        errorE_2norm(type_idx, n_idx) = norm(Q*B*Q' - A_schur) / norm(B);
        
        % 正交误差：Q 应该是正交矩阵
        errorF_2norm(type_idx, n_idx) = norm(Q*Q' - eye(n));
        
        % 特征值误差：与 MATLAB 的 eig 函数对比（与 new_experience.m 一致）
        errorvalue_2norm(type_idx, n_idx) = norm( ...
            (sort(L','descend') - sort(eig(B),'descend')) ./ sort(eig(B),'descend') ...
        );
        
        % 进度更新
        step = step + 1;
        waitbar(step/total_steps, h, ...
            sprintf('%s matrix, n = %d', matrix_type, n));
        
        fprintf('  n = %3d: 向前误差 = %.4e, 正交误差 = %.4e, 特征值误差 = %.4e, 条件数 = %.4e\n', ...
            n, errorE_2norm(type_idx, n_idx), errorF_2norm(type_idx, n_idx), ...
            errorvalue_2norm(type_idx, n_idx), condition_numbers(type_idx, n_idx));
    end
    fprintf('\n');
end
close(h);

fprintf('========================================\n');
fprintf('实验完成！\n\n');

% =========================
% 结果汇总表格
% =========================
fprintf('结果汇总:\n');
fprintf('%-10s %5s %15s %15s %15s %15s\n', ...
    '矩阵类型', '维度', '向前误差', '正交误差', '特征值误差', '条件数');
fprintf('%s\n', repmat('-', 1, 85));

for type_idx = 1:numTypes
    for n_idx = 1:numN
        fprintf('%-10s %5d %15.4e %15.4e %15.4e %15.4e\n', ...
            matrix_types{type_idx}, n_list(n_idx), ...
            errorE_2norm(type_idx, n_idx), ...
            errorF_2norm(type_idx, n_idx), ...
            errorvalue_2norm(type_idx, n_idx), ...
            condition_numbers(type_idx, n_idx));
    end
end
fprintf('\n');

% =========================
% Plotting (ICML-style): similar to new_experience.m
%   Error figs: log-y scale, clean lines
%   Runtime/iters: with polynomial fit, show equation
% =========================

outdir = fullfile(pwd, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end

% ---- global style (paper-friendly) ----
set(groot, 'defaultAxesFontName', 'Times New Roman');
set(groot, 'defaultTextFontName', 'Times New Roman');
set(groot, 'defaultAxesFontSize', 12);
set(groot, 'defaultTextFontSize', 12);
set(groot, 'defaultLineLineWidth', 1.6);

% ---- 1) Forward error ----
plot_error_comparison(n_list, errorE_2norm, matrix_types, ...
    'Forward error (2-norm)', ...
    'Forward error vs. matrix dimension', ...
    fullfile(outdir, 'ill_conditioning_forward_error.pdf'));

% ---- 2) Orthogonality error ----
plot_error_comparison(n_list, errorF_2norm, matrix_types, ...
    'Orthogonality error (2-norm)', ...
    'Orthogonality error vs. matrix dimension', ...
    fullfile(outdir, 'ill_conditioning_orthogonality_error.pdf'));

% ---- 3) Eigenvalue relative error ----
plot_error_comparison(n_list, errorvalue_2norm, matrix_types, ...
    'Relative eigenvalue error (inf-norm)', ...
    'Eigenvalue error vs. matrix dimension', ...
    fullfile(outdir, 'ill_conditioning_eigenvalue_error.pdf'));

% ---- 4) Condition number ----
plot_error_comparison(n_list, condition_numbers, matrix_types, ...
    'Condition number', ...
    'Condition number vs. matrix dimension', ...
    fullfile(outdir, 'ill_conditioning_condition_number.pdf'));

% ---- 5) Runtime: with quadratic fit ----
plot_curve_comparison_with_fit(n_list, runtim, matrix_types, ...
    'Runtime (seconds)', ...
    'Runtime vs. matrix dimension', ...
    fullfile(outdir, 'ill_conditioning_runtime.pdf'), ...
    2);  % quadratic

% ---- 6) Iterations: with linear fit ----
plot_curve_comparison_with_fit(n_list, itertime, matrix_types, ...
    'Iteration count', ...
    'Iteration count vs. matrix dimension', ...
    fullfile(outdir, 'ill_conditioning_iterations.pdf'), ...
    1);  % linear

fprintf('All figures saved to: %s\n', outdir);

% =========================
% local functions
% =========================

function plot_error_comparison(x, Y, labels, ylab, ttl, outpath)
% Error plot: multiple curves with log-y scale, similar style to new_experience.m
% x: 1xN (dimensions)
% Y: numTypes x N (one row per matrix type)
% labels: cell array of matrix type names

x = x(:)';
numTypes = size(Y, 1);
N = numel(x);

fig = figure('Color','w'); hold on;

% Colors for different matrix types (use lines colormap)
colors = lines(numTypes);

% Plot each matrix type with different colors
for type_idx = 1:numTypes
    plot(x, Y(type_idx, :), 'o-', 'LineWidth', 2, 'MarkerSize', 6, ...
        'Color', colors(type_idx, :), 'MarkerFaceColor', colors(type_idx, :));
end

grid on; box on;
xlabel('Matrix dimension $n$', 'Interpreter','latex');
ylabel(ylab, 'Interpreter','none');
title(ttl, 'Interpreter','none');

set(gca, 'YScale', 'log');

legend(labels, 'Interpreter','none', 'Location','best');

exportgraphics(fig, outpath, 'ContentType','vector');
close(fig);
end

function plot_curve_comparison_with_fit(x, Y, labels, ylab, ttl, outpath, fit_order)
% Runtime/iters: multiple curves with polynomial fit on each, show equations.
% x: 1xN
% Y: numTypes x N
% fit_order: 1 for linear, 2 for quadratic

x = x(:)';
numTypes = size(Y, 1);
N = numel(x);

fig = figure('Color','w'); hold on;

% Colors for different matrix types (use lines colormap)
colors = lines(numTypes);

% Plot each matrix type
for type_idx = 1:numTypes
    y_data = Y(type_idx, :);
    
    % Remove NaN values for fitting
    valid_idx = ~isnan(y_data) & isfinite(y_data);
    x_valid = x(valid_idx);
    y_valid = y_data(valid_idx);
    
    if length(x_valid) >= fit_order + 1
        % Fit polynomial
        p = polyfit(x_valid, y_valid, fit_order);
        yfit = polyval(p, x_valid);
        
        % Plot data
        plot(x, y_data, 'o-', 'LineWidth', 2, 'MarkerSize', 6, ...
            'Color', colors(type_idx, :), 'MarkerFaceColor', colors(type_idx, :));
        
        % Plot fit
        plot(x_valid, yfit, '--', 'LineWidth', 1.8, ...
            'Color', colors(type_idx, :));
        
        % Add equation text (only for first few points to avoid clutter)
        if type_idx <= 2 && length(x_valid) > 0
            x_text = x_valid(round(0.1*length(x_valid)));
            y_text = max(y_valid) * (0.95 - 0.1*(type_idx-1));
            
            if fit_order == 2
                eqtxt = sprintf('%s: $y = %.4g x^2 %+ .4g x %+ .4g$', ...
                    labels{type_idx}, p(1), p(2), p(3));
            elseif fit_order == 1
                eqtxt = sprintf('%s: $y = %.4g x %+ .4g$', ...
                    labels{type_idx}, p(1), p(2));
            else
                eqtxt = sprintf('%s: Poly(%d)', labels{type_idx}, fit_order);
            end
            
            text(x_text, y_text, eqtxt, 'FontSize', 10, ...
                'Interpreter', 'latex', 'Color', colors(type_idx, :));
        end
    else
        % Not enough points for fitting, just plot data
        plot(x, y_data, 'o-', 'LineWidth', 2, 'MarkerSize', 6, ...
            'Color', colors(type_idx, :), 'MarkerFaceColor', colors(type_idx, :));
    end
end

grid on; box on;
xlabel('Matrix dimension $n$', 'Interpreter','latex');
ylabel(ylab, 'Interpreter','none');
title(ttl, 'Interpreter','none');

legend(labels, 'Interpreter','none', 'Location','best');

exportgraphics(fig, outpath, 'ContentType','vector');
close(fig);
end

% =========================
% 保存结果到文件
% =========================

save(fullfile(outdir, 'ill_conditioning_results.mat'), ...
    'n_list', 'matrix_types', ...
    'errorE_2norm', 'errorF_2norm', 'errorvalue_2norm', ...
    'runtim', 'itertime', 'condition_numbers');

% 创建结果表格（长格式）
results_table = table();
for type_idx = 1:numTypes
    for n_idx = 1:numN
        row = table(...
            {matrix_types{type_idx}}, ...
            n_list(n_idx), ...
            errorE_2norm(type_idx, n_idx), ...
            errorF_2norm(type_idx, n_idx), ...
            errorvalue_2norm(type_idx, n_idx), ...
            runtim(type_idx, n_idx), ...
            itertime(type_idx, n_idx), ...
            condition_numbers(type_idx, n_idx), ...
            'VariableNames', {...
                'matrix_type', 'n', ...
                'forward_error_2norm', ...
                'orthogonality_error_2norm', ...
                'eigenvalue_error_2norm', ...
                'runtime_seconds', ...
                'iteration_count', ...
                'condition_number' ...
            });
        results_table = [results_table; row];
    end
end

writetable(results_table, fullfile(outdir, 'ill_conditioning_results_table.csv'));

fprintf('结果已保存:\n');
fprintf('  - %s\n', fullfile(outdir, 'ill_conditioning_results.mat'));
fprintf('  - %s\n', fullfile(outdir, 'ill_conditioning_results_table.csv'));


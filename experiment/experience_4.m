clear; clc; close all;

% ---- 全局绘图样式 (Paper-friendly) ----
set(groot, 'defaultAxesFontName', 'Times New Roman');
set(groot, 'defaultTextFontName', 'Times New Roman');
set(groot, 'defaultAxesFontSize', 12);
set(groot, 'defaultTextFontSize', 12);
set(groot, 'defaultLineLineWidth', 1.6);
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');

% ---- 实验参数 ----
n_list = [5, 10, 20, 30, 50, 100];  % 矩阵维度列表
numN = length(n_list);
numTrials = 5;                      % 每个维度重复次数

% 位移策略
shift_strategies = {'double', 'single', 'none'};
strategy_labels = {'Double Shift (Francis)', 'Single Shift (Rayleigh)', 'No Shift'};
numStrategies = length(shift_strategies);

% ---- 预分配结果矩阵 (策略 x 维度 x 试验) ----
iterations = zeros(numStrategies, numN, numTrials);  % 迭代次数
runtimes   = zeros(numStrategies, numN, numTrials);  % 运行时间（秒）
converged  = false(numStrategies, numN, numTrials);  % 是否收敛标志

fprintf('========================================\n');
fprintf('位移策略对比实验 (Multi-trial)\n');
fprintf('========================================\n');
fprintf('测试维度: %s\n', mat2str(n_list));
fprintf('重复次数: %d\n', numTrials);
fprintf('位移策略: %s\n', strjoin(strategy_labels, ', '));
fprintf('========================================\n\n');

% 固定随机种子
rng(42);

h = waitbar(0, 'Running experiments...', 'Name', 'Shift Strategy Comparison');
step = 0;
total_steps = numStrategies * numN * numTrials;

for strategy_idx = 1:numStrategies
    shift_type = shift_strategies{strategy_idx};
    fprintf('\n测试策略: %s\n', strategy_labels{strategy_idx});
    fprintf('----------------------------------------\n');
    
    for n_idx = 1:numN
        n = n_list(n_idx);
        
        for t = 1:numTrials
            % 生成随机测试矩阵 (每个trial不同)
            A = randn(n);
            
            % 执行QR Schur分解
            tic;
            try
                % 假设 QR_nonsymmetric_with_shift 在路径中可用
                [iter_count, ~, ~, ~] = QR_nonsymmetric_with_shift(A, shift_type);
                elapsed_time = toc;
                
                iterations(strategy_idx, n_idx, t) = iter_count;
                runtimes(strategy_idx, n_idx, t)   = elapsed_time;
                converged(strategy_idx, n_idx, t)  = true;
                
            catch ME
                elapsed_time = toc;
                iterations(strategy_idx, n_idx, t) = NaN;
                runtimes(strategy_idx, n_idx, t)   = elapsed_time;
                converged(strategy_idx, n_idx, t)  = false;
                % 仅在第一次失败时打印，避免刷屏
                if t == 1
                    fprintf('  n = %3d: 失败 - %s\n', n, ME.message);
                end
            end
            
            % 进度更新
            step = step + 1;
            waitbar(step/total_steps, h, ...
                sprintf('%s, n=%d (%d/%d)', strategy_labels{strategy_idx}, n, t, numTrials));
        end
        
        % 输出该维度下5次试验的平均情况
        valid_iters = iterations(strategy_idx, n_idx, converged(strategy_idx, n_idx, :));
        avg_iter = mean(valid_iters);
        fprintf('  n = %3d: 平均迭代 = %6.1f\n', n, avg_iter);
    end
end
close(h);
fprintf('\n========================================\n');
fprintf('实验完成！\n\n');

% =========================
% 结果保存
% =========================
outdir = fullfile(pwd, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end

save(fullfile(outdir, 'shift_strategy_results_multitrial.mat'), ...
    'n_list', 'shift_strategies', 'strategy_labels', ...
    'iterations', 'runtimes', 'converged', 'numTrials');

% 创建长格式表格 (Long-format CSV)
results_table = table();
for s_idx = 1:numStrategies
    for n_idx = 1:numN
        for t = 1:numTrials
            row = table(...
                {strategy_labels{s_idx}}, ...
                n_list(n_idx), ...
                t, ...
                iterations(s_idx, n_idx, t), ...
                runtimes(s_idx, n_idx, t), ...
                converged(s_idx, n_idx, t), ...
                'VariableNames', {...
                    'shift_strategy', 'n', 'trial', ...
                    'iteration_count', 'runtime_seconds', 'converged' ...
                });
            results_table = [results_table; row];
        end
    end
end
writetable(results_table, fullfile(outdir, 'shift_strategy_results_multitrial.csv'));

% =========================
% 绘图 (Median + IQR Band)
% =========================

% 定义颜色方案 (蓝色, 橙色, 黄色)
colors = [0 0.4470 0.7410;  % Double
          0.8500 0.3250 0.0980;  % Single
          0.9290 0.6940 0.1250]; % None

% ---- 1) 迭代次数对比图 (Log Scale) ----
plot_comparison_band(n_list, iterations, strategy_labels, colors, ...
    'Total iteration count', ...
    'Iteration Count: Median + IQR Band', ...
    fullfile(outdir, 'shift_strategy_iters_band.pdf'), ...
    'log');

% ---- 2) 运行时间对比图 (Log Scale) ----
plot_comparison_band(n_list, runtimes, strategy_labels, colors, ...
    'Runtime (seconds)', ...
    'Runtime: Median + IQR Band', ...
    fullfile(outdir, 'shift_strategy_time_band.pdf'), ...
    'log');

% ---- 3) 迭代次数对比图 (Linear Scale - 仅展示 Double vs Single 以看清细节) ----
% 如果 No Shift 数值太大，线性图会被压缩，这里我们可以选择只画前两个，或者全部画
plot_comparison_band(n_list, iterations, strategy_labels, colors, ...
    'Total iteration count', ...
    'Iteration Count (Linear Scale)', ...
    fullfile(outdir, 'shift_strategy_iters_linear_band.pdf'), ...
    'linear');

fprintf('所有结果和图表已保存至: %s\n', outdir);


% =========================
% 本地绘图函数
% =========================
function plot_comparison_band(x, data_3d, labels, colors, ylab, ttl, outpath, y_scale)
    % data_3d: (numStrategies x numN x numTrials)
    
    numStrat = size(data_3d, 1);
    
    fig = figure('Color', 'w', 'Position', [100, 100, 750, 550]);
    hold on; grid on; box on;
    
    % 用于图例的句柄
    plts = [];
    
    for s = 1:numStrat
        % 提取当前策略的数据: (numN x numTrials)
        Y_curr = squeeze(data_3d(s, :, :)); 
        
        % 检查是否有有效数据
        if all(all(isnan(Y_curr))), continue; end
        
        % 计算统计量 (沿维度2: trials)
        med = median(Y_curr, 2, 'omitnan')'; % 1 x numN
        q1  = quantile(Y_curr, 0.25, 2)';    % 1 x numN
        q3  = quantile(Y_curr, 0.75, 2)';    % 1 x numN
        
        col = colors(s, :);

        valid_mask = ~isnan(med);
        if ~any(valid_mask), continue; end
        
        xx = x(valid_mask);
        qq1 = q1(valid_mask);
        qq3 = q3(valid_mask);
        mm = med(valid_mask);
        
        fill([xx, fliplr(xx)], [qq1, fliplr(qq3)], col, ...
            'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        
        % 绘制中位数线
        p = plot(xx, mm, 'o-', 'LineWidth', 2, 'Color', col, ...
            'MarkerFaceColor', col, 'MarkerSize', 6);
        plts = [plts, p];
    end
    
    xlabel('Matrix dimension $n$', 'Interpreter', 'latex');
    ylabel(ylab, 'Interpreter', 'latex');
    title(ttl, 'Interpreter', 'latex');
    set(gca, 'YScale', y_scale);
    
    % 添加图例
    if ~isempty(plts)
        legend(plts, labels, 'Location', 'best', 'Interpreter', 'latex');
    end
    
    % 导出
    exportgraphics(fig, outpath, 'ContentType', 'vector');
    close(fig);
end
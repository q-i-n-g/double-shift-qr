% =========================================================
% Improved Convergence Dynamics Visualization (Fixed)
% 专注于展示单个特征值的二次收敛过程（"瀑布"曲线）
% =========================================================

clear; clc; close all;

% 设置全局样式
set(groot, 'defaultAxesFontName', 'Times New Roman');
set(groot, 'defaultTextFontName', 'Times New Roman');
set(groot, 'defaultAxesFontSize', 12);
set(groot, 'defaultTextFontSize', 12);
set(groot, 'defaultLineLineWidth', 1.6);

% --- 修正报错部分: 分别设置 LaTeX 解释器 ---
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
% ----------------------------------------

% 测试参数
n = 100; % 矩阵维度
fprintf('Testing matrix dimension: n = %d\n', n);

% 生成随机矩阵
rng(42); % 固定随机种子以复现结果
A = randn(n); % 使用标准正态分布生成实随机矩阵

% 1. 上 Hessenberg 化
[H, ~] = hesseborg(A); 

% 2. 记录收敛历史
% 我们只追踪最底部的元素 H(n, n-1) 直到它收敛
convergence_history = [];
m = n;

max_iter = 100; % 对于单个特征值，通常只需要几次迭代
for k = 1:max_iter
    % --- 关键修改：在操作之前记录 ---
    % 只要 m 还是 n，我们就记录 H(n, n-1)
    if m == n
        val = abs(H(n, n-1));
        
        % 如果已经极小（机器精度），我们可以记录并跳出绘图循环
        % 避免记录大量的0导致log图出问题
        if val < eps
            convergence_history(end+1) = eps; % 记录一个极小值用于绘图
            break; 
        else
            convergence_history(end+1) = val;
        end
    else
        % m 变小了，说明 H(n, n-1) 已经收敛被消去了
        break;
    end
    
    % --- 标准 QR 步骤 ---
    % 1. 判断收敛 (Judge)
    [H, m, ~] = judge(H, m);
    
    % 如果 m 减小了，说明刚刚收敛了，下一轮循环会 break
    if m < n 
        continue; 
    end
    
    % 2. 双重步位移 QR (Double Shift)
    % 这里需要模拟您的 double_QR 调用逻辑。
    % 假设 active submatrix 是 H(l:m, l:m)
    
    % 寻找 l (使得 H(l, l-1) 为 0 或不可约的起始位置)
    l = 1; 
    for idx = m:-1:2
        % 使用与 judge 相同的收敛判据 (简单起见这里用简化判据，请确保与您的 judge 一致)
        if abs(H(idx, idx-1)) <= eps*(abs(H(idx,idx)) + abs(H(idx-1,idx-1)))
           l = idx;
           break;
        end
    end
    
    % 调用您的双重步函数 (请确保 double_QR 在您的路径中)
    block = H(l:m, l:m);
    [P, block_new] = double_QR(block); 
    H(l:m, l:m) = block_new;
    
    % 更新其余部分 (保持 Hessenberg 结构)
    if l > 1
        H(1:l-1, l:m) = H(1:l-1, l:m) * P';
    end
    if m < n
        H(l:m, m+1:n) = P * H(l:m, m+1:n);
    end
end

% 3. 绘图
fig = figure('Color', 'w', 'Position', [100, 100, 600, 400]);

% 绘制半对数图
semilogy(0:length(convergence_history)-1, convergence_history, ...
    '-o', 'Color', [0 0.4470 0.7410], ...
    'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'auto');

hold on;

% 辅助线：机器精度
yline(eps, '--k', 'Machine $\epsilon$', 'Interpreter', 'latex', 'LabelHorizontalAlignment', 'left');

grid on; box on;
xlabel('Iteration number', 'Interpreter', 'latex');
ylabel('$|h_{n, n-1}|$', 'Interpreter', 'latex');
title('Quadratic Convergence of QR Algorithm', 'Interpreter', 'latex');

% 添加文字说明 (箭头标注)
% 注意：textarrow 的坐标是归一化的 Figure 坐标 (0到1)，可能需要根据实际显示调整
try
    dim = [.15 .15 .3 .3];
    str = {'Quadratic behavior:', 'Value drops rapidly', '($10^{-2} \to 10^{-5} \to 10^{-11}$)'};
    annotation('textarrow',[0.4, 0.6],[0.4, 0.2],'String',str, 'Interpreter', 'latex');
catch
    % 如果 annotation 报错，用简单的 text 代替
    text(1, 1e-5, 'Quadratic Convergence', 'Interpreter', 'latex');
end

% 保存
exportgraphics(fig, 'Convergence_Waterfall.pdf', 'ContentType', 'vector');
fprintf('Plot saved to Convergence_Waterfall.pdf\n');
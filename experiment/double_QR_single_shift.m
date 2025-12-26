%单位移的QR迭代（Rayleigh商位移：使用A(n,n)作为位移，适用于Hessenberg矩阵）
function [Q,A]=double_QR_single_shift(A)
n = length(A);
% 单位移：使用Rayleigh商位移 sigma = A(n,n)
sigma = A(n, n);

% 减去位移：A - sigma*I（保持Hessenberg结构）
A_shifted = A - sigma * eye(n);

% 对A - sigma*I进行QR分解（Hessenberg矩阵）
Q = eye(n);
R = A_shifted;

% 对Hessenberg矩阵进行QR分解（只需要n-1次Householder变换）
for k = 1:n-1
    % 对于Hessenberg矩阵，只需要处理第k列的下两个元素
    x = R(k:k+1, k);
    if abs(x(2)) < eps
        continue; % 如果次对角元已经为0，跳过
    end
    
    % 计算2x2 Householder向量
    [v, b] = house(x);
    
    % 构建2x2 Householder矩阵
    H = eye(2) - b * (v' * v);
    
    % 应用Householder变换到R（右乘H'）
    R(k:k+1, k:n) = H * R(k:k+1, k:n);
    
    % 更新Q（左乘H）
    Q(k:k+1, :) = H * Q(k:k+1, :);
end

% 加回位移：R*Q' + sigma*I（保持Hessenberg结构）
A = R * Q' + sigma * eye(n);
end


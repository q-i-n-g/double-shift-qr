%无位移的QR迭代（标准QR分解，适用于Hessenberg矩阵）
function [Q,A]=double_QR_no_shift(A)
n = length(A);
% 无位移：直接对Hessenberg矩阵A进行QR分解
% A = QR，然后计算 RQ（保持Hessenberg结构）

Q = eye(n);
R = A;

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

% 计算 RQ（保持Hessenberg结构）
A = R * Q';
end


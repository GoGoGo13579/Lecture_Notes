function u_opt = mpc_solve(A, B, Q, R, F, N, x0)
% MPC单步控制器
% 输入参数：
%   A: 状态矩阵 (n x n)
%   B: 输入矩阵 (n x p)
%   Q: 状态权重矩阵 (n x n)
%   R: 输入权重矩阵 (p x p)
%   F: 终端状态权重矩阵 (n x n)
%   N: 预测时域
%   x0: 当前状态 (n x 1)
% 输出：
%   u_opt: 当前时刻的最优控制输入 (p x 1)

    % 获取系统维度
    n = size(A, 1);  % 状态维度
    p = size(B, 2);  % 输入维度
    
    % 检查矩阵维度一致性
    if size(B, 1) ~= n
        error('B矩阵的行数必须与A矩阵相同');
    end
    if size(Q, 1) ~= n || size(Q, 2) ~= n
        error('Q矩阵必须是n x n维');
    end
    if size(R, 1) ~= p || size(R, 2) ~= p
        error('R矩阵必须是p x p维');
    end
    if size(F, 1) ~= n || size(F, 2) ~= n
        error('F矩阵必须是n x n维');
    end
    if length(x0) ~= n
        error('当前状态x0的维度必须为n x 1');
    end
    
    % 预计算M和S矩阵
    M = zeros((N+1)*n, n);
    S = zeros((N+1)*n, N*p);
    
    % 构建M矩阵
    M(1:n, :) = eye(n);
    for i = 1:N
        M(i*n+1:(i+1)*n, :) = A^i;
    end
    
    % 构建S矩阵
    for i = 1:N
        rows = i*n + (1:n);
        S(rows, 1:p) = A^(i-1) * B;
        for j = 1:i-1
            S(rows, j*p+1:(j+1)*p) = A^(i-j-1) * B;
        end
    end
    
    % 构建权重矩阵
    Q_tilde = kron(eye(N), Q);
    Q_tilde = blkdiag(Q_tilde, F);  % 添加终端代价
    R_tilde = kron(eye(N), R);
    
    % 构建Hessian矩阵和梯度矩阵（在预测时域内不变）
    H = 2 * (S' * Q_tilde * S + R_tilde);
    % 构建梯度项
    E = 2 * x0' * M' * Q_tilde * S;
    
    % 求解二次规划问题
    try
        U_opt = quadprog(H, E', [], [], [], [], [], [], []);
        
        if isempty(U_opt)
            error('quadprog返回空解');
        end
        
        % 提取当前时刻的控制输入（MPC的第一控制量）
        u_opt = U_opt(1:p);
        
    catch ME
        warning('MPC优化失败: %s，使用零控制输入', ME.message);
        u_opt = zeros(p, 1);
    end
end
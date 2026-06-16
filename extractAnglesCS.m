function [AoA_est, AoD_est, gains] = extractAnglesCS(H_est, tx_antennas, rx_antennas, grid_size, num_paths)
    % 输入参数:
    %   H_est: 估计的信道矩阵 (rx_antennas × tx_antennas)
    %   tx_antennas: 发射天线数量
    %   rx_antennas: 接收天线数量
    %   grid_size: 角度网格分辨率
    %   num_paths: 预期的路径数量(稀疏度)
    %
    % 输出参数:
    %   AoA_est: 估计的到达角(度)
    %   AoD_est: 估计的出发角(度)
    %   gains: 每条路径的复增益
    
    % 1. 创建角度网格
    angle_grid = linspace(-60, 60, grid_size); % -60°到60°的范围
    
    % 2. 构建发射端和接收端的字典矩阵
    A_T = zeros(tx_antennas, grid_size);
    A_R = zeros(rx_antennas, grid_size);
    
    for i = 1:grid_size
        % 发射端导向矢量
        A_T(:, i) = exp(1j * pi * sind(angle_grid(i)) * (0:tx_antennas-1)');
        
        % 接收端导向矢量
        A_R(:, i) = conj(exp(1j * pi * sind(angle_grid(i)) * (0:rx_antennas-1)'));
    end
    
    % 3. 向量化信道矩阵
    y = H_est(:);
    
    % 4. 构建联合字典矩阵 (Kronecker积)
    Psi = kron((A_T), A_R);
    
    % 5. 使用OMP算法进行稀疏恢复
    [sparse_vec, support] = OMP_2D(y, Psi, num_paths);
    
    % 6. 从稀疏向量中提取角度信息
    AoA_est = zeros(num_paths, 1);
    AoD_est = zeros(num_paths, 1);
    gains = zeros(num_paths, 1);
    
    for i = 1:num_paths
        idx = support(i);
        
        % 计算AoA和AoD的网格索引
        AoD_idx = ceil(idx / grid_size);
        AoA_idx = mod(idx - 1, grid_size) + 1;
        
        AoD_est(i) = angle_grid(AoD_idx);
        AoA_est(i) = angle_grid(AoA_idx);
        gains(i) = sparse_vec(idx);
    end
end

function [x, support] = OMP_2D(y, A, K)
    % 2D正交匹配追踪算法
    % 输入:
    %   y: 观测向量
    %   A: 字典矩阵
    %   K: 稀疏度(路径数量)
    % 输出:
    %   x: 稀疏向量
    %   support: 支持集(非零位置)
    
    [M, N] = size(A);
    x = zeros(N, 1);
    residual = y;
    support = [];
    
    for iter = 1:K
        % 计算相关系数
        correlations = abs(A' * residual);
        
        % 找到最大相关的位置
        [~, idx] = max(correlations);
        support = [support; idx];
        
        % 更新估计
        A_s = A(:, support);
        x_s = pinv(A_s) * y; % 最小二乘解
        
        % 更新残差
        residual = y - A_s * x_s;
    end
    
    x(support) = x_s;
end
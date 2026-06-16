function [AoA_RMSE, AoD_RMSE] = calculateAngleRMSE(true_AoA, true_AoD, AoA_est, AoD_est)
    % 计算多目标角度估计的RMSE
    %
    % 输入参数:
    %   true_AoA: 真实到达角度向量 (1×N)
    %   true_AoD: 真实出发角度向量 (1×N)
    %   AoA_est: 估计到达角度向量 (1×N)
    %   AoD_est: 估计出发角度向量 (1×N)
    %
    % 输出参数:
    %   AoA_RMSE: 到达角度的均方根误差
    %   AoD_RMSE: 出发角度的均方根误差
    
    
    % 获取目标数量
    num_targets = numel(true_AoA);
    
    % 初始化误差向量
    AoA_errors = zeros(1, num_targets);
    AoD_errors = zeros(1, num_targets);
    
    % 角度配对（使用角度相似度）
    for i = 1:num_targets
        % 计算每个真实角度与所有估计角度的相似度
        similarity = abs(cosd(true_AoA(i) - AoA_est) + cosd(true_AoD(i) - AoD_est));
        
        % 找到最匹配的估计角度
        [~, match_idx] = max(similarity);
        
        % 记录误差
        AoA_errors(i) = true_AoA(i) - AoA_est(match_idx);
        AoD_errors(i) = true_AoD(i) - AoD_est(match_idx);
    end
    
    % 计算RMSE
    AoA_RMSE = sqrt(mean(AoA_errors.^2));
    AoD_RMSE = sqrt(mean(AoD_errors.^2));
end
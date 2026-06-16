function [AoA_est,AoD_est,z_EXPP,min_rmse]=Mixed_Integer_Detection_MUSIC(A,B,y,x,lambda,bias,epsilon,L,Mt,Mr,Radar,P_sensig,true_aod,true_aoa,Vec_x)
    N=length(y);
    M=size(B, 2); %输入信号的维度
    Phi=pinv(A'*A);
    S=(eye(N)-A*Phi*A');
    %% EXPP Algorithm
   % [z_ML,Obj_Fun]=ML_QPSK(G,y_tilde);
    z_EXPP_comp=HOTML_iterative_Rand(S,B,lambda,bias,N,M,y,epsilon);%这里使用EXPP做检测
    z_EXPP=z_EXPP_comp(1:M,:)+1i*z_EXPP_comp(M+1:2*M,:);
   % Bit_HOTML=symbol_decode(x_HOTMLcom,modulation_order,theta,'BER');
    %%
    % H_est=zeros(Mr,Mt,L/Mt/2);
    % for i=1:L/Mt/2
    %     A_part=sqrt(P_sensig)*kron(Radar(:,(i-1)*Mt*2+1:i*Mt*2).',eye(Mr));
    %     Phi_part=pinv(A_part'*A_part);
    %     h_est_part=Phi_part*A_part'*(y((i-1)*Mt*Mr*2+1:i*Mt*Mr*2)-B((i-1)*Mt*Mr*2+1:i*Mt*Mr*2,:)*z_EXPP);
    % 
    %     H_est(:,:,i)=reshape(h_est_part,Mr,Mt);
    % end
    h_est=Phi*A'*(y-B*z_EXPP);
    H_est=reshape(h_est,Mr,Mt);
    norm(x-h_est,2)^2/norm(x,2)^2
    P=2;
    wavelength=1;
    d_r=0.5;
    grid_size=180;
    [AoA_est, AoD_est, gains] = extractAnglesCS(H_est, Mt, Mr, grid_size, P);
    [AoA_RMSE, AoD_RMSE] = calculateAngleRMSE(true_aoa, true_aod, AoA_est, AoD_est);
    min_rmse=sqrt(AoA_RMSE^2+AoD_RMSE);
    % [AoA_est, AoD_est, music_spectrum, angle_grid] = SS_MUSIC_2D(H_est, Mr, Mt, P, wavelength, d_r);
    
        % figure;
        % imagesc(angle_grid, angle_grid, 10*log10(abs(music_spectrum)));
        % set(gca,'YDir','normal');
        % xlabel('AoD (degree)');
        % ylabel('AoA (degree)');
        % colorbar;
        % title('2D-MUSIC');
        % hold on;
        % plot(true_aod, true_aoa, 'rx', 'MarkerSize', 10, 'LineWidth', 2);
        % plot(AoD_est, AoA_est, 'bo', 'MarkerSize', 10, 'LineWidth', 1);
        % legend('Real angle', 'Estimated angle');

% %% 计算RMSE（考虑角度匹配问题）
% % 确保估计角度和真实角度数量相同
% num_est = length(AoA_est);
% num_true = length(true_aoa);
% 
% if num_est == num_true
%     % 计算所有可能的配对组合
%     aoa_pairs = perms(1:num_est);
%     aod_pairs = perms(1:num_est);
% 
%     % 初始化最小误差
%     min_rmse = inf;
% 
%     % 遍历所有可能的配对组合
%     for i = 1:size(aoa_pairs,1)
%         for j = 1:size(aod_pairs,1)
%             % 计算当前配对的误差
%             aoa_err = true_aoa - AoA_est(aoa_pairs(i,:));
%             aod_err = true_aod - AoD_est(aod_pairs(j,:));
% 
%             % 计算RMSE
%             current_rmse = sqrt(mean([aoa_err.^2, aod_err.^2]));
% 
%             % 更新最小RMSE
%             if current_rmse < min_rmse
%                 min_rmse = current_rmse;
%                 best_aoa_pair = aoa_pairs(i,:);
%                 best_aod_pair = aod_pairs(j,:);
%             end
%         end
%     end

    

%     z_ML=z_ML.';
%     x_est=Phi*A'*(y-B*z_ML);
end

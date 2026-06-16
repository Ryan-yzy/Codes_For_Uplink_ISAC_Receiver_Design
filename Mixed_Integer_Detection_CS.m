function [AoA_est,AoD_est,z_EXPP,min_rmse]=Mixed_Integer_Detection_CS(A,B,y,x,lambda,bias,epsilon,L,Mt,Mr,Radar,P_sensig,true_aod,true_aoa,Vec_x)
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
    norm(x-h_est,2)^2/norm(x,2)^2;
    P=2;
    grid_size=360;
    [AoA_est, AoD_est, gains] = extractAnglesCS(H_est, Mt, Mr, grid_size, P);
    [AoA_RMSE, AoD_RMSE] = calculateAngleRMSE(true_aoa, true_aod, AoA_est, AoD_est);
    min_rmse=sqrt(AoA_RMSE^2+AoD_RMSE);
    plotSimpleAngleComparison(true_aoa.', true_aod.', AoA_est.', AoD_est.',AoA_RMSE, AoD_RMSE);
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
        

end
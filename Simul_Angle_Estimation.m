%% Algorithm Development
clear all;
close all;
clc
rng(2)
simulationtime=20000;
%load ('./DeepHOTML_ISAC_MIMO_iid_channel/DeepHOTML_last_Nt8_Mr8_Mt4_L18Layer20_100.mat')
Com_err_SDR=0;
Com_err_ZF=0;
Com_err_SIC=0;
Com_err_EXPP=0;
Com_err_EXPP_NN=0;
Estim_err_ProEXPP=0;
Estim_err_ProSDR=0;
Estim_err_Pro2=0;
Estim_err_SIC=0;
Estim_err_SIC2=0;
total_rmse=zeros(simulationtime,1);
Cr1=0;
Cr2=0;
tic
Nt=8; % Uplink Transmitter
Mr=8;   % Receiever
Mt=8; % DFRC Transmitter
L=16;  % Communication Symbol
for simul=1:simulationtime
    %% Communication Part
    %EbN0=[0:5:15];
    %SNR_new=[0:1:5];
    rate=1; %divide the QAM into two PAM, the number of rate per PAM
    Modul=2^(rate); %PAM alphabet size
    
    Gray_Table=Gray_map(rate);  %the table of Gray mapping
    
    Data_Real=floor(rand(Nt,L)*Modul);     %0.....L-1
    Data_Imag=floor(rand(Nt,L)*Modul);     %0.....L-1
    Data=2*Data_Real-Modul+1+1i*(2*Data_Imag-Modul+1);      %-L+1:2:L-1 
    %trace(Data*Data')/L The power of Data equals to 2Mt (2 because of complex;)
    
    H_c=sqrt(1/2)*(randn(Mr,Nt)+1i*randn(Mr,Nt));  %Communication channel matrix, assumed to be fixed
    H_Real=real(H_c);
    H_Imag=imag(H_c);
    H_Com=[H_Real,-H_Imag;H_Imag,H_Real];
    
    N=sqrt(1/2)*(randn(Mr,L)+1i*randn(Mr,L));        %noise matrix
   
    
    %% Radar Part
    % Radar=sqrt(1/2)*(randn(Mt,L)+1j*randn(Mt,L));
    % 生成L×L的DFT矩阵（未归一化）
    F = dftmtx(L);
    % 归一化为酉矩阵（正交且每行范数为1）
    F = F / sqrt(L);
    % 取前Mt行，并调整功率使每个元素功率为1
    Radar = sqrt(L) * F(1:Mt, :);
%     Proj=eye(L)-Radar.'*(conj(Radar)*Radar.')^(-1)*conj(Radar);
%     Proj-pinv(Proj)
    P_Radar=[0:5:15];%Round Trip Pathloss
    Path_num=2;%几条感知路径
    %生成雷达相关的信道
    [H_r,AoD,AoA]=generateRadarChannel(Path_num,Mt,Mr);
    % H_r=sqrt(1/2)*(randn(Mr,Mt)+1j*randn(Mr,Mt));
    H_Real=real(H_r);
    H_Imag=imag(H_r);
    H_Radar=[H_Real,-H_Imag;H_Imag,H_Real];%实数等效矩阵，目前不
    Pc=0;
    Ps=10^(0);
    Pn=10^(-1.5);
    P_comsig=Pc/2;
    P_sensig=Ps/Mt;
    Y=sqrt(P_comsig)*H_c*Data+sqrt(P_sensig)*H_r*Radar+sqrt(Pn)*N;
    

    
    %% Vector Form 
    Vec_y=reshape(Y,[],1);
    Vec_x=reshape(Data,[],1);%通信符号拉成列向量
    Vec_h=reshape(H_r,[],1);%雷达信道~
    A_Radar=sqrt(P_sensig)*kron(Radar.',eye(Mr));%Radar 是随机信号
    A_Com=kron(eye(L),sqrt(P_comsig)*H_c); % H_c是瑞丽信道
    reshape(sqrt(P_sensig)*H_r*Radar,[],1)-A_Radar*Vec_h;
    Vec_y-A_Radar*Vec_h-A_Com*Vec_x; %验证了前面的是正确的 
    %% My algorithm
    % [h_est_1,Data_EXPP_1,Estimation_err_EXPP1]=Mixed_Integer_Detection_SDR2(A_Radar,A_Com,Vec_y,Vec_h,Ps);
    %lambda=0.001;
    lambda=0.001;
    bias=1;
    epsilon1=0.05;
    epsilon2=0.9;
    % [h_est_1,Data_EXPP_1,Estimation_err_EXPP1]=Mixed_Integer_Detection_EXPP_Tradeoff(A_Radar,A_Com,Vec_y,Vec_h,lambda,bias,epsilon1);
    [AoA_est,AoD_est,Data_EXPP_1,min_rmse]=Mixed_Integer_Detection_CS(A_Radar,A_Com,Vec_y,Vec_h,lambda,bias,epsilon1,L,Mt,Mr,Radar,P_sensig,AoD,AoA,Vec_x);    
    Data_EXPP=Data_EXPP_1;
    Estimation_err_EXPP=min_rmse;
    total_rmse(simul)=min_rmse;
    Com_err_EXPP=Com_err_EXPP+nnz(Data_EXPP-Vec_x);
    %Com_err_EXPP_NN=Com_err_EXPP_NN+nnz(Data_EXPP_NN-Vec_x);
    Estim_err_ProEXPP=Estim_err_ProEXPP+Estimation_err_EXPP;
%     Estim_err_ProSDR=Estim_err_ProSDR+Estimation_err_SDR;

    if nnz(Data_EXPP-Vec_x)==0
        Estim_err_Pro2=Estim_err_Pro2+Estimation_err_EXPP;
        Cr1=Cr1+1;
    end
    %% SIC Algorithm
%     Data_SIC=pinv(H_c)*Y;
%     %Data_SIC=SDR_SIC(H_c,Y);
%     Data_SIC_est=QPSK_Decode(Data_SIC);
%     Com_err_SIC=Com_err_SIC+nnz(Data_SIC_est-Data);
%     Estimation_err_SIC=Estimation(Data_SIC_est,A_Radar,A_Com,Vec_h,Vec_y,Ps);
%     Estim_err_SIC=Estim_err_SIC+Estimation_err_SIC;
%     if nnz(Data_SIC_est-Data)==0
%         Estim_err_SIC2=Estim_err_SIC2+Estimation_err_SIC;
%         Cr2=Cr2+1;
%     end
end
time=toc/simulationtime
%BER_ML=Com_err_ML/(simul*L*Nt)
% BER_SDR=Com_err_SDR/(simul*L*Nt)
BER_SIC=Com_err_SIC/(simulationtime*L*Nt)
BER_EXPP=Com_err_EXPP/(simulationtime*L*Nt)
%BER_ZF=Com_err_ZF/(simul*L*Mt)
Estim_err_ProEXPP=Estim_err_ProEXPP/simulationtime
% Estim_err_ProSDR=Estim_err_ProSDR/simul
PER1=Cr1/simulationtime % 1-PER=BLER
PER2=Cr2/simulationtime %
Estim_err_Pro2=Estim_err_Pro2/Cr1
Estim_err_SIC2=Estim_err_SIC2/Cr2 %找不到正确的block

% 计算RMSE统计信息
% 1. 计算平均RMSE
average_rmse = mean(total_rmse);
fprintf('Average RMSE over %d simulations: %.4f degrees\n', simulationtime, average_rmse);

% 2. 计算RMSE小于2°的比例
rmse_less_than_2 = sum(total_rmse < 2) / simulationtime * 100;
fprintf('Percentage of RMSE < 2 degrees: %.2f%%\n', rmse_less_than_2);

% 3. 对RMSE小于5°的结果计算平均值
rmse_less_than_5 = total_rmse(total_rmse < 5);
if ~isempty(rmse_less_than_5)
    average_rmse_less_than_5 = mean(rmse_less_than_5);
    fprintf('Average RMSE for results < 5 degrees: %.4f degrees\n', average_rmse_less_than_5);
else
    fprintf('No results with RMSE < 5 degrees\n');
end

% 4. 可选：计算RMSE的分布统计
fprintf('RMSE Statistics:\n');
fprintf('  Min: %.4f degrees\n', min(total_rmse));
fprintf('  Max: %.4f degrees\n', max(total_rmse));
fprintf('  Median: %.4f degrees\n', median(total_rmse));
fprintf('  Standard Deviation: %.4f degrees\n', std(total_rmse));



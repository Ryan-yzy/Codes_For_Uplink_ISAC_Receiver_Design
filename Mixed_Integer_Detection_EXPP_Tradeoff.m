function [x_est,z_EXPP,Estimation_err]=Mixed_Integer_Detection_EXPP_Tradeoff(A,B,y,x,lambda,bias,epsilon)
    if nargin < 7 || isempty(epsilon)
        epsilon = 0.05;
    end

    N=length(y);
    M=size(B, 2); %输入信号的维度
    Phi=pinv(A'*A);
    S=(eye(N)-A*Phi*A');
    %% EXPP Algorithm
   % [z_ML,Obj_Fun]=ML_QPSK(G,y_tilde);
    z_EXPP_comp=HOTML_iterative_Rand(S,B,lambda,bias,N,M,y,epsilon);%这里使用EXPP做检测
%     z_EXPP_comp=HADMM_iterative_Rand(S,B,bias,N,M,y,epsilon);
    z_EXPP=z_EXPP_comp(1:M,:)+1i*z_EXPP_comp(M+1:2*M,:);
   % Bit_HOTML=symbol_decode(x_HOTMLcom,modulation_order,theta,'BER');
    %%
    x_est=Phi*A'*(y-B*z_EXPP);
%     z_ML=z_ML.';
%     x_est=Phi*A'*(y-B*z_ML);
    Estimation_err=norm(x-x_est,2)^2/norm(x,2)^2;
end

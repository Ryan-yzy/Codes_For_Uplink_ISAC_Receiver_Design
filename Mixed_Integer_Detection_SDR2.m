function [x_est,z_SDR,Estimation_err]=Mixed_Integer_Detection_SDR2(A,B,y,x,Ps,Vec_x)
    N=length(y);
    Phi=pinv(A'*A);
    Gamma=pinv(B'*(eye(N)-A*Phi*A')*B);%q*q
    S=(eye(N)-A*Phi*A');
    G=(S)*B;
    %G=G*10^(-6);
    y_tilde=(S)*y;
   % [z_ML,Obj_Fun]=ML_QPSK(G,y_tilde);
   % SDR_QPSK2
    z_SDR=SDR_QPSK2(G,y_tilde);%这里使用SDR做检测
    %z_est=QPSK_Decode(z_ZF);
    %%
    x_est=Phi*A'*(y-B*z_SDR);
%     z_ML=z_ML.';
%     x_est=Phi*A'*(y-B*z_ML);
    Estimation_err=norm(x-x_est,2)^2/norm(x,2)^2;
end
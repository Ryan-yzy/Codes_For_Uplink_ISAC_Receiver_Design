function [x_est,z_SDR,Estimation_err]=Mixed_Integer_Detection_SDR(A,B,y,x)
    N=length(y);
    Phi=pinv(A'*A);
    Gamma=pinv(B'*(eye(N)-A*Phi*A')*B);%q*q
    S=(eye(N)-A*Phi*A');
    eig(A*Phi*A')
    Eig_S=eig(S);
    Eig_Gamma=eig(Gamma);
    Eig_Phi=eig(Phi);
    z_hat=Gamma*B'*(eye(N)-A*Phi*A')*y;
    G=Gamma^(-0.5);
    G=sqrtm(B'*(eye(N)-A*Phi*A')*B);
    %G=G*10^(-6);
    y_tilde=G*z_hat;
   % [z_ML,Obj_Fun]=ML_QPSK(G,y_tilde);
    z_SDR=SDR_QPSK(G,y_tilde);%这里使用SDR做检测
    %z_est=QPSK_Decode(z_ZF);
    %%
    x_est=Phi*A'*(y-B*z_SDR);
%     z_ML=z_ML.';
%     x_est=Phi*A'*(y-B*z_ML);
    Estimation_err=norm(x-x_est,2)^2;
end
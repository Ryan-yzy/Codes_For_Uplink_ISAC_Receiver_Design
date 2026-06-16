function [x_est,z_EXPP,Estimation_err]=Mixed_Integer_Detection_EXPP2(Radar,A_Radar, A_Com,H_c,Vec_y,Vec_h,lambda,bias,L,Mr,Nt,Mt)
    N=length(Vec_y);
    M=Nt*L;
    Phi_1=pinv(conj(Radar)*Radar.');
    P_pro=eye(L)-Radar.'*Phi_1*conj(Radar);
    G=kron(P_pro,H_c);
    A_Com=kron(eye(L),H_c);
    A_Radar=kron(Radar.',eye(Mr));
    Phi_2=pinv(A_Radar'*A_Radar);
    S=(eye(N)-A_Radar*Phi_2*A_Radar');
    G_2=S*A_Com;
    G-G_2
    Gamma=kron(P_pro,eye(Mr));
    y_tilde=S*Vec_y;
       %% EXPP Algorithm
   % [z_ML,Obj_Fun]=ML_QPSK(G,y_tilde);
    y_s=[real(y_tilde);imag(y_tilde)];
    G_comp = [real(G) -imag(G);
        imag(G) real(G)];
    Gy=G_comp.'*y_s;
    GTG = G_comp'*G_comp;
    L_f = 2* norm(GTG);
    P_per=1;
    x_InHOTML=pinv(G_comp)*y_s;
    x_InHOTML=max(-P_per,min(P_per,x_InHOTML));
    z_EXPP_comp=HOTML(x_InHOTML,GTG,Gy,L_f,P_per,lambda);%这里使用EXPP做检测
    z_EXPP=z_EXPP_comp(1:M,:)+1i*z_EXPP_comp(M+1:2*M,:);
   % Bit_HOTML=symbol_decode(x_HOTMLcom,modulation_order,theta,'BER');
    %%
    x_est=Phi_2*A_Radar'*(Vec_y-A_Com*z_EXPP);
%     z_ML=z_ML.';
%     x_est=Phi*A'*(y-B*z_ML);
    Estimation_err=norm(Vec_h-x_est,2)^2/norm(Vec_h,2)^2;
end
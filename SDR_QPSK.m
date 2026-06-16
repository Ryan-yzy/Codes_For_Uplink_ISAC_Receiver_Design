function z_SDR=SDR_QPSK(G,y_tilde)
    %% 先转化为实数矩阵
    G_Real=real(G);
    G_Imag=imag(G);
    G_Comp=[G_Real,-G_Imag;G_Imag,G_Real];
    % 提取y的实部和虚部
    Re_y = real(y_tilde);
    Im_y = imag(y_tilde);

    % 将Re_y和Im_y进行水平堆叠，并将结果转置以获得
    y_Comp = [Re_y', Im_y']';
    N=length(y_tilde);
    %% 使用SDR算法
      % 计算矩阵 G^H * G
    GTG = G_Comp' * G_Comp;
    % 生成约束矩阵
    A=zeros(2*N+1,2*N+1);
    A(2*N+1,2*N+1)=1;
    % 计算矩阵 -G^H * y
    GTy = -G_Comp' * y_Comp;
    Vari_num=2*N;
    % 构造矩阵 Q
    Q = [GTG, GTy; GTy', 0];
    Q=Q*10^(-2);
    %CVX求解
    %cvx_clear
    cvx_begin 
        variable Z(Vari_num+1,Vari_num+1)  symmetric
        minimize (trace(Q*Z))
        subject to 
                diag(Z)==1;
            %  trace(A*Z)==1; 
               %norm(real(S),2)==norm(imag(S),2);
               Z==semidefinite(Vari_num+1);
    cvx_end 
    %得到松弛后还原的解
%      [v]=GetviaGauss(Z,N,y_Comp,G_Comp);
%      t=v(2*N+1);
%      z_SDP_Comp=v(1:2*N);%s表示复数领域的结果
%      norm(y_Comp- G_Comp*z_SDP_Comp,2)/N
     [z_SDR_Comp,Obj_Fun]=GetviaGauss(Z,N,y_Comp,G_Comp);
     eig(Z)
     %%
     z_SDR=z_SDR_Comp(1:N)+1j*z_SDR_Comp(N+1:2*N);
     z_SDR=z_SDR.';
end

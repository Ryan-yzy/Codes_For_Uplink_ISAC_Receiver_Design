function z_SDR=SDR_QPSK2(G,y_tilde)
    %% 先转化为实数矩阵
    G_Real=real(G);
    G_Imag=imag(G);
    G_Comp=[G_Real,-G_Imag;G_Imag,G_Real];
    % 提取y的实部和虚部
    Re_y = real(y_tilde);
    Im_y = imag(y_tilde);

    % 将Re_y和Im_y进行水平堆叠，并将结果转置以获得
    y_Comp = [Re_y', Im_y']';
    N=size(G,2);
    %% 使用SDR算法
      % 计算矩阵 G^H * G
    GTG = G_Comp' * G_Comp;
    % 计算矩阵 -G^H * y
    GTy = -G_Comp' * y_Comp;
    Vari_num=2*N;
    % 构造矩阵 Q
    Q = [GTG, GTy; GTy', 0];
    %CVX求解
    %cvx_clear
    cvx_begin quiet
        variable Z(Vari_num+1,Vari_num+1)  symmetric
        minimize (trace(Q*Z)+y_Comp.'*y_Comp)
        subject to 
                diag(Z)==1;
               Z==semidefinite(Vari_num+1);
    cvx_end 


    
    %使用高斯随机化得到松弛后还原的解
%      [v]=GetviaGauss(Z,N,y_Comp,G_Comp);
%      t=v(2*N+1);
%      z_SDP_Comp=v(1:2*N);%s表示复数领域的结果
%      norm(y_Comp- G_Comp*z_SDP_Comp,2)/N
     %[z_SDR_Comp,Obj_Fun]=GetviaGauss(Z,N,y_Comp,G_Comp);
     %eig(Z)
     %%
     z_SDR_Comp=GetviaSVD(Z,N);
     z_SDR=z_SDR_Comp(1:N)+1j*z_SDR_Comp(N+1:2*N);
     z_SDR=z_SDR.';
     %%使用秩一分解得到松弛后还原的解
     
end

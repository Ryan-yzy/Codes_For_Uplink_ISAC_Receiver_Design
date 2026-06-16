function x=HOTML_iterative_Rand(S,B,lambda,bias,N,M,y,epsilon)

v=zeros(2*M,1);%输入信号的维度
in_iter=100;
alpha=0.5;
P_per=1;
bias=bias*epsilon;

New_S=(1-bias)*S+bias*eye(N);
G=New_S*B;
y_tilde=New_S*y;
y_s=[real(y_tilde);imag(y_tilde)];
G_comp = [real(G) -imag(G);
            imag(G) real(G)];

x_InHOTML=pinv(G_comp)*y_s;
x_InHOTML=max(-P_per,min(P_per,x_InHOTML));
% x_InHOTML=2*rand(2*M,1)-ones(2*M,1);
x=x_InHOTML;
for i_mu=1:200
    %% 构造信号检测问题
    New_S=(1-bias)*S+bias*eye(N);
    G=New_S*B;
    y_tilde=New_S*y;
    y_s=[real(y_tilde);imag(y_tilde)];
        G_comp = [real(G) -imag(G);
            imag(G) real(G)];
    Gy=G_comp.'*y_s;
    GTG = G_comp'*G_comp;
    L= 2* norm(GTG);
    
%     x_InHOTML=pinv(G_comp)*y_s;
% %     x_InHOTML=G_comp'*(G_comp*G_comp'+0.01*eye(2*M))^(-1)*y_s;
%     x_InHOTML=max(-P_per,min(P_per,x_InHOTML));
%     x=x_InHOTML;
    y_x=x;
    t=1;

    for i=1:in_iter
        grad_f=2*(GTG*y_x-Gy)-2*lambda*v;
    
        x_buff=y_x-(1/L)*grad_f;
        ply_x=min(P_per,max(-P_per,x_buff));
        
        x_pre=x;
        x=ply_x;
        t1=(1+sqrt(1+4*t^2))/2;
        y_x=x+ (t-1)/t1 *(x-x_pre);
        t=t1;
        v=x;
        if norm(x-x_pre,'fro')<1e-4
            break
        end
    end
    lambda_pre= lambda;
    lambda=lambda+alpha/(i_mu)*(2*M -norm(x)^2);
    bias=bias*epsilon;
    if abs(lambda_pre-lambda)<1e-5
        break
    end
end
i_mu

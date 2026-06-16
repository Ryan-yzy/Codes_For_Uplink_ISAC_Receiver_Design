function Estimation_err=Estimation(Data_SIC_est,A_Radar,A_Com,Vec_h, Vec_y,Ps)
    A=A_Radar;
    Phi=pinv(A'*A);
    x=Vec_h;
    y=Vec_y;
    x_est=Phi*A'*(y-A_Com*reshape(Data_SIC_est,[],1));
%     z_ML=z_ML.';
%     x_est=Phi*A'*(y-B*z_ML);
    Estimation_err=norm(x-x_est,2)^2/norm(x,2)^2;
end
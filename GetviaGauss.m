function [z_SDR_Comp,Obj_Fun]=GetviaGauss(Z,N,y_Comp,G_Comp)
    iterationtime=50;
    covarianceMatrix=Z;
    meanVector=zeros(1,2*N);
    randomSamples = mvnrnd(meanVector, covarianceMatrix,  iterationtime);
    Obj_Fun=10000;
    index=0;
    for i=1:iterationtime
        z_Tem=randomSamples(i,:);
        z_Tem=sign(z_Tem);
        z_Tem=z_Tem(1:2*N);
        z_Tem=z_Tem.';
        Obj_Tem=norm(y_Comp- G_Comp*z_Tem,2);
        if Obj_Tem<Obj_Fun
            Obj_Fun=Obj_Tem;
            index=i;
        end
    end
    z_SDR_Comp=sign(randomSamples(index,:));
    z_SDR_Comp=z_SDR_Comp(1:2*N);
end
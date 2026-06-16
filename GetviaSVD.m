function z_SDR_Comp=GetviaSVD(Z,N)
    [V, D] = eig(Z);
    [max_eigenvalue, max_eigenvalue_index] = max(diag(D));
    max_eigenvector = V(:, max_eigenvalue_index);
    z_tem_Comp= sqrt(max_eigenvalue)*max_eigenvector(1:2*N);
    z_SDR_Comp(z_tem_Comp > 0) = 1;
    z_SDR_Comp(z_tem_Comp < 0) = -1;
end
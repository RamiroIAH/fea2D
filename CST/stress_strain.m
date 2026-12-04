function [sigma,epsilon] = stress_strain(D,Barr,Uarr, gdof)
    
    NoE = size(gdof,1);
    DOF = 2;
    
    epsilon = zeros(NoE,DOF+1);
    sigma = zeros(NoE,DOF+1);
    for i = 1:NoE
        B = Barr{:,i};
        dof = gdof(i,:);
        U = Uarr(dof);
        ep = B*U;
        sig = D*ep;

        for j = 1:DOF+1
            epsilon(i,j) = ep(j,:);
            sigma(i,j) = sig(j,:);
        end
    end
    
end
    
function [gdofs] = g_dofs(elements)

    NoE = size(elements,1);
    NpE = 2;
    DOF = 2;
    gdofs = zeros(NoE, DOF*NpE);
    for i = 1:NoE
        element = elements(i,:);
        dof = zeros(1,NpE*DOF);
        for j = 1:size(element,2)
            index = element(:,j);
            dof(1,2*j-1) = 2*index-1;
            dof(1,2*j) = 2*index;
        end
        gdofs(i,:) = dof;
    end
end
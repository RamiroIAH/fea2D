function element_arr = elements(nx, ny)
    % Inputs:
    %   nx - Number of divisions along the x-axis
    %   ny - Number of divisions along the y-axis
    %
    % Output:
    %   element_arr - A matrix where each row contains the indexes
    %   of a triangular element.
    
    Nx = nx+1;
    Ny = ny+1;
    NOE = 2*(nx)*(ny); % Number of elements
    NPE = 3; % Nodes per element
    element_arr = zeros(NOE,NPE);

    idx = 1;
    for j = 1:Ny-1
        for i = 1:Nx-1

            % First Triangle

            n1 = i + Nx*(j-1);
            n3 = n1 + Nx;
            n2 = n3 + 1;
            
            element_arr(idx,:) = [n1,n2,n3];
            idx = idx + 1;

            % Second triangle
    
            n2 = n1+1;
            n3 = n1 + Nx + 1;

            element_arr(idx,:) = [n1,n2,n3];
            idx = idx + 1;
            
        end
    end
end
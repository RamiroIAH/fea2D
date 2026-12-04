function [Uarr,epsilon,sigma] = sol_FEM(l,h,nx,ny,t,E,nu,Fx,Fy)
    
    % Initialize problem parameters.

    A = (l/nx)*(h/ny)/2; % Area of element
    NoN = (nx+1)*(ny+1); % Number of Nodes
    NoE = 2*(nx)*(ny);   % Number of Elements
    DOF = 2;             % Degrees of Freedom of node
    N = NoN*DOF;         % Size of K

    % Initialize global stiffness matrix
    K = zeros(N,N);
    
    % Generate the mesh, get node coordinates and elements.
    [n,e] = tri_mesh_2D(l,h,nx,ny);
    
    % Get global dof for matrix assembly.
    gdof = global_dofs(e);
    
    % Define fixed nodes by defining free nodes.
    free = ones(N,1);
    for i = 1:NoN
        node = n(i,:);
        if node(:,1) ~= 0
            continue
        end
        free(2*i-1,:) = 0;
        free(2*i,:) = 0;
    end
    
    % This array contains logical 1 or 0 if node
    % dof is free.
    free = logical(free);
    
    % Define forces, for now plate is only under expansion
    % On three sides.
    % Left side is fixed.
    load = zeros(N,1);
    for i = 1:NoN
        node = n(i,:); % get node

        if node(:,2) == h && node(:,1) ~= l % top side
            load(2*i,:) = Fy;
        end

        if node(:,2) == 0 && node(:,1) ~= l % bottom side
            load(2*i,:) = -Fy;
        end

        if node(:,1) == l % right side
            load(2*i-1,:) = Fx;
        end

        if node(:,1) == l && node(:,2) == h % top right corner
            load(2*i-1,:) = Fx;
            load(2*i,:) = Fy;
        end

        if node(:,1) == l && node(:,2) == 0 % low right corner
            load(2*i-1,:) = Fx;
            load(2*i,:) = -Fy;
        end
    end
    
    
    Bcell = cell(1,NoE); % Store strain displacement matrices for post processing.

    for elei = 1:NoE
        el = e(elei,:); % Get element (node indices)
        coors = n(el,:); % Get node coordinates
        n1 = coors(1,:); % node 1
        n2 = coors(2,:); % node 2
        n3 = coors(3,:); % node 3
        B = Bmatrix(n1,n2,n3,A);
        D = Dmatrix(E,nu);
        k = kmatrix(t,A,B,D); % element stiffness matrix
        Bcell{:,elei} = B;
        el_gdof = gdof(elei,:); % Get global dof of element.
  
        K(el_gdof,el_gdof) = K(el_gdof,el_gdof) + k; % Assemble global stiffness matrix

    end

    K = K(free,free);
    U = K\load(free);
    
    % Convert displacement vector to consider all nodes.
    Uarr = zeros(NoN,1);

    count_free=0; % Sen count to look for free nodes.
    for i = 1:N
        isfree = free(i);
        if isfree
            count_free = count_free + 1;
            free_node = U(count_free,:);
            Uarr(i,:) = free_node;
        end 
    end

    [sigma,epsilon] = stress_strain(D,Bcell,Uarr,gdof);
    
    post_process_sol(sigma,Uarr,n,e)

end


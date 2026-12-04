function node_arr = nodes(l, h, nx, ny)
    % Inputs:
    %   l  - Length of the rectangle
    %   h  - Height of the rectangle
    %   nx - Number of divisions along the x-axis
    %   ny - Number of divisions along the y-axis
    %
    % Output:
    %   node_arr - A matrix where each row is a node [x, y]
    
    PD = 2; % Problem dimension
    NON = (nx+1)*(ny+1); % Num of nodes
    x_step = l / nx;
    y_step = h / ny;

    node_arr = zeros(NON,PD);
    idx = 1;
    for j = 0:ny
        for i = 0:nx
            node_arr(idx,:) = [x_step * i y_step * j];
            idx = idx + 1;
        end
    end
end
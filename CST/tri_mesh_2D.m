function [NDS,ELS] = tri_mesh_2D(l, h, nx, ny)
    % Produce a 2D mesh with triangular elements
    % Inputs:
    %   l  - Length of the rectangle
    %   h  - Height of the rectangle
    %   nx - Number of divisions along the x-axis
    %   ny - Number of divisions along the y-axis
    %
    % Output:
    %   node_arr, element_arr - nodes and elements arrays

    NDS = nodes(l,h,nx,ny);
    ELS = elements(nx,ny);
    
end
% ############ MATRIX METHODS PROJECT ##############
% Ramiro I. Alcoverde
% 12-14-24
% Aerospace Structures
% Dr. Jack Chessa

%########### Problem 1 #############%

function [U, sigma, epsilon] = SOL_P1()
    

    %##### PRE-PROCESS #####%
    
    E1 = 10E6; % Aluminum Young's Modulus
    E2 = 29E6; % Steel Young's Modulus
    
    A1 = 1.75; % Area Element 2 Hollow Cylinder
    A2 = pi * (5/16)^2; % Area Element 1 Steel Rod

    Aarr = [A1;A2];
    
    L1 = 4*12; % Length element 1; inches
    L2 = 7*12; % Length element 2, inches
    
    load = [0;0;15000]; % Load on third node
    free = logical([1;0;1]); % First and third nodes are free to move

    NoN = 3; % Num of nodes
    NoE = 2; % Num of elements
    DoF = 1; % Y Direction displacement only

    %###### PROCESS ######%

    N = NoN*DoF; % Size of K
    K = zeros(N,N); % Global Stiffness Matrix
    U = zeros(NoN,1); % Displacement
    
    nodes = [0, 7, 4];  % (B, C, A)

    elements = [1,2;1,3]; % (BA, BC)
    
    % Stiffness Matrices for 1D Bar elements

    C1 = E1*A1/L1 * [1, -1; -1, 1];
    C2 = E2*A2/L2 * [1, -1; -1, 1];

    B1 = 1/L1 * [-1, 1];
    B2 = 1/L2 * [-1, 1];
    
    Ccell = {C1, C2};
    Bcell = {B1, B2}; % Store Strain Array

    for i = 1:NoE
        gdof = elements(i,:);
        K(gdof,gdof) = K(gdof,gdof) + Ccell{i};
    end
    
    Kfree = K(free,free);
    U(free) = U(free) + Kfree\load(free);

    %##### POST_PROCESS #####%

    disp("#### Problem 1 ####")

    sigma = zeros(NoE,1); 
    epsilon = zeros(NoE,1); 
    Earr = [E1,E2];

    for i = 1:NoE
        gdof = elements(i,:);
        epsilon(i,:) = Bcell{i} * U(gdof);
        sigma(i,:) = Earr(:,i) * epsilon(i,:);
    end
    
    % Element1
    r1 = sqrt(A1/pi); % Radius of rod
    x1 = [0, L1, L1, 0]/12; % To feet
    y1 = [0-r1, 0-r1, r1, r1]; % Width of Bar
    disp1 = U(elements(1,:));
    sigma1 = sigma(1);
    vertexDat1 = [disp1(1) disp1(2) disp1(2) disp1(1)];
    
    % Element2
    r2 = sqrt(A2/pi); % Radius of cylinder
    x2 = [0, L2, L2, 0]/12; % To feet
    y2 = [0-r2, 0-r2, r2, r2];
    disp2 = U(elements(2,:));
    sigma2 = sigma(2);
    vertexDat2 = [disp2(1) disp2(2) disp2(2) disp2(1)];

    % dots

    xdots = [0 4 7];
    ydots = [0 0 0];

    % Displacement

    figure
    hold on
    patch(x1,y1,vertexDat1,'FaceColor','interp')
    patch(x2,y2,vertexDat2,'FaceColor','interp', 'FaceAlpha', 1)
    plot(xdots,ydots,"k.","MarkerSize", 15)
    colorbar
    title("Displacement (in)")
    xlabel("Y (ft)")
    ylabel("X (ft)")
    axis equal
    hold off

    % Stress

    figure
    hold on
    patch(x1,y1,sigma1,'FaceColor','flat')
    patch(x2,y2,sigma2,'FaceColor','flat', 'FaceAlpha', 1)
    plot(xdots,ydots,"k.","MarkerSize", 15)
    colorbar
    title("Normal Stress (psi)")
    xlabel("Y (ft)")
    ylabel("X (ft)")
    axis equal
    hold off

    % Tables
    
    NodeNumber = (1:size(nodes,2))';
    Y  = nodes';
    X = zeros(size(nodes))';
    Uy_in = U;
    Ux_in = zeros(size(Uy_in));

    TN = table(NodeNumber, X, Y, Ux_in, Uy_in); % Node Table
    disp(TN)

    ElementNum = [1,2]';
    NodeIndex = elements;
    Stress_psi = sigma;
    Strain = epsilon;
    Sec_Area_in2 = Aarr;

    % Get element force

    ElementForce_lbf = zeros(NoE,1);

    for i = 1:NoE

        Ai = Aarr(i,:);
        sigi = sigma(i,:);

        ElementForce_lbf(i,:) = Ai*sigi;
    end

    TE = table(ElementNum,NodeIndex,Sec_Area_in2,Stress_psi,Strain,ElementForce_lbf); % Element Table
    disp(TE)

    % Max Tensile and Compressive stresses

    maxstress = max(sigma);
    
    maxindex = find(sigma == maxstress);

    if maxstress == 0 % Handle if not found

        maxstress = "None";
        maxindex = "None";
    end
    

    disp(['Maximum Tensile Stress: ', num2str(maxstress), ...
        ' at Elements: ', num2str(maxindex')]);

    minstress = min(sigma);

    minindex = find(sigma == minstress);

    if minstress == 0 % Handle if not found

        minstress = "None";
        minindex = "None";
    end

    disp(['Maximum Compressive Stress: ', num2str(minstress), ...
        ' at Elements: ', num2str(minindex')]);

    %##### END #####%

end
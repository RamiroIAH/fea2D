% ############ MATRIX METHODS PROJECT ##############
% Ramiro I. Alcoverde
% 12-14-24
% Aerospace Structures
% Dr. Jack Chessa

%########### Problem 2 #############%

function [U, sigma, epsilon] = SOL_P2()

    %##### PRE-PROCESS #####%
    
    E = 68947.5728; % Aluminum Young's Modulus MPa based on 10E6 psi
    A = 1000; % Cross Sec. Area of Elements
    DoF = 2; % X and Y Direction displacement only

    % Node Coordinates to mm
    % A B C D E F G
    % Origin at A

    nodes = [
        0,0
        1,0
        2,0
        3,0
        0,1
        1,1
        2,1
        ] * 1000;

    % Horizontals, Verticals, Diagonals
    elements = [
        1,2
        2,3
        3,4
        5,6
        6,7
        1,5
        2,6
        3,7
        1,6
        3,6
        4,7
    ];

    % Nodes' DoFs allowed to displace
    free = [
        0
        0
        1
        1
        1
        0
        1
        1
        1
        1
        1
        1
        1
        1
    ];

    free = logical(free);
    
    % Load on 4th(y) and 5th(x) nodes
    load = [
        0
        0
        0
        0
        0
        0
        0
        -20000
        10000
        0
        0
        0
        0
        0
    ];

    %##### PROCESS #####%

    NoN = size(nodes,1); % Num of nodes
    NoE = size(elements,1); % Number of Elements
    U = zeros(NoN*DoF,1); % Disp Vec
    N = NoN*DoF; % Size of K
    K = zeros(N,N);
    
    gdof = g_dofs(elements); % Returns global indexes for K assembly
    Bcell = cell(NoE,1); % To store strain matrices

    for i = 1:NoE

        element = elements(i,:);
        gindex = gdof(i,:);
        n1 = nodes(element(:,1),:);
        n2 = nodes(element(:,2),:);
        x1 = n1(:,1);
        y1 = n1(:,2);
        x2 = n2(:,1);
        y2 = n2(:,2);
        
        B = strain_mat(x1,y1,x2,y2);
        C = stiffness_truss(x1,y1,x2,y2,E,A);
        
        Bcell{i,:} = B;
        
        K(gindex,gindex) = K(gindex,gindex) + C;

    end

    Kfree = K(free,free);
    Udof = Kfree\load(free);
    U(free) = U(free) + Udof;
    
    % ##### POST-PROCESS #####%
    
    disp("#### Problem 2 ####")

    sigma = zeros(NoE,1);
    epsilon = zeros(NoE,1);

    for i = 1:NoE

        gindex = gdof(i,:);
        B = Bcell{i,:};
        epsilon(i,:) = B*U(gindex);
        sigma(i,:) = E*epsilon(i,:);
    end

    % Pointer to nodes index
    triangles = [
        1 5 6
        1 2 6
        2 3 6
        3 7 6
        3 4 7
    ];

    % Pointer to element index
    memberData = [
        6 4 9
        1 7 9
        2 10 7
        8 5 10
        3 4 8
    ];
    
    % Number of triangles
    NumTri = size(triangles,1);
    
    % Stress %

    figure
    hold on

    for i = 1:NumTri
        face = [1,2,3];
        verts = nodes(triangles(i,:),:)/1000; % To meters
        dat = sigma(memberData(i,:));
        patch('Faces',face,'Vertices',verts,'FaceVertexCData',dat,...
        'EdgeColor','flat','FaceColor','none','LineWidth',2);
        plot(verts(:,1),verts(:,2),"k.","MarkerSize", 15)
    end

    title("Normal Stress (MPa)")
    xlabel("X (m)")
    ylabel("Y (m)")
    colorbar
    axis equal
    hold off

    Ux = U([1 3 5 7 9 11 13],:);
    Uy = U([2 4 6 8 10 12 14],:);

    % Displacement X %

    figure
    hold on

    for i = 1:NumTri
        face = [1,2,3];
        verts = nodes(triangles(i,:),:)/1000; % To meters
        dat = Ux(triangles(i,:),:);

        patch('Faces',face,'Vertices',verts,'FaceVertexCData',dat,...
        'EdgeColor','interp','FaceColor','none','LineWidth',2);
        plot(verts(:,1),verts(:,2),"k.","MarkerSize", 15)
    end

    title("Displacement X (mm)")
    xlabel("X (m)")
    ylabel("Y (m)")
    colorbar
    axis equal
    hold off
    
    % Displacement Y %

    figure
    hold on

    for i = 1:NumTri
        face = [1,2,3];
        verts = nodes(triangles(i,:),:)/1000; % To meters
        dat = Uy(triangles(i,:),:)*1E6;

        patch('Faces',face,'Vertices',verts,'FaceVertexCData',dat,...
        'EdgeColor','interp','FaceColor','none','LineWidth',2);
        plot(verts(:,1),verts(:,2),"k.","MarkerSize", 15)
    end

    title("Displacement Y (mm)")
    xlabel("X (m)")
    ylabel("Y (m)")
    colorbar
    axis equal
    hold off

    % Tables
    
    NodeNumber = (1:size(nodes,1))';
    Ux_mm = U(1:2:end,:);
    Uy_mm = U(2:2:end,:);
    X = nodes(:,1);
    Y = nodes(:,2);

    TN = table(NodeNumber,X,Y,Ux_mm,Uy_mm); % Node Table
    disp(TN)

    ElementNum = (1:size(elements,1))';
    NodeIndex = elements;
    Stress_MPa = sigma;
    Strain = epsilon;
    Sec_Area_mm2 = ones(size(elements,1),1) * A;

    % Get element force

    ElementForce_N = sigma*A;

    TE = table(ElementNum,NodeIndex,Sec_Area_mm2,Stress_MPa,Strain,ElementForce_N); % Element Table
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


    % ##### END ##### %

end



% ############ MATRIX METHODS PROJECT ##############
% Ramiro I. Alcoverde
% 12-14-24
% Aerospace Structures
% Dr. Jack Chessa

%########### Problem 3 #############%

function [U, sigma, epsilon] = SOL_P3()

    %##### PRE-PROCESS #####%
    
    E = 199947.96112; % Steel Young's Modulus MPa Based on 29E6 psi

    % Cross Sec. Area of Elements mm2

    A1 = 2000;
    A2 = 1000;

    DoF = 2; % X and Y Direction displacement only
    
    slope = 10; % Slope of tower's side

    % Node coordinates

    side1xcoors = linspace(0,1,4);
    side1ycoors = slope*side1xcoors;

    side2xcoors = linspace(4,5,4);
    side2ycoors = -slope*side2xcoors + 50;

    middlexcoors = ones(3,1)*2.5;
    middleycoors = side1ycoors(2:end)'-10/6;
    
    % Nodes resemble a bridge support
    nodes = [side1xcoors',side1ycoors'
             side2xcoors',side2ycoors'
             middlexcoors,middleycoors
    ]*1000; % To mm
    
    elements = [
        1 2
        2 3
        3 4
        4 5
        5 6
        6 7
        7 8
        1 9
        8 9
        9 2
        9 7
        2 10
        7 10
        10 3
        10 6
        3 11
        6 11
        11 4
        11 5
        ];

    
    thick = ones(7,1)*A1;
    thin = ones(19-7,1)*A2;

    % Assigns each element an Area, the outermost
    % Elements are thicker
    % Only elements

    Aarr = [thick;
            thin];

    NoN = size(nodes,1); % Num of nodes
    NoE = size(elements,1); % Number of Elements

    load = zeros(NoN*DoF,1);

    % Load in y in 4th node
    % Load in y in 5th node

    load(4*2,:) = -1000*9.81; % 1 metric ton
    load(5*2,:) = -1000*9.81; % 1 metric ton

    free = ones(NoN*DoF,1);
    free([1,2],:) = 0; % First node is fixed
    free(8*2,:) = 0; % Eight node is fixed in y

    free = logical(free);
    
    % ##### PROCESS ##### %
    
    
    U = zeros(NoN*DoF,1); % Disp Vec
    N = NoN*DoF; % Size of K
    K = zeros(N,N);
    
    gdof = g_dofs(elements); % Returns global indexes for K assembly
    Bcell = cell(NoE,1); % To store strain matrices

    for i = 1:NoE

        element = elements(i,:);
        gindex = gdof(i,:); % get global indices
        n1 = nodes(element(:,1),:); % get first node
        n2 = nodes(element(:,2),:); % second node
        x1 = n1(:,1);
        y1 = n1(:,2);
        x2 = n2(:,1);
        y2 = n2(:,2);
        A = Aarr(i,:);
        B = strain_mat(x1,y1,x2,y2);
        C = stiffness_truss(x1,y1,x2,y2,E,A);
        
        Bcell{i,:} = B;
        K(gindex,gindex) = K(gindex,gindex) + C;

    end

    Kfree = K(free,free);
    Udof = Kfree\load(free);
    U(free) = U(free) + Udof;

    % ##### POST-PROCESS #####%
    
    disp("#### Problem 3 ####")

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
        1 9 2
        2 10 3
        3 11 4
        4 11 5
        5 11 6
        6 10 7
        7 9 8
        ];

    % Pointer to element index
    memberData = [
        8 10 1
        12 14 2
        16 18 3
        18 19 4
        19 17 5
        15 13 6
        11 9 7
        ];

    % Stress %

    % Number of triangles
    NumTri = size(triangles,1);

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
    
    % Displacements %

    Ux = U(1:2:end,:);
    Uy = U(2:2:end,:);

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
        dat = Uy(triangles(i,:),:);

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
    
    % Tables %

    NodeNumber = (1:size(nodes,1))';
    Ux_mm = Ux;
    Uy_mm = Uy;
    X = nodes(:,1);
    Y = nodes(:,2);

    TN = table(NodeNumber,X,Y,Ux_mm,Uy_mm); % Node Table
    disp(TN)

    ElementNum = (1:size(elements,1))';
    NodeIndex = elements;
    Stress_MPa = sigma;
    Strain = epsilon;
    Sec_Area_mm2 = Aarr;

    % Get element force

    ElementForce_lbf = zeros(NoE,1);

    for i = 1:NoE

        Ai = Aarr(i,:);
        sigi = sigma(i,:);

        ElementForce_N(i,:) = Ai*sigi;
    end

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
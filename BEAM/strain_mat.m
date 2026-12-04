function b = strain_mat(x1,y1,x2,y2)

    L = distance(x1,y1,x2,y2); % Length of Element
    c = (x2 - x1)/L; % cos
    s = (y2 - y1)/L; % sin

    b = 1/L*[-c, -s, c, s];

end
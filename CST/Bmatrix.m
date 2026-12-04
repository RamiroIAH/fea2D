function B = Bmatrix(n1,n2,n3,A)

    x1 = n1(:,1);
    y1 = n1(:,2);
    x2 = n2(:,1);
    y2 = n2(:,2);
    x3 = n3(:,1);
    y3 = n3(:,2);

    b1 = y2 - y3;
    b2 = y3 - y1;
    b3 = y1 - y2;
    g1 = x3 - x2;
    g2 = x1 - x3;
    g3 = x2 - x1;

    B = [
        b1 0 b2 0 b3 0;
        0 g1 0 g2 0 g3;
        g1 b1 g2 b2 g3 b3
        ]/2*A;
    
end
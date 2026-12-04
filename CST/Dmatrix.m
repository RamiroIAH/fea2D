function D = Dmatrix(E,nu)
    
    coeff = E/(1-nu^2);

    mat = [
        1 nu 0;
        nu 1 0;
        0 0 (1-nu)/2
    ];
    
    D = coeff*mat;
end
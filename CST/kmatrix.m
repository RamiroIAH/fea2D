function k = kmatrix(t,A,B,D)
    k = t*A*transpose(B)*D*B;
end
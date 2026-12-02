function B = barrier(x,A,b)
    g = A*x-b
    B = -sum(1./g);
end
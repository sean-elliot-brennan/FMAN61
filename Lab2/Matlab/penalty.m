function P = penalty(x,A,b)
    g = A*x -b;
    P= sum(max(0,g)).^2;
end
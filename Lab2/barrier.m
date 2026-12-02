function B = barrier(x,A,b)
    g = A*x - b;
    if any(g >= 0)
        B = Inf;
    else
        B = -sum(1 ./ g);
    end
end
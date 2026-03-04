% A function to calculate l!!
function y = double_factorial(l)
if (l == 0) || (l == 1)
    y = 1 ;
else
    if mod(l, 2) == 0
        y = prod(2:2:l) ;
    else
        y = prod(1:2:l) ;
    end
end
end
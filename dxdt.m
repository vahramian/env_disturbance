function x_new = dxdt(t,x,r,k,a)
    x_new = r.*x.*(k-x+a*x);    
end



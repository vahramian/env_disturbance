%{
This function calculates the composition of a stable community after Under variable disturbance regimen.
Simualting LV dynamics through one round of growth-dilution of a stable
community speciefied by [r k a].
20250113
%}

%%
%{
arguments: c and T are the dilution factor and dilution interval resp.
            r, k, and a are the characteristics of the species. r is the growth
            rate, k is the carrying capacity and a is the interaction matrix.
            x0 is composition right after the last dilution

output: x = the composition after #Ngen generations. the composition is read AFTER a last dilution round 
%}
function x = dynamics_CV_ode23 (c, T, cstd, r, k, a, x0)
    Ngen = 100;
    
    x = x0;
    gen = 0; % counter of the generation
    while gen<Ngen
        x_old = x .* (x>1e-4); % 1e-4 is the detenction power. any population below this is not detectable and assumed to be zero.
        %options = odeset('Jacobian',Fjac(x, r, k, a));
        [t,x] = ode23(@(t,x) dxdt(t,x,r,k,a), [0 T], x_old);% options);
        x = x(end,:)';
        gen = gen + log(sum(x)/sum(x_old))/log(2); % A little calculation would show why increase in the # of generations is formulated in this way
        next_factor = c + cstd*rand;
        x = 1/next_factor*x;
%        x = 1/c*x; % Dilution step
    end        
    x = x.* (x>1e-4);
end

function dfdx = Fjac(x, r, k, a)
    dfdx = r.*(k-2*x+a*x);
end
        
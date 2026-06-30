%{
This function calculates the composition of a stable community after #Ngen
number of generations has passed. Under irregular dilution interval T
Simualting LV dynamics through one round of growth-dilution of a stable
community speciefied by [r k a].
29012024
%}

%%
%{
arguments: c and T are the dilution factor and dilution interval resp.
            r, k, and a are the characteristics of the species. r is the growth
            rate, k is the carrying capacity and a is the interaction matrix.
            x0 is composition right after the last dilution

output: x = the composition after #Ngen generations. the composition is read AFTER a last dilution round 
%}
function x = dynamics_TNE_ode23 (c, T,tstd, r, k, a, x0) % For T Non-Equal
    Ngen = 100;
    
    x = x0;
    gen = 0; % counter of the generation
    TNE = T + tstd*2*(rand(size(x0))-.5);
    next_interval = TNE;
    while gen<Ngen
        x_old = x .* (x>1e-4); % 1e-4 is the detenction power. any population below this is not detectable and assumed to be zero.
        %options = odeset('Jacobian',Fjac(x, r, k, a));
        minT = min(next_interval);
        [t,x] = ode23(@(t,x) dxdt(t,x,r,k,a), [0 minT], x_old);% options);
        x = x(end,:)';
        gen = gen + log(sum(x)/sum(x_old))/log(2); % A little calculation would show why increase in the # of generations is formulated in this way
        x = x+(next_interval==minT).*(x/c-1); % Dilution step
        next_interval = next_interval+(next_interval==minT).*TNE-minT; % In this line the Species that was diluted will have a reset T, others will have their T subtracted by minT
    end        
    x = x.* (x>1e-4);
end

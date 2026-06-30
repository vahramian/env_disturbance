%{
This function calculates the composition of a stable community at #Npoints
equaly distanced points through its one round of growth and dilution
%}

%%
%{
arguments: c and T are the dilution factor and dilution interval resp.
            r and a are the characteristics of the species. r is the growth
            rates and a is the interaction matrix. Notice as there is no
            carrying capacity parameter as this simulation is using the
            equations in the normalized population model
            x0 is composition right after the last dilution

output: records = the composition at #Npoints equally distanced points through one round of growth and dilution. 
%}
function records = dynamics_stable (Npoints, c, T, r, k, a, x0)
    % Simualting LV dynamics through one round of growth-dilution of a
    % stable comunity specified by [r k a]
    N = size(a,1); % # of species
    records = zeros(N,Npoints);
    [~, xnew] = ode23(@(t,x) dxdt(t,x,r,k,a), [0 T/(Npoints+1)], x0);
    records(:,1) = xnew(end,:)';
    for count = 2:Npoints
        [~, xnew] = ode23(@(t,x) dxdt(t,x,r,k,a), [0 T/(Npoints+1)], records(:,count-1));
        records(:,count) = xnew(end,:)';
    end
end
        
%{
Simulation code for the manuscript on environmental disturbance study.

Sensitivity test for the richness level!

%}
global Ngen;
Ngen = 100;

rnd_seed = 20251120;
rng(rnd_seed);
MAXspecies = 10; % 10 different richness levels
Ncases = 500; %50 samples for each richness level
Npoints_in_growth_phase = 6;
epsilon = 1;
Nstd = 5; % # of different irregularity levels and unevenness levels tested here.
devline = [linspace(10,10*Nstd, Nstd)]; % devline == deviation line, on the irregularity level and non-evenness level

%% Nasal microbiota parameter set.
int_minimum = -2;
int_interval = 2.4; 
growth_half_interval = .1;
capacity_half_interval = .4;
r0 = .3;
k0 = .5;

%% 
Cline = logspace(.01,2,100);
Tline = .1:.2:24;
NC = size(Cline,2);
NT = size(Tline,2);

%data recording variables
abundance_in_isolation = zeros(Ncases, MAXspecies, NT, NC);
composition = zeros(Ncases, MAXspecies, NT, NC);
composition_cvariable = zeros(Ncases, Nstd, MAXspecies, NT, NC);
composition_tvariable = zeros(Ncases, Nstd, MAXspecies, NT, NC);
composition_cnonequal = zeros(Ncases, Nstd, MAXspecies, NT, NC);
composition_tnonequal = zeros(Ncases, Nstd, MAXspecies, NT, NC);
composition_growthphase = zeros(Ncases, Npoints_in_growth_phase, MAXspecies, NT, NC);

parameters = zeros(Ncases, MAXspecies^2+2*MAXspecies);

%% Setting up the communities
for icases = 1:Ncases
    r = r0+growth_half_interval*(rand(MAXspecies,1)-0.5);
    k = k0+capacity_half_interval*(rand(MAXspecies,1) - 0.5);
    interaction_matrix = int_minimum + int_interval*(rand(MAXspecies,MAXspecies));
    interaction_matrix = interaction_matrix - diag(diag(interaction_matrix)); % to remove the diagonal entries
    interaction_matrix = epsilon * interaction_matrix;
    parameters(icases, :) = [r' k' reshape(interaction_matrix, 1 , [])];
end

%%
tic
for icases = 1:Ncases
    richness = floor(MAXspecies*(icases-1)/Ncases)+1; %icases-1 is becuase in cases where icase==50*k want to have richness==k.
    r = parameters(icases, 1:richness)'; % we don't need the full species roster
    k = parameters(icases, MAXspecies+1:MAXspecies+richness)';
    interaction_matrix = reshape(parameters(icases,2*MAXspecies+1:2*MAXspecies+richness^2), richness, []);
    for cc = 1:size(Cline,2)
        c = Cline(cc);
        minT = log(c)/(r0*k0); % 1/c>exp(-r0*k0*T)
        for tt = 1:size(Tline,2)
            T = Tline(tt);
            if T<minT
                continue;
            end
            for spec = 1:richness
                abundance_in_isolation(icases, spec, tt, cc) = dynamics_ode23 (c, T, r(spec), k(spec), -1, 1e-2); % species i grown in isolation
            end
            x0 = ones(richness, 1)*1e-2;
            % R1&2: Composition under regular & even recurrent disturbance.
            composition (icases, 1:richness, tt, cc) = dynamics_ode23 (c, T, r, k, interaction_matrix, x0);        
            for istd = 1:Nstd
                % R3: Simulation for the non-even cases
                composition_cvariable (icases, istd, 1:richness, tt, cc) = dynamics_CV_ode23(Cline(cc), Tline(tt), Cline(cc)*devline(istd)/100, r, k, interaction_matrix, x0);
                composition_tvariable (icases, istd, 1:richness, tt, cc) = dynamics_TV_ode23(Cline(cc), Tline(tt),Tline(tt)*devline(istd)/100, r, k, interaction_matrix, x0);
                % R4: Simulation for the non-even cases
                composition_cnonequal (icases, istd, 1:richness, tt, cc) = dynamics_CNE_ode23(Cline(cc), Tline(tt), Cline(cc)*devline(istd)/100, r, k, interaction_matrix, x0);
                composition_tnonequal (icases, istd, 1:richness, tt, cc) = dynamics_TNE_ode23(Cline(cc), Tline(tt),Tline(tt)*devline(istd)/100, r, k, interaction_matrix, x0);
            end
            % R5: Through the growth phase 
            initial_composition = composition (icases, 1:richness, tt, cc); % starting one extra round of growth to record the composition at Npoints through the growth phase
            points = dynamics_stable(Npoints_in_growth_phase, Cline(cc), Tline(tt), r, k, interaction_matrix, initial_composition);
            composition_growthphase(icases,:,1:richness, tt, cc) = points';
        end
    end
    toc
    icases
    tic
end

%% Save Dataset
save("Rich_Dataset_"+string(rnd_seed) + "_"+string(first_case) + "_"+ string(last_case)+".mat")



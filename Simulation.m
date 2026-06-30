% Simulation code for the manuscript on environmental disturbance study.
global Ngen;
Ngen = 200;

BATCH_split = 20; % 10 different richness levels
BATCH_cases = 50;
Ncases = BATCH_cases*BATCH_split;
batch_number = 1;


rnd_seed = 20251205;
rng(rnd_seed);
Nspecies = 3;
Npoints_in_growth_phase = 10;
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
abundance_in_isolation = zeros(BATCH_cases, Nspecies, NT, NC);
composition = zeros(BATCH_cases, Nspecies, NT, NC);
composition_cvariable = zeros(BATCH_cases, Nstd, Nspecies, NT, NC);
composition_tvariable = zeros(BATCH_cases, Nstd, Nspecies, NT, NC);
composition_cnonequal = zeros(BATCH_cases, Nstd, Nspecies, NT, NC);
%composition_tnonequal = zeros(BATCH_cases, Nstd, Nspecies, NT, NC);
composition_growthphase = zeros(BATCH_cases, Npoints_in_growth_phase, Nspecies, NT, NC);

parameters = zeros(Ncases, Nspecies^2+2*Nspecies);

%% Setting up the communities
for icases = 1:Ncases
    r = r0+growth_half_interval*(rand(Nspecies,1)-0.5);
    k = k0+capacity_half_interval*(rand(Nspecies,1) - 0.5);
    interaction_matrix = int_minimum + int_interval*(rand(Nspecies,Nspecies));
    interaction_matrix = interaction_matrix - diag(diag(interaction_matrix)); % to remove the diagonal entries
    interaction_matrix = epsilon * interaction_matrix;
    parameters(icases, :) = [r' k' reshape(interaction_matrix, 1 , [])];
end

%%
tic
for icases = 1:BATCH_cases
    r = parameters(BATCH_cases*(batch_number-1)+icases, 1:Nspecies)'; 
    k = parameters(BATCH_cases*(batch_number-1)+icases, Nspecies+1:2*Nspecies)';
    interaction_matrix = reshape(parameters(BATCH_cases*(batch_number-1)+icases,2*Nspecies+1:end), Nspecies, []);
%    r = parameters(icases, 1:Nspecies)';
%    k = parameters(icases, Nspecies+1:2*Nspecies)';
%    interaction_matrix = reshape(parameters(icases,2*Nspecies+1:end), Nspecies, []);
    for cc = 1:size(Cline,2)
        c = Cline(cc);
        for tt = 1:size(Tline,2)
            T = Tline(tt);
            for spec = 1:Nspecies
                abundance_in_isolation(icases, spec, tt, cc) = dynamics_ode23 (c, T, r(spec), k(spec), 0, 1e-2); % species i grown in isolation, notice interaction entry should be equal to 0
            end
            x0 = ones(Nspecies, 1)*1e-2;
            % R1&2: Composition under regular & even recurrent disturbance.
            composition (icases, :, tt, cc) = dynamics_ode23 (c, T, r, k, interaction_matrix, x0);        
            for istd = 1:Nstd
                % R3: Simulation for the non-even cases
                composition_cvariable (icases, istd, :, tt, cc) = dynamics_CV_ode23(Cline(cc), Tline(tt), Cline(cc)*devline(istd)/100, r, k, interaction_matrix, x0);
                composition_tvariable (icases, istd, :, tt, cc) = dynamics_TV_ode23(Cline(cc), Tline(tt),Tline(tt)*devline(istd)/100, r, k, interaction_matrix, x0);
                % R4: Simulation for the non-even cases
                composition_cnonequal (icases, istd, :, tt, cc) = dynamics_CNE_ode23(Cline(cc), Tline(tt), Cline(cc)*devline(istd)/100, r, k, interaction_matrix, x0);
                %composition_tnonequal (icases, istd, :, tt, cc) = dynamics_TNE_ode23(Cline(cc), Tline(tt),Tline(tt)*devline(istd)/100, r, k, interaction_matrix, x0);
            end
            % R5: Through the growth phase 
            initial_composition = composition (icases, :, tt, cc); % starting one extra round of growth to record the composition at Npoints through the growth phase
            points = dynamics_stable(Npoints_in_growth_phase, Cline(cc), Tline(tt), r, k, interaction_matrix, initial_composition);
            composition_growthphase(icases,:,:, tt, cc) = points';
        end
    end
    toc
    icases
    tic
end
%% Richness_test
save("Dataset_"+string(rnd_seed) + "_"+string(batch_number)+".mat")


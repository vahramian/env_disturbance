%% This is a code as part of the environmental disturbance project 
%{
This is a script for result 5 of the manuscript studying the impact of
environmental disturbances on 
Aiden Vahramian, March 2025

Note:
1. 
%}
%% INITIALIZATION
% LOAD DATASETS
%clear
%load("Andromeda/Old_dataset_20251120");

% Setting up the interpretor
set(0,'defaultTextInterpreter','latex');
set(groot, 'defaultAxesTickLabelInterpreter','latex'); 
set(groot, 'defaultLegendInterpreter','latex');

% Setting up the colormap
my_color_map = [
    0.5156    0.5117    0.7812   % C1 (original)
    0.3932    0.3971    0.6640
    0.2708    0.2826    0.5469
    0.1484    0.1680    0.4297   % C2 (original)
    0.3737    0.3229    0.5755
    0.5989    0.4779    0.7214
    0.8242    0.6328    0.8672   % C3 (original)
    0.5449    0.6153    0.7910
    0.2656    0.5977    0.7148   % C4 (original)
    0.3477    0.7520    0.7753
    0.4297    0.9062    0.8359   % C5 (original)
];

%%
%composition_growthphase = zeros(Ncases, Npoints_in_growth_phase, Nspecies, NT, NC);
distance_new = zeros(Ncases, Npoints_in_growth_phase, NT, NC);
tic
for i = 1:Ncases
    species_parameters = reshape(parameters(i, :), [], 1);
    for cc = 1:size(Cline,2)
        for tt = 1:size(Tline,2)
            initial_composition = reshape(composition(i, :, tt, cc), [], 1);
            if sum(initial_composition>0)<2
                distance_new (i, :, tt, cc) = NaN;
                continue;
            end
            %points = dynamics_stable(Npoints_in_growth_phase, Cline(cc), Tline(tt), species_parameters(1:Nspecies), species_parameters(Nspecies + 1:2*Nspecies), reshape(species_parameters(2*Nspecies+1:end), Nspecies, []), initial_composition);
            points = squeeze(composition_growthphase(i,:,:, tt, cc))';
            points = points./sum(points);
            for j = 1:Npoints_in_growth_phase
                initial_composition=initial_composition./sum(initial_composition);
                dist = abs(initial_composition-points(:,j))./(initial_composition+points(:,j)); % Bray Curtis Distance
                distance_new (i, j, tt, cc) = mean(dist(~isnan(dist)));
                if distance_new(i,j,tt,cc)>.8
                    i
                    tt
                    cc
                end
            end
        end
    end
    if mod(i,10)==0
        toc
        i
        tic
    end
end

%%
angle = zeros(size(Tline,2), size(Cline,2));
for i =1:NT
    for j = 1:NC
        angle(i,j) = 90-atan(Tline(i)/(log(Cline(j))))*180/pi;
    end
end

% Calculating transition lines and angles
survival_line = zeros(size(composition)); % to initialize with zero entries
survival_line(:,:,1:end-1,:) = survival_line(:,:,1:end-1,:) + diff(composition>0, 1, 3); % diff in t direction
survival_line(:,:,:,1:end-1) = survival_line(:,:,:,1:end-1) + diff(composition>0, 1, 4); % diff  in c direction
survival_line = survival_line>0;%the two lines defined above overlap a lot
cd_interaction = (composition-abundance_in_isolation)./abundance_in_isolation; % cd_int = context dependent interaction
cdizero = abs(cd_interaction)<1e-1; % The cases where CDI is close to zero.
transition_area = survival_line + cdizero;
transition_area(transition_area==0) = NaN;
% multiply by the angles for each (C,T) to get the angles of the trasition
% area. Points outside transition area have value == NaN;

transition_angles = transition_area.*permute(repmat(angle, [1, 1, Ncases, Nspecies]), [3, 4, 1, 2]);
community_transition_angles = squeeze(max(transition_angles, [], 2, "omitnan"));%if transition angle is >0 for one species, it'll be set so for the whole community
gphase_variation = squeeze(max(distance_new, [], 1, "omitnan"));
%%
distance_to_transition = zeros(size(community_transition_angles));
for icase = 1:Ncases
    for it = 1:NT
        for ic = 1:NC
            distance_to_transition(icase, it, ic) = min(abs(angle(it,ic)-community_transition_angles(icase,:,:)), [], 'all', "omitnan");
        end
    end
    if mod(icase,10)==0
        toc
        icase
        tic
    end
end
%%
figure(5)
hold off;
Nbins =2*floor((10*max(distance_new, [], 'all'))+1);
Binlimits = [0 floor((10*max(distance_new, [], 'all'))+1)/10];

histogram(distance_new(~isnan(distance_new)), 20, "FaceColor", my_color_map(4,:) ,'EdgeColor','none', "BinLimits", Binlimits, "Normalization","probability");
qntl_line = sum(distance_new<.1, 'all')./sum(~isnan(distance_new), 'all');
xline (quantile(reshape(distance_new, 1, []), qntl_line), '-.', string(round(qntl_line,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
xlim([0 .4])
ylim([0 1]);
set(gca, 'FontSize', 20);
hold on;
xlabel("BC Dissimilarity")
ylabel("Prevalence")


%% Figure 51 SUPPLEMENTARY distance to transition area
figure(51)

angular_range = max(90-atan(1./(r.*k))*180/pi, [], 'all');
outliers = squeeze(sum(distance_new>.1, 2));
outliers_distance = reshape(distance_to_transition(outliers>0)./angular_range, 1, []);

Nbins =10;
histogram(outliers_distance, Nbins, "FaceColor", my_color_map(4,:), "FaceAlpha", .6, 'EdgeColor','none', "Normalization","probability");

qntl = .95;
xline(quantile(outliers_distance, qntl), '-.', string(round(qntl,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
ylim([0 1]);
set(gca, "FontSize", 20);

xlabel("Normalized Angular Distance", "Interpreter", 'latex', "FontSize", 30);
ylabel("Prevalence", "Interpreter", 'latex', "FontSize", 30);



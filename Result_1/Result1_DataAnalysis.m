%% This is a code as part of the environmental disturbance project 
%{
This is a script for result 1 of the manuscript studying the impact of
environmental disturbances on 
Aiden Vahramian, March 2025

Note:
1. You will need matlab 2024b and onwards to make the violin plots.
%}


%% INITIALIZATION
% LOAD DATASETS
clear
load("Andromeda/Final_dataset_20251120");
clearvars composition_tvariable composition_tnonequal composition_cvariable composition_cnonequal;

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
dt = Tline(2)-Tline(1);
cd_interaction = (composition-abundance_in_isolation)./abundance_in_isolation;
Variation_T = diff(cd_interaction, 1, 3)./dt; % 3 is derivative in the T direction, 4 is in the C direction.
Tline_resized = permute(repmat(Tline(1:end-1), [Ncases, 1, Nspecies, NC]), [1, 3, 2, 4]); % Resizing Tline to the same size as Variation_T
Variation_T = abs(Variation_T.*Tline_resized./cd_interaction(:,:,1:NT-1,:)); % Normalization to get to sensitiviy
Variation_T = reshape(Variation_T, 1, []); % We need an flat array for input to the violin plot

dlogc = log(Cline(2))-log(Cline(1));
%dc = permute(repmat(diff(Cline,1), [Nsubjects, 1, Nspecies, NT]), [1, 3, 4, 2]);
Variation_C = diff(cd_interaction, 1, 4)./dlogc; % 3 is derivative in the T direction, 4 is in the C direction.
Cline_resized = permute(repmat(log(Cline(1:end-1)), [Ncases, 1, Nspecies, NT]), [1, 3, 4, 2]); % Resizing Cline to the same size as Variation_C
Variation_C = abs(Variation_C.*Cline_resized./cd_interaction(:,:,:,1:NC-1));
Variation_C = reshape(Variation_C, 1, []);% We need an flat array for input to the violin plot

%%
figure(1);
qntl = .95;
qntl2 = .9;
Nbins = 100;
t = tiledlayout(1,2);
nexttile;
histogram(Variation_T(Variation_T<quantile(Variation_T, qntl)), Nbins, "Normalization", "probability", "Orientation","vertical", "FaceColor", my_color_map(7,:), 'EdgeColor','none');
ylim([0 1]);
xlim ([0 10]);
qntl_line = sum(Variation_T<1)./sum(~isnan(Variation_T));
xline (quantile(reshape(Variation_T, 1, []), qntl_line), '-.', string(round(qntl_line,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
%xline (quantile(reshape(Variation_T, 1, []), qntl2), '-.', string(round(qntl2,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
set(gca, "FontSize", 20);
box off;
title("Sensitivity to Variation in T", "VerticalAlignment","top");

nexttile;
histogram(Variation_C(Variation_C<quantile(Variation_C, qntl)), 5*Nbins, "Normalization", "probability", "Orientation", "vertical", "FaceColor", my_color_map(11,:), 'EdgeColor','none');
ylim([0 1]);
xlim ([0 10]);
qntl_line = sum(Variation_C<1)./sum(~isnan(Variation_C));
xline (quantile(reshape(Variation_C, 1, []), qntl_line), '-.', string(round(qntl_line,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
%xline (quantile(reshape(Variation_C, 1, []), qntl2), '-.', string(round(qntl2,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
set(gca, "FontSize", 20);
box off;
title("Sensitivity to Variation in C", "VerticalAlignment","top");

xlabel(t, "Sensitivity", "Interpreter", 'latex', "FontSize", 30);
ylabel(t, "Prevalence", "Interpreter", 'latex', "FontSize", 30);

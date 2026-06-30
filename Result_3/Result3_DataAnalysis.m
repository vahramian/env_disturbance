%{
Matlab code for analyzing result 3 of the manuscript.
%}
%% INITIALIZATION
% LOAD DATASETS
clear
load("Andromeda/Final_dataset_20251120");
clearvars composition_tnonequal composition_cnonequal;
load ("Irregular_distances.mat")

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
%% 250112 Calculating newtdist for those communities with identical ending species.

Tdist_IRvR = NaN(Ncases, Nstd, NT, NC); % Writing a new version of tdistance
Cdist_IRvR = NaN(Ncases, Nstd, NT, NC); % Writing a new version of tdistance
for i = 1:Ncases
    tic
    for istd = 1:Nstd
        for tt = 1:NT
            for cc = 1:NC
                reg_compos = reshape(composition(i, :, tt, cc), 1, []);
                if sum(reg_compos)
                    reg_compos = reg_compos./sum(reg_compos);
                end

                T_irreg_compos = reshape(composition_tvariable(i, istd, :, tt, cc), 1, []);
                if sum(T_irreg_compos)
                    T_irreg_compos = T_irreg_compos./sum(T_irreg_compos);
                end
                if (all((reg_compos>0)==(T_irreg_compos>0))) % if any of the species has different existence status in the two situations this clause will be zero
                    dist = abs(reg_compos-T_irreg_compos)./(reg_compos+T_irreg_compos); % Bray Curtis Distance
                    Tdist_IRvR(i, istd, tt, cc) = mean(dist(~isnan(dist)));
                end
                % Composition under C irregular disturbance
                C_irreg_compos = reshape(composition_cvariable(i, istd, :, tt, cc), 1, []);
                if sum(C_irreg_compos)
                    C_irreg_compos = C_irreg_compos./sum(C_irreg_compos);
                end
                if (all((reg_compos>0)==(C_irreg_compos>0))) % if any of the species has different existence status in the two situations this clause will be zero
                    dist = abs(reg_compos-C_irreg_compos)./(reg_compos+C_irreg_compos); % Bray Curtis Distance
                    Cdist_IRvR(i, istd, tt, cc) = mean(dist(~isnan(dist)));
                end
            end
        end
    end
    toc
    i
    tic
end

%% Calculating the angle values of the transition regions.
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

%% Calculating the transition distances.
qntl = .9;
Toutlier_cutoff = quantile(Tdist_IRvR(:), qntl);
Toutliers = Tdist_IRvR> Toutlier_cutoff;
Ttransition_distances = [];
Coutlier_cutoff = quantile(Cdist_IRvR(:), qntl);
Coutliers = Cdist_IRvR> Coutlier_cutoff;
Ctransition_distances = [];
for icase = 1:Ncases
    if all(composition(icase,:,:,:)==0, 'all')
        continue;
    end
    r = parameters(icase, 1:Nspecies);
    k = parameters(icase, Nspecies+1:2*Nspecies);
    angular_range = max(90-atan(1./(r.*k))*180/pi, [], 'all');

    for istd = 1:Nstd
        Ttemp = angle(Toutliers(icase, istd, :, :));
        Ctemp = angle(Coutliers(icase, istd, :, :));
        for i = 1:size(Ttemp,1)
            Ttemp(i) = min(abs(Ttemp(i)-transition_angles(icase,:,:,:)), [], 'all');
        end
        for i = 1:size(Ctemp,1)
            Ctemp(i) = min(abs(Ctemp(i)-transition_angles(icase,:,:,:)), [], 'all');
        end
        Ttransition_distances = [Ttransition_distances; Ttemp./angular_range];
        Ctransition_distances = [Ctransition_distances; Ctemp./angular_range];
    end
    icase
end

%% Figure 3
figure (3)
t=tiledlayout(1,2, 'TileSpacing','compact');

nexttile;
Nbins =2*floor((10*max(Tdist_IRvR, [], 'all'))+1);%multiplied by 2 to have more bins
Binlimits = .5*[0 Nbins/10]; % multiplied by .5 to cancel the *2 on the Nbins
h=histogram(Tdist_IRvR(~isnan(Tdist_IRvR)), Nbins, "FaceColor", my_color_map(7,:), 'EdgeColor','none', "BinLimits", Binlimits, "Normalization","probability");
xlim([0 1]);
%xticks(h.BinEdges);
qntl_line = sum(Tdist_IRvR<.1, 'all')./sum(~isnan(Tdist_IRvR), 'all');
xline (quantile(reshape(Tdist_IRvR, 1, []), qntl_line), '-.', string(round(qntl_line,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
%xline (max(Tdist_IRvR, [], 'all'), '-.', 'Maximum Value', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize", 20);
set(gca, "FontSize", 20);
title("Irregular T, Regular C", "VerticalAlignment","top", "FontSize", 25);
box off;

nexttile;
Nbins =2*floor((10*max(Cdist_IRvR, [], 'all'))+1);%multiplied by 2 to have more bins
Binlimits = .5*[0 Nbins/10];% multiplied by .5 to cancel the *2 on the Nbins
h=histogram(Cdist_IRvR(~isnan(Cdist_IRvR)), Nbins, "FaceColor", my_color_map(11,:), 'EdgeColor','none', "BinLimits", Binlimits, "Normalization","probability");
xlim([0 1]);
%xticks(h.BinEdges);
qntl_line = sum(Cdist_IRvR<.1, 'all')./sum(~isnan(Cdist_IRvR), 'all');
xline (quantile(reshape(Cdist_IRvR, 1, []), qntl_line), '-.', string(round(qntl_line,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
%xline (max(Cdist_IRvR, [], 'all'), '-.', 'Maximum Value', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize", 20);
set(gca, "FontSize", 20);
title("Regular T, Irregular C", "VerticalAlignment","top", "FontSize", 25);
box off;

xlabel(t, "BC Dissimilarity", "Interpreter", 'latex', "FontSize", 30);
ylabel(t, "Prevalence", "Interpreter", 'latex', "FontSize", 30);


%% THE SUPPLEMENTARY FIGURE 31
figure (31)

txt_legend = ["10\%", "20\%", "30\%", "40\%", "50\%"];
t=tiledlayout(1,2, 'TileSpacing','compact');
nexttile;
Nbins =2*floor((10*max(Tdist_IRvR, [], 'all'))+1);%multiplied by 2 to have more bins
Binlimits = .5*[0 Nbins/10];% multiplied by .5 to cancel the *2 on the Nbins
javad = zeros(Nstd, Nbins);
data = reshape(permute(Tdist_IRvR, [2, 1, 3, 4]), Nstd, []);
for i = 1:Nstd
    javad (i,:) = histcounts(data(i,:), Nbins, "BinLimits",Binlimits);
end

b = bar(javad'./sum(javad'), "FaceAlpha", .6, 'EdgeColor','none', 'XData', linspace(Binlimits(1), Binlimits(2), Nbins));
for i = 1:Nstd
    b(i).FaceColor = my_color_map(1+2*i,:);
end

ylim([0 1]);
xlim ([-0.03 .5]);
%xticks(linspace(Binlimits(1), Binlimits(2), Nbins)-.03);
%xticklabels(linspace(Binlimits(1), Binlimits(2), Nbins));
legend(txt_legend);
box off;
set(gca, "FontSize", 20);

nexttile;
Nbins =2*floor((10*max(Cdist_IRvR, [], 'all'))+1);%multiplied by 2 to have more bins
Binlimits = .5*[0 Nbins/10];% multiplied by .5 to cancel the *2 on the Nbins
javad = zeros(Nstd, Nbins);
data = reshape(permute(Cdist_IRvR, [2, 1, 3, 4]), Nstd, []);
for i = 1:Nstd
    javad (i,:) = histcounts(data(i,:), Nbins, "BinLimits",Binlimits);
end

b = bar(javad'./sum(javad'), "FaceAlpha", .6, 'EdgeColor','none', 'XData', linspace(Binlimits(1), Binlimits(2), Nbins));
for i = 1:Nstd
    b(i).FaceColor = my_color_map(1+2*i,:);
end

ylim([0 1]);
xlim ([-0.03 .5]);
legend(txt_legend);
box off;
set(gca, "FontSize", 20);

xlabel(t, "BC Distance", "Interpreter", 'latex', "FontSize", 30);
ylabel(t, "Prevalence", "Interpreter", 'latex', "FontSize", 30);



%% Figure 32 SUPPLEMENTARY
figure(32)
qntl_C=.877;
qntl_T=0.956;

Nbins =10;
t=tiledlayout(1,2, 'TileSpacing','compact');
nexttile;

histogram(Ttransition_distances(Ttransition_distances>quantile(Ttransition_distances,qntl_T)), Nbins, "FaceColor", my_color_map(7,:), "FaceAlpha", .6, 'EdgeColor','none', "Normalization","probability");
ylim([0 1]);
set(gca, "FontSize", 20);
title("Irregular T, Regular C", "VerticalAlignment","top", "FontSize", 25);
box off;

nexttile;
histogram(Ctransition_distances(Ctransition_distances>quantile(Ctransition_distances,qntl_C)), Nbins, "FaceColor", my_color_map(11,:), "FaceAlpha", .6, 'EdgeColor','none', "Normalization","probability");
ylim([0 1]);
set(gca, "FontSize", 20);
title("Regular T, Irregular C", "VerticalAlignment","top", "FontSize", 25);
box off;

xlabel(t, "Normalized Angular Distance", "Interpreter", 'latex', "FontSize", 30);
ylabel(t, "Prevalence", "Interpreter", 'latex', "FontSize", 30);

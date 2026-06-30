%{
Data analysis for Result 4.
Non equal disturbance question

%}
%% Interpretor
set(0,'defaultTextInterpreter','latex');
set(groot, 'defaultAxesTickLabelInterpreter','latex'); 
set(groot, 'defaultLegendInterpreter','latex');

%% Load datasets
% LOAD DATASETS
load("Final_dataset.mat");
clearvars composition_tvariable composition_cvariable;
load("Noneven_distances.mat");
%% 250112 Calculating newtdist for those communities with identical ending species.

%Tdist_NEvE = NaN(Ncases, Nstd, NT, NC); % Writing a new version of tdistance
Cdist_NEvE = NaN(Ncases, Nstd, NT, NC); % Writing a new version of tdistance
for i = 1:Ncases
    tic
    for istd = 1:Nstd
        for tt = 1:NT
            for cc = 1:NC
                reg_compos = reshape(composition(i, :, tt, cc), 1, []);
                if sum(reg_compos)
                    reg_compos = reg_compos./sum(reg_compos);
                end
                % Composition under C Uneven disturbance
                C_noneven_compos = reshape(composition_cnonequal(i, istd, :, tt, cc), 1, []);
                if sum(C_noneven_compos)
                    C_noneven_compos = C_noneven_compos./sum(C_noneven_compos);
                end
                if (all((reg_compos>0)==(C_noneven_compos>0))) % if any of the species has different existence status in the two situations this clause will be zero
                    dist = abs(reg_compos-C_noneven_compos)./(reg_compos+C_noneven_compos); % Bray Curtis Distance
                    Cdist_NEvE(i, istd, tt, cc) = mean(dist(~isnan(dist)));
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
Coutlier_cutoff = quantile(Cdist_NEvE(:), qntl);
Coutliers = Cdist_NEvE> Coutlier_cutoff;
Ctransition_distances = [];
for icase = 1:Ncases
    r = parameters(icase, 1:Nspecies);
    k = parameters(icase, Nspecies+1:2*Nspecies);
    angular_range = max(90-atan(1./(r.*k))*180/pi, [], 'all');
    for istd = 1:Nstd
        Ctemp = angle(Coutliers(icase, istd, :, :));
        for i = 1:size(Ctemp,1)
            Ctemp(i) = min(abs(Ctemp(i)-transition_angles(icase,:,:,:)), [], 'all');
        end
        Ctransition_distances = [Ctransition_distances; Ctemp./angular_range];
    end
    icase
end

%% Figure 4
figure (4)
hold on;
Nbins =2*floor((10*max(Cdist_NEvE, [], 'all'))+1);
Binlimits = [0 floor((10*max(Cdist_NEvE, [], 'all'))+1)/10];

h=histogram(Cdist_NEvE(~isnan(Cdist_NEvE)), Nbins, "FaceColor", my_color_map(11,:), "FaceAlpha", .6, 'EdgeColor','none', "BinLimits", Binlimits, "Normalization","probability");
qntl_line = sum(Cdist_NEvE<.1, 'all')./sum(~isnan(Cdist_NEvE), 'all');
xline (quantile(reshape(Cdist_NEvE, 1, []), qntl_line), '-.', string(round(qntl_line,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
%yticks(h.BinEdges);
set(gca, "FontSize", 20);

title("Even T, Non-even C", "VerticalAlignment","top");
xlabel("BC Dissimilarity", "Interpreter", 'latex', "FontSize", 30);
ylabel("Prevalence", "Interpreter", 'latex', "FontSize", 30);
box off;
axis tight square;
ylim([0 1]);

%% THE SUPPLEMENTARY FIGURE 41
figure (41)

Nbins =floor((10*max(Cdist_NEvE, [], 'all'))+1);
Binlimits = [0 floor((10*max(Cdist_NEvE, [], 'all'))+1)/10];
txt_legend = ["10\%", "20\%", "30\%", "40\%", "50\%"];% based on Nstd and standard variations applied to the Noneven case

javad = zeros(Nstd, Nbins);
data = reshape(permute(Cdist_NEvE, [2, 1, 3, 4]), Nstd, []);
for i = 1:Nstd
    javad (i,:) = histcounts(data(i,:), Nbins, "BinLimits",Binlimits);
end
b = bar(javad'./sum(javad'), "FaceAlpha", .6, 'EdgeColor','none', 'XData', linspace(Binlimits(1), Binlimits(2), Nbins));
for i = 1:Nstd
    b(i).FaceColor = my_color_map(1+2*i,:);
end
ylim([0 1]);
xlim([-.03 .5])
%xticks(linspace(Binlimits(1), Binlimits(2), Nbins)-.055);
%xticklabels(linspace(Binlimits(1), Binlimits(2), Nbins+1));
legend(txt_legend);
set(gca, "FontSize", 20);
axis tight equal;
box off;

xlabel("BC Distance", "Interpreter", 'latex', "FontSize", 30);
ylabel("Prevalence", "Interpreter", 'latex', "FontSize", 30);



%% Figure 42 SUPPLEMENTARY
figure(42)
qntl_C=.839;
Nbins =10;
histogram(Ctransition_distances(Ctransition_distances>quantile(Ctransition_distances,qntl_C)), Nbins, "FaceColor", my_color_map(11,:), "FaceAlpha", .6, 'EdgeColor','none', "Normalization","probability");
ylim([0 1]);
set(gca, "FontSize", 20);

xlabel("Normalized Angular Distance", "Interpreter", 'latex', "FontSize", 30);
ylabel("Prevalence", "Interpreter", 'latex', "FontSize", 30);

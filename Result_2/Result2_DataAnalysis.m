%{
Matlab code to test the 2nd hypothesis in the manuscript.
Hypothesis: Interaction is sensitive to disturbance when it is close to
continuous disturbance. only at the extremes of high frequency.

%}

%% INITIALIZATION
% LOAD DATASETS
clear
load("Andromeda/Final_dataset_20251205.mat");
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
%% Converting (T,LogC) coordinate to the polar one, angle represents 90-arctg(T/logC)

angle = zeros(size(Tline,2), size(Cline,2));
for i =1:NT
    for j = 1:NC
        angle(i,j) = 90-atan(Tline(i)/(log(Cline(j))))*180/pi;
    end
end


%% Hypothesis: Outliers are spread close to transition lines
CDI0_LEVEL = 1e-2;
cd_interaction = (composition-abundance_in_isolation)./abundance_in_isolation;

dt = Tline(2)-Tline(1);
Variation_T = diff(cd_interaction, 1, 3)./dt; % 3 is derivative in the T direction, 4 is in the C direction.
Tline_resized = permute(repmat(Tline(1:end-1), [Ncases, 1, Nspecies, NC]), [1, 3, 2, 4]); % Resizing Tline to the same size as Variation_T
Variation_T = abs(Variation_T.*Tline_resized./cd_interaction(:,:,1:NT-1,:)); % Normalization to get to sensitiviy

dlogc = log(Cline(2))-log(Cline(1));
Variation_C = diff(cd_interaction, 1, 4)./dlogc; % 3 is derivative in the T direction, 4 is in the C direction.
Cline_resized = permute(repmat(log(Cline(1:end-1)), [Ncases, 1, Nspecies, NT]), [1, 3, 4, 2]); % Resizing Cline to the same size as Variation_C
Variation_C = abs(Variation_C.*Cline_resized./cd_interaction(:,:,:,1:NC-1));

% Calculating transition lines and angles
cdi_zero = abs(cd_interaction)<CDI0_LEVEL; % The cases where CDI is close to zero.

transition_lines_T = (diff(composition>0, 1, 3)~=0) + cdi_zero(:,:,1:end-1,:); % survival_lines ~=0 only when a species comes in or goes out of the community.
transition_lines_T = transition_lines_T>0 ;
transition_angles_T = transition_lines_T.*permute(repmat(angle(1:end-1,:), [1, 1, Ncases, Nspecies]), [3, 4, 1, 2]);

transition_lines_C = (diff(composition>0, 1, 4)~=0) + cdi_zero(:,:,:,1:end-1); % survival_lines ~=0 only when a species comes in or goes out of the community.
transition_lines_C = transition_lines_C>0; 
transition_angles_C = transition_lines_C.*permute(repmat(angle(:,1:end-1), [1, 1, Ncases, Nspecies]), [3, 4, 1, 2]);


%% calculating outlier distance to transition lines in angles
outliers_T = Variation_T >1;
outliers_C = Variation_C >1;
outliers_T_angle = outliers_T.*permute(repmat(angle(1:end-1,:), [1, 1, Ncases, Nspecies]), [3, 4, 1, 2]);
outliers_C_angle = outliers_C.*permute(repmat(angle(:,1:end-1), [1, 1, Ncases, Nspecies]), [3, 4, 1, 2]);
%%
distance_T = zeros(size(outliers_T_angle));
distance_C = zeros(size(outliers_C_angle));
tic
for i = 1:Ncases
    for j = 1:Nspecies
        if all(composition(i,j,:,:)==0, 'all')
            continue;
        end
        %angular_range = max(angle(squeeze(abundance_in_isolation(i,j,:,:)>0)), [], 'all');
        r = parameters(i, 1:Nspecies);
        k = parameters(i, Nspecies+1:2*Nspecies);
        angular_range = max(90-atan(1./(r.*k))*180/pi, [], 'all');
        for it = 1:NT-1
            for ic = 1:NC-1
                if outliers_T_angle(i,j,it,ic)~=0
                    % notice the first entry to the max function. This way we get no distance = 0 value,
                    % which signifies the non-outlier cases
                    distance_T(i,j,it,ic) = max(1e-6, min(outliers_T_angle(i,j,it,ic), min(abs(repmat(outliers_T_angle(i,j,it,ic),size(outliers_T_angle,3,4))-squeeze(transition_angles_T(i,j,:,:))), [], 'all')));
                end
                if outliers_C_angle(i,j,it,ic)~=0
                    distance_C(i,j,it,ic) = max(1e-6, min(outliers_C_angle(i,j,it,ic), min(abs(repmat(outliers_C_angle(i,j,it,ic),size(outliers_C_angle,3,4))-squeeze(transition_angles_C(i,j,:,:))), [], 'all')));
                end
            end
            ic = NC; % keeping ic=NC inside the loop will cause out of bound error for coutliers(i,j,it,ic)~=0
            if outliers_T_angle(i,j,it,ic)~=0
                distance_T(i,j,it,ic) = max(1e-6, min(outliers_T_angle(i,j,it,ic), min(abs(repmat(outliers_T_angle(i,j,it,ic),size(outliers_T_angle,3,4))-squeeze(transition_angles_T(i,j,:,:))), [], 'all')));
            end            
        end
        it = NT;% keeping it=NT inside the loop will cause out of bound error for outliers(i,j,it,ic)~=0
        for ic=1:NC-1
            if outliers_C_angle(i,j,it,ic)~=0
                distance_C(i,j,it,ic) = max(1e-6, min(outliers_C_angle(i,j,it,ic), min(abs(repmat(outliers_C_angle(i,j,it,ic),size(outliers_C_angle,3,4))-squeeze(transition_angles_C(i,j,:,:))), [], 'all')));
            end

        end
        distance_T(i,j,:,:) = distance_T(i,j,:,:)./angular_range; %To get normalized angular distance
        distance_C(i,j,:,:) = distance_C(i,j,:,:)./angular_range; %To get normalized angular distance
    end
    if mod(i,10)==0
        toc
        i
        tic
    end
end

%% Histogram plot
figure(2);
qntl = .95;
qntl_line = .99;
Nbins=50;
t = tiledlayout(1,2, "TileSpacing","compact");
nexttile;
h = histogram(distance_T(~isnan(distance_T)), Nbins, "Normalization", "probability", "FaceColor", my_color_map(7,:), 'EdgeColor','none');
box off

ylim([0 1]);
xlim([0 .2]);
set(gca, "FontSize", 20);
%qntl_line = sum(distance_T<.1, 'all')./sum(~isnan(distance_T), 'all');
xline (quantile(reshape(distance_T, 1, []), qntl_line), '-.', string(round(qntl_line,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
%xline (max(distance_T, [], 'all'), '-.', 'Maximum Value', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize", 20);
title("Sensitivity to Variation in T", "VerticalAlignment","baseline", "FontSize", 25);

nexttile;
histogram(distance_C, Nbins, "Normalization", "probability", "FaceColor", my_color_map(11,:), 'EdgeColor','none');
box off
ylim([0 1]);
xlim([0 .2]);
set(gca, "FontSize", 20);
%qntl_line = sum(distance_C<.1, 'all')./sum(~isnan(distance_C), 'all');
xline (quantile(reshape(distance_C, 1, []), qntl_line), '-.', string(round(qntl_line,3))+' Quantile', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize",20);
%xline (max(distance_C, [], 'all'), '-.', 'Maximum Value', 'color', 'k', 'LineWidth', 2, 'Interpreter', 'latex', "FontSize", 20);
title("Sensitivity to Variation in C", "VerticalAlignment","baseline", "FontSize", 25);

xlabel(t, "Normalized Angular Distance", "Interpreter", 'latex', "FontSize", 30);
ylabel(t, "Prevalence", "Interpreter", 'latex', "FontSize", 30);

%% OLD FIGURE: Violin Plot for the distance of outliers to transition lines
figure(250529)
xgroupdata = categorical(repelem(["Sensitivity to T";"Sensitivity to log(C)"],[size(nonzeros(distance_T),1), size(nonzeros(distance_C),1)]));
%evalpoints = [linspace(0,quantile(slopes,qntl),100)', linspace(0,quantile(Cslopes,qntl),100)'];
v = violinplot(xgroupdata, [nonzeros(distance_T)', nonzeros(distance_C)']', ... 
    'Orientation','vertical', 'DensityScale','count', 'FaceAlpha',.4, "LineWidth",3, "DensityWidth",.8); 
v.EvaluationPoints = v.EvaluationPoints-min(v.EvaluationPoints); % To make sure evaluation points are >0
ylim([-2, 5]);
grid on;
set(gca, 'FontSize', 30);
yticks(0:.5:2)
ylabel("Distance of Sensitive (T,C) to a Transition Line (in angles)", 'FontSize',25)
title ("Sensitivity to Disturbance Happens only Close to Transition Lines", "FontSize",40)


%% Supplementary
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SUPLEMENTARY FIGURES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Outliers distribution is spreadout regardless of C & T but relative to species survival.
dt = Tline(2)-Tline(1);
cd_int = (normal_xim-normal_xis)./normal_xis; % cd_int = context dependent interaction
sensitivity = diff(cd_int, 1, 3)./dt; % 3 is derivative in the T direction, 4 is in the C direction.

% Normalize derivatives to get Sensitivity
Tline_resized = permute(repmat(Tline(1:end-1), [Nsubjects, 1, Nspecies, NC]), [1, 3, 2, 4]);
sensitivity = abs(sensitivity.*Tline_resized./cd_int(:,:,1:NT-1,:)); % Normalization to get to sensitiviy

qntl = .95;
sensitivity=sensitivity>quantile(sensitivity(:), qntl);
sensitivity = squeeze(mean(sensitivity, [1,2], "omitnan")); % average over all communities at each (T,C)

figure(250407)
s=surf(squeeze(sensitivity(:,:)), XData=Cline, YData=Tline(1:NT-1));
set(gca, 'XScale','log', 'FontSize', 20,'YTick', [5 10 15 20]);
set (s, 'edgecolor', 'none');
view(0, 90);
title("In community, Variable T", "FontSize", 20)
%title('$|d\frac{x^*_c}{k}/dT|$', "FontSize",20)
axis('tight');
c = colorbar;
c.TickDirection = "out";
c.TickLabelInterpreter= "latex";
caxis([0 .2])




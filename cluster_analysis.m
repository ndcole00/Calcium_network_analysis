function results = cluster_analysis(deconv)

%% Crop cells which failed spike inference
redCells = 0;

nCond = length(deconv);
for ii = 1:nCond
    if redCells == 0
        deconv{ii}.spkRate(deconv{ii}.iscell==0) = NaN;
    end
    deconv{ii}.dF(isnan(deconv{ii}.spkRate),:) = [];
    deconv{ii}.predTrace(isnan(deconv{ii}.spkRate),:) = [];
    deconv{ii}.iscell(isnan(deconv{ii}.spkRate)) = [];
    deconv{ii}.stats(isnan(deconv{ii}.spkRate),:) = [];
    deconv{ii}.subCond(isnan(deconv{ii}.spkRate)) = [];
    sessIdx = 1; newSessList{ii} = NaN(length(deconv{ii}.subCond),1);
    for sc = unique(deconv{ii}.subCond)'
        for ss = unique(deconv{ii}.stats(:,3))'
            if sum(deconv{ii}.stats(:,3)==ss&deconv{ii}.subCond==sc) > 0
                newSessList{ii}(deconv{ii}.stats(:,3)==ss&deconv{ii}.subCond==sc) = sessIdx;
                sessIdx = sessIdx + 1;
            end
        end
    end
    condNames{ii} = deconv{ii}.condName;
    deconv{ii}.predTrace(:,1:10) = [];
end

visibility = 'on'; % display graphs

fs = 1.6; % sampling rate (Hz)
T = size(deconv{ii}.predTrace,2); % number of timepoints
t = (0:T-1)/fs;
saveFolder = 'D:\Fatemeh\Plots\H9_cluster_analysis';


for ii = 1:nCond
    sessIdx = 1;

    for ss = 1:length(unique(newSessList{ii}))


        %% Load data
        data = deconv{ii}.predTrace(newSessList{ii}==ss&deconv{ii}.iscell==1,:);
        spk = deconv{ii}.spkRate(newSessList{ii}==ss&deconv{ii}.iscell==1);
        NCells = size(data,1); % number of neurons

        %         % exclude strange sessions - H9
        %         if ii == 1
        %             if any(ss==[7,9,10,13,16])
        %                 continue
        %             end
        %         elseif ii == 2
        %             if any(ss==[7,8,9,10,11])
        %                 continue
        %             end
        %         end

        if NCells > 30


            %% Choose synchronisation measure

            syncMethod = 'corr';   % 'corr' or 'plv'

            switch syncMethod
                case 'corr'
                    % Pearson correlation matrix (amplitude synchrony)
                    S = corrcoef(data');                       % N x N, range [-1, 1]
                    S = abs(S);                              % use magnitude of sync
                case 'plv'
                    % Phase-Locking Value: sync of instantaneous phase (Hilbert transform)
                    phase = zeros(NCells, T);
                    for ix = 1:NCells
                        phase(ix,:) = angle(hilbert(data(ix,:)));
                    end
                    S = zeros(NCells,NCells);
                    for ix = 1:NCells
                        for j = ix:NCells
                            dphi = phase(ix,:) - phase(j,:);
                            S(ix,j) = abs(mean(exp(1i*dphi)));  % PLV, range [0, 1]
                            S(j,ix) = S(ix,j);
                        end
                    end
            end
            S(1:NCells+1:end) = 1;  % diagonal = self-synchrony = 1

            %% Hierachical clustering

            D = 1 - S;                          % distance matrix from synchrony
            D = (D + D')/2;                     % enforce symmetry (numerical safety)
            D(1:NCells+1:end) = 0;
            distVec = squareform(D, 'tovector');% condensed distance vector for linkage

            Z = linkage(distVec, 'average');    % average-linkage hierarchical clustering

            nClustersGuess = 5;                 % set manually, or estimate (see below)
            hierLabels = cluster(Z, 'maxclust', nClustersGuess);

            figure('Name',sprintf('Hierarchical clustering - %s session %d',condNames{ii},ss),'Visible',visibility);

            subplot(1,2,1);
            dendrogram(Z, 0);
            title('Dendrogram of synchronization distance');
            xlabel('Signal index'); ylabel('Distance (1 - sync)');

            subplot(1,2,2);
            [~, order] = sort(hierLabels);
            imagesc(S(order, order));
            axis square; colorbar;
            title('Synchrony matrix (reordered by cluster)');
            xlabel('Signal (sorted)'); ylabel('Signal (sorted)');

            cd(saveFolder);
            saveas(gcf,sprintf('Hierachical_clustering_%s_session_%d.jpg',condNames{ii},ss));

            %% Graph-based community detection
            % Threshold synchrony matrix into an adjacency/weight matrix, then
            % maximize modularity to find communities (works well when clusters
            % aren't simply nested/hierarchical).

            threshold = prctile(S(~eye(NCells)), 75);   % keep top 25% strongest connections
            W = S;
            W(W < threshold) = 0;
            W(1:NCells+1:end) = 0;

            G = graph(W, 'omitselfloops');

            modLabels = modularity_communities(W);

            figure('Name',sprintf('Graph community detection - %s session %d',condNames{ii},ss),'Position', [1400 100 600 500],'Visible',visibility);
            p = plot(G, 'Layout', 'force', 'EdgeAlpha', 0.3, ...
                'LineWidth', 1 + 3*G.Edges.Weight/max(G.Edges.Weight));
            p.NodeCData = modLabels;
            colormap(lines(max(modLabels)));
            colorbar('Ticks', 1:max(modLabels));
            title('Network colored by detected synchronized community');
            saveas(gcf,sprintf('Community_detection_%s_session_%d.jpg',condNames{ii},ss));

            %% Raster of synchronised clusters
            % Time-resolved view: for each detected cluster, slide a window across
            % time and compute within-cluster synchrony in that window. Classify each
            % window as "synchronized" or "desynchronized" against a threshold, then
            % plot this as a colored ribbon above a raster of the raw (z-scored)
            % signals, sorted and grouped by cluster.

            labelsForRaster = modLabels;      % or modLabels - pick whichever clustering you trust more
            clusterIDs      = unique(labelsForRaster);
            nClu            = numel(clusterIDs);

            winSec   = 1;                       % window length (s) for time-resolved sync
            stepSec  = 0.5;                     % step size (s)
            winLen   = round(winSec*fs);
            stepLen  = round(stepSec*fs);
            syncThresh = 0.5;                   % windows with within-cluster sync above this = "synchronized"

            winStarts = 1:stepLen:(T - winLen + 1);
            nWin      = numel(winStarts);
            winCenters_t = (winStarts + winLen/2) / fs;

            clusterSyncTS = nan(nClu, nWin);    % nClusters x nWindows, continuous sync value
            for c = 1:nClu
                members = find(labelsForRaster == clusterIDs(c));
                if numel(members) < 2
                    continue;   % need at least 2 signals to define synchrony
                end
                for w = 1:nWin
                    seg = data(members, winStarts(w):winStarts(w)+winLen-1);
                    switch syncMethod
                        case 'corr'
                            Rw = abs(corrcoef(seg'));
                        case 'plv'
                            ph = angle(hilbert(seg'))';
                            Rw = zeros(numel(members));
                            for ix = 1:numel(members)
                                for jj = ix:numel(members)
                                    dphi = ph(ix,:) - ph(jj,:);
                                    Rw(ix,jj) = abs(mean(exp(1i*dphi)));
                                    Rw(jj,ix) = Rw(ix,jj);
                                end
                            end
                    end
                    offDiag = Rw(~eye(numel(members)));
                    clusterSyncTS(c, w) = mean(offDiag);
                end
            end
            clusterSyncBinary = clusterSyncTS >= syncThresh;   % 1 = synchronized window

            if 0
                % remove clusters only sychronised at the beginning of the recording
                ix = 1;
                midpoint = round(T/2);
                toRemove = [];
                for c = 1:nClu
                    if sum(clusterSyncBinary(c,:)) > 0 && sum(clusterSyncBinary(c,midpoint:end)) == 0
                        data(labelsForRaster==c,:) = [];
                        NCells = NCells - sum(labelsForRaster==c);
                        labelsForRaster(labelsForRaster==c) = [];
                        toRemove(ix) = c;
                        ix = ix + 1;
                    end
                end
                nClu = nClu - (ix-1);
                clusterSyncBinary(toRemove,:) = [];
                clusterIDs = sort(unique(labelsForRaster));
            end

            if nClu > 0

                % --- Sort signals by cluster for the raster ---
                [sortedLabels, sortOrder] = sort(labelsForRaster);
                Xz = zscore(data, 0, 2);                              % z-score each signal for display
                clusterBoundaries = find(diff(sortedLabels) ~= 0) + 0.5;

                figure('Name', sprintf('Raster of synchronized clusters - %s session %d',condNames{ii},ss), 'Position', [100 100 900 700],'Visible',visibility);

                % Top panel: per-cluster synchronized/desynchronized ribbon over time
                subplot(4,1,1);
                imagesc(winCenters_t, 1:nClu, clusterSyncBinary);
                colormap(gca, [0.85 0.85 0.85; 0.20 0.65 0.30]);   % gray = desync, green = sync
                set(gca, 'YTick', 1:nClu, 'YTickLabel', arrayfun(@(c) sprintf('Cluster %d', c), clusterIDs, 'UniformOutput', false));
                title('Cluster synchronization state over time (green = synchronized)');
                xlabel('Time (s)');


                % Bottom panels: raw signal raster, grouped by cluster
                subplot(4,1,2:4);
                imagesc(t, 1:NCells, Xz(sortOrder, :));
                colormap(gca, parula);
                caxis([-3 3]);
                colorbar('southoutside');
                hold on;
                for b = clusterBoundaries'
                    yline(b, 'w-', 'LineWidth', 1.5);
                end
                % Label cluster groups on the y-axis
                yTickPos = zeros(nClu,1);
                for c = 1:nClu
                    members = find(sortedLabels == clusterIDs(c));
                    yTickPos(c) = mean(members);
                end
                set(gca, 'YTick', yTickPos, 'YTickLabel', arrayfun(@(c) sprintf('Cluster %d', c), clusterIDs, 'UniformOutput', false));
                xlabel('Time (s)'); ylabel('Signals (grouped by cluster)');
                title('Signal raster (z-scored), grouped by cluster');
                saveas(gcf,sprintf('Clusters_over_time_%s_session_%d.jpg',condNames{ii},ss));

                % store results for comparisons
                results.avClusterSyncTime{ii}(sessIdx) = mean(clusterSyncBinary,'all');
                results.avClusterSync{ii}(sessIdx) = mean(clusterSyncTS,'all');
                results.nClusters{ii}(sessIdx) = nClu;

                % re-calculate correlation following removal of clusters
                S = corrcoef(data');
                S = abs(S);
                D = 1 - S;                          % distance matrix from synchrony
                D = (D + D')/2;                     % enforce symmetry (numerical safety)
                D(1:NCells+1:end) = 0;
                distVec = squareform(D, 'tovector');% condensed distance vector for linkage
                Z = linkage(distVec, 'average');    % average-linkage hierarchical clustering

                results.avSynch{ii}(sessIdx) = mean(S,'all');
                results.avDist{ii}(sessIdx) = mean(Z(:,3));
                results.percDist{ii}(sessIdx) = sum(Z(:,3)<0.1) / size(Z,1);

                offDiagMask   = ~eye(NCells);
                results.globalSyncMean{ii}(sessIdx) = mean(S(offDiagMask));          % mean pairwise synchrony, all nodes
                results.globalSyncStd{ii}(sessIdx)  = std(S(offDiagMask));
                
                if NCells > 10
                    results.level10{ii}(sessIdx,:) = Z(10,:);
                else
                    results.level10{ii}(sessIdx,:) = [NaN,NaN,NaN];
                end
                
                
                if NCells > 30
                    results.level30{ii}(sessIdx,:) = Z(30,:);
                else
                    results.level30{ii}(sessIdx,:) = [NaN,NaN,NaN];
                end
                results.topLevel{ii}(sessIdx,:) = Z(end,:);
                results.spkRate{ii}(sessIdx) = nanmean(spk);

                sessIdx = sessIdx + 1;
            end
        end

    end
end

titles = {'average synchronisation','average distance','percent distance','mean global synchronisation','std global synchronisation','mean time sychronised','n clusters',...
    '10th step level','10th step distance','30th step level','30th step distance','final step level','final step distance','spikeRate'};
for ii = 1:14
    collectedResults{ii} = NaN(20,nCond);
end
for ii = 1:nCond
    nObvs = length(results.avSynch{ii});
    collectedResults{1}(1:nObvs,ii) = results.avSynch{ii}';
    collectedResults{2}(1:nObvs,ii) = results.avDist{ii}';
    collectedResults{3}(1:nObvs,ii) = results.percDist{ii}';
    collectedResults{4}(1:nObvs,ii) = results.globalSyncMean{ii}';
    collectedResults{5}(1:nObvs,ii) = results.globalSyncStd{ii}';
    collectedResults{6}(1:nObvs,ii) = results.avClusterSyncTime{ii}';
    collectedResults{7}(1:nObvs,ii) = results.nClusters{ii}';
    collectedResults{8}(1:nObvs,ii) = results.level10{ii}(:,1);
    collectedResults{9}(1:nObvs,ii) = results.level10{ii}(:,3);
    collectedResults{10}(1:nObvs,ii) = results.level30{ii}(:,1);
    collectedResults{11}(1:nObvs,ii) = results.level30{ii}(:,3);
    collectedResults{12}(1:nObvs,ii) = results.topLevel{ii}(:,1);
    collectedResults{13}(1:nObvs,ii) = results.topLevel{ii}(:,3);
    collectedResults{14}(1:nObvs,ii) = results.spkRate{ii}';
end

figure('Name','All conditions comparison');
for ii = 1:14
    subplot(4,4,ii);
    boxplot(collectedResults{ii});
    xticklabels(condNames);
    title(titles{ii});
end
saveas(gcf,'Conditions_comparison.jpg');
end


%% ========================================================================
function labels = modularity_communities(W)
% Simple greedy modularity maximization (Newman-style) using MATLAB's
% built-in graph tools. For large/complex networks, consider the Brain
% Connectivity Toolbox's community_louvain.m for a faster, more robust
% implementation.
N = size(W,1);
k = sum(W,2);            % node degree (weighted)
m2 = sum(k);              % 2 * total edge weight
if m2 == 0
    labels = ones(N,1);
    return;
end
B = W - (k*k')/m2;        % modularity matrix

% Spectral bipartition, recursively applied (simple divisive approach)
labels = ones(N,1);
labels = recursive_split(B, W, k, m2, labels, 1:N, 1);
end

function labels = recursive_split(B, W, k, m2, labels, idx, nextLabel)
if numel(idx) < 2
    return;
end
Bsub = B(idx, idx);
Bsub = Bsub - diag(sum(Bsub,2));   % generalized modularity matrix
[V, D] = eig((Bsub + Bsub')/2);
[maxEig, ix] = max(diag(D));
if maxEig <= 1e-6
    return;   % no beneficial split found
end
s = sign(V(:, ix));
s(s == 0) = 1;
group1 = idx(s > 0);
group2 = idx(s < 0);
if isempty(group1) || isempty(group2)
    return;
end
dQ = (s' * Bsub * s) / (2*m2);
if dQ <= 1e-6
    return;
end
newLabel = max(labels) + 1;
labels(group2) = newLabel;
labels = recursive_split(B, W, k, m2, labels, group1, nextLabel);
labels = recursive_split(B, W, k, m2, labels, group2, newLabel);
end


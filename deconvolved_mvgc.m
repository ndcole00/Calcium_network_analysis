function results = deconvolved_mvgc(deconv)

arguments
    deconv cell
end

plotTrace = 0; % whether to plot example calcium traces
redCells = 0; % whether to separate red and non-red cells
results.spkRate = [];
results.redCell = [];
results.connectivity_DF = [];
results.connectivity_Ca = [];
results.condition = [];
results.sess = [];

%% Crop cells which failed spike inference

nCond = length(deconv);
for ii = 1:nCond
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
end


%% Plot calcium trace from all cells (up to 100) from highest N recording, stacked

if plotTrace
    figure('Name','Predicted calcium trace - example cells');
    for ii = 1:nCond
        subplot(1,3,ii);
        offset = 0;
        for nn = 1:size(deconv{ii}.iscell,1)
            % if cell is active, fewer than 100 cells have been plotted, and
            % cell is from recording with the most cells
            if deconv{ii}.spkRate(nn) > 0 && offset < 110 && deconv{ii}.stats(nn,3) == mode(deconv{ii}.stats(:,3))
                trace = deconv{ii}.predTrace(nn,:);
                trace = trace / max(trace);
                if deconv{ii}.iscell(nn) == 1
                    plot(trace+offset,'r','LineWidth',2);
                else
                    plot(trace+offset,'k','LineWidth',2);
                end
                hold on;
                offset = offset + 1.1;
            end
        end
        condNames{ii} = deconv{ii}.condName;
        ylim([0 offset]);
        xlim([0 size(deconv{ii}.predTrace,2)]);
    end
end

%% Correlation co-efficients between pairs of cells
for ii = 1:nCond
    figure;
    nSessions = length(unique(newSessList{ii}));
    sigPercent = NaN(nSessions,2);
    spkRate = NaN(nSessions,2);
    for ss = 1:nSessions
        if redCells == 1
            dF = deconv{ii}.dF(newSessList{ii}==ss,:);
            predTrace = deconv{ii}.predTrace(newSessList{ii}==ss,:);
        else
            dF = deconv{ii}.dF(newSessList{ii}==ss&deconv{ii}.iscell==1,:);
            predTrace = deconv{ii}.predTrace(newSessList{ii}==ss&deconv{ii}.iscell==1,:);
        end
        dF = zscore(dF')';
        predTrace = zscore(predTrace')';
        coeffMatrixDF = NaN(size(dF,1),size(dF,1));
        coeffMatrixCa = NaN(size(dF,1),size(dF,1));
        coeffMatrixDF_P = NaN(size(dF,1),size(dF,1));
        coeffMatrixCa_P = NaN(size(dF,1),size(dF,1));
        nCells = size(dF,1);
        for nn = 1:nCells
            for mm = 1:nCells
                [R,P] = corrcoef(dF(nn,:),dF(mm,:));
                coeffMatrixDF(nn,mm) = R(1,2);
                coeffMatrixDF_P(nn,mm) = P(1,2);
                [R,P] = corrcoef(predTrace(nn,:),predTrace(mm,:));
                coeffMatrixCa(nn,mm) = R(1,2);
                if isnan(R(1,2))
                    coeffMatrixCa(nn,mm) = 0;
                end
                coeffMatrixCa_P(nn,mm) = P(1,2);
            end
        end
        subplot(nSessions,3,(ss*3)-2);
        [~,order] = sortrows(mean(coeffMatrixDF,2));
        % plot cross-correlation matrix
        imagesc(coeffMatrixDF(order,order));
        axis equal;
        colorbar('Location','east');
        meanCoeff = coeffMatrixDF(:);
        title(sprintf('Session %d - mean abs r = %1.3f',ss,mean(abs(meanCoeff(meanCoeff~=1)))));
        subplot(nSessions,3,(ss*3)-1);
        [~,order] = sortrows(mean(coeffMatrixCa,2));
        imagesc(coeffMatrixCa(order,order));
        axis equal;
        colorbar('Location','east');
        meanCoeff = coeffMatrixCa(:);
        title(sprintf('Session %d - mean abs r = %1.3f',ss,mean(abs(meanCoeff(meanCoeff~=1)))));
        sigCount = NaN(2,nCells);
        subplot(nSessions,3,ss*3);
        for nn = 1:size(dF,1)
            sigCount(1,nn) = sum(coeffMatrixDF_P(nn,:)<0.05);
            sigCount(2,nn) = sum(coeffMatrixCa_P(nn,:)<0.05);
        end
        if redCells % calculate connectivity separately for red and non-red
            iscell = deconv{ii}.iscell(newSessList{ii}==ss);
            % mean proportion of cells each cell is connected to
            sigPercent(ss,1) = sum(sigCount(1,iscell==1)) / ((sum(iscell==1) * size(dF,1)) - sum(iscell==1));
            sigPercent(ss,2) = sum(sigCount(2,iscell==1)) / ((sum(iscell==1) * size(dF,1)) - sum(iscell==1));
            sigPercent(ss,3) = sum(sigCount(1,iscell==0)) / ((sum(iscell==0) * size(dF,1)) - sum(iscell==0));
            sigPercent(ss,4) = sum(sigCount(2,iscell==0)) / ((sum(iscell==0) * size(dF,1)) - sum(iscell==0));
        else % calculate connectivity for all cells
            sigPercent(ss,1) = sum(sigCount(1,:)) / ((size(dF,1)^2) - size(dF,1));
            sigPercent(ss,2) = sum(sigCount(2,:)) / ((size(dF,1)^2) - size(dF,1));
        end
        bar([sum(sigCount(1,:)<=round(nCells/10)) sum(sigCount(1,:)<=round((nCells/10)*2)&sigCount(1,:)>round(nCells/10)) sum(sigCount(1,:)<=round((nCells/10)*3)&sigCount(1,:)>round((nCells/10)*2)) sum(sigCount(1,:)<=round((nCells/10)*4)&sigCount(1,:)>round((nCells/10)*3)) sum(sigCount(1,:)<=round((nCells/10)*5)&sigCount(1,:)>round((nCells/10)*4)) sum(sigCount(1,:)<=round((nCells/10)*6)&sigCount(1,:)>round((nCells/10)*5)) sum(sigCount(1,:)<=round((nCells/10)*7)&sigCount(1,:)>round((nCells/10)*6)) sum(sigCount(1,:)<=round((nCells/10)*8)&sigCount(1,:)>round((nCells/10)*7)) sum(sigCount(1,:)>((nCells/10)*8));...
            sum(sigCount(2,:)<=round(nCells/10)) sum(sigCount(2,:)<=round((nCells/10)*2)&sigCount(2,:)>round(nCells/10)) sum(sigCount(2,:)<=round((nCells/10)*3)&sigCount(2,:)>round((nCells/10)*2)) sum(sigCount(2,:)<=round((nCells/10)*4)&sigCount(2,:)>round((nCells/10)*3)) sum(sigCount(2,:)<=round((nCells/10)*5)&sigCount(2,:)>round((nCells/10)*4)) sum(sigCount(2,:)<=round((nCells/10)*6)&sigCount(2,:)>round((nCells/10)*5)) sum(sigCount(2,:)<=round((nCells/10)*7)&sigCount(2,:)>round((nCells/10)*6)) sum(sigCount(2,:)<=round((nCells/10)*8)&sigCount(2,:)>round((nCells/10)*7)) sum(sigCount(2,:)>((nCells/10)*8))],'stacked');
        if ss == nSessions; legend({'<10%','10-20%','20-30%','30-40%','40-50%','50-60%','60-70%','70-80%','>80%'},'Location','east'); end
        xticklabels({'DF/F','Predicted calcium trace'});
        ylim([0 size(dF,1)]);
        if redCells
            spkRate(ss,1) = nanmean(deconv{ii}.spkRate(newSessList{ii}==ss&deconv{ii}.iscell==1));
            spkRate(ss,2) = nanmean(deconv{ii}.spkN(newSessList{ii}==ss&deconv{ii}.iscell==1));
            spkRate(ss,3) = nanmean(deconv{ii}.spkRate(newSessList{ii}==ss&deconv{ii}.iscell==0));
            spkRate(ss,4) = nanmean(deconv{ii}.spkN(newSessList{ii}==ss&deconv{ii}.iscell==0));
        else
            spkRate(ss,1) = nanmean(deconv{ii}.spkRate(newSessList{ii}==ss));
            spkRate(ss,2) = nanmean(deconv{ii}.spkN(newSessList{ii}==ss));
        end
        results.spkRate = [results.spkRate;spkRate(ss,1)];
        results.redCell = [results.redCell;1];
        results.connectivity_DF = [results.connectivity_Ca;sigPercent(ss,1)];
        results.connectivity_Ca = [results.connectivity_Ca;sigPercent(ss,2)];
        results.condition = [results.condition;ii];
        results.sess = [results.sess;ss];
        if redCells
            results.spkRate = [results.spkRate;spkRate(ss,3)];
            results.redCell = [results.redCell;0];
            results.connectivity_DF = [results.connectivity_Ca;sigPercent(ss,3)];
            results.connectivity_Ca = [results.connectivity_Ca;sigPercent(ss,4)];
            results.condition = [results.condition;ii];
            results.sess = [results.sess;ss];
        end
    end
    meanConn{ii} = sigPercent;
    meanSpk{ii} = spkRate;



end

%% Bar plots showing mean connectivity across sessions (mean of percent connectivity of each cell in a session)
figure('Name','Mean connectivity %');
if redCells
    if nCond > 2
        subplot(1,2,1);
        bar([mean(meanConn{1}(:,3)) mean(meanConn{1}(:,1)); mean(meanConn{2}(:,3))  mean(meanConn{2}(:,1)); mean(meanConn{3}(:,3)) mean(meanConn{3}(:,1))]);
        xticklabels(condNames);
        title('DF/F'); legend('Non-red cells','Red cells');
        subplot(1,2,2);
        bar([mean(meanConn{1}(:,4)) mean(meanConn{1}(:,2)); mean(meanConn{2}(:,4)) mean(meanConn{2}(:,2)) ; mean(meanConn{3}(:,4)) mean(meanConn{3}(:,2))]);
        xticklabels(condNames);
    elseif nCond == 2
        subplot(1,2,1);
        bar([mean(meanConn{1}(:,3)) mean(meanConn{1}(:,1)); mean(meanConn{2}(:,3))  mean(meanConn{2}(:,1))]);
        xticklabels(condNames);
        title('DF/F'); legend('Non-red cells','Red cells');
        subplot(1,2,2);
        bar([mean(meanConn{1}(:,4)) mean(meanConn{1}(:,2)); mean(meanConn{2}(:,4)) mean(meanConn{2}(:,2))]);
        xticklabels(condNames);
    end
    title('Predicted calcium traces'); legend('Non-red cells','Red cells');
else
    if nCond > 2
        subplot(1,2,1);
        bar([mean(meanConn{1}(:,1)); mean(meanConn{2}(:,1)); mean(meanConn{3}(:,1))]);
        xticklabels(condNames);
        title('DF/F');
        subplot(1,2,2);
        bar([mean(meanConn{1}(:,2)); mean(meanConn{2}(:,2)); mean(meanConn{3}(:,2))]);
        xticklabels(condNames);
    elseif nCond == 2
        subplot(1,2,1);
        bar([mean(meanConn{1}(:,1)); mean(meanConn{2}(:,1))]);
        xticklabels(condNames);
        title('DF/F');
        subplot(1,2,2);
        bar([mean(meanConn{1}(:,2)); mean(meanConn{2}(:,2))]);
        xticklabels(condNames);
    end
    title('Predicted calcium traces'); legend('Red cells','Non-red cells');
end

figure('Name','Mean spike rate');
if redCells
    if nCond > 2
        subplot(1,2,1);
        bar([nanmean(meanSpk{1}(:,3)) nanmean(meanSpk{1}(:,1)); nanmean(meanSpk{2}(:,3))  nanmean(meanSpk{2}(:,1)); nanmean(meanSpk{3}(:,3)) nanmean(meanSpk{3}(:,1))]);
        hold on;
        errorbar([nanmean(meanSpk{1}(:,3)) nanmean(meanSpk{1}(:,1)); nanmean(meanSpk{2}(:,3))  nanmean(meanSpk{2}(:,1)); nanmean(meanSpk{3}(:,3)) nanmean(meanSpk{3}(:,1))],...
            [nanstd(meanSpk{1}(:,3)) nanstd(meanSpk{1}(:,1)); nanstd(meanSpk{2}(:,3))  nanstd(meanSpk{2}(:,1)); nanstd(meanSpk{3}(:,3)) nanstd(meanSpk{3}(:,1))]);
        xticklabels(condNames);
        title('Spike rate (Hz)'); legend('Non-red cells','Red cells');
        subplot(1,2,2);
        bar([nanmean(meanSpk{1}(:,4)) nanmean(meanSpk{1}(:,2)); nanmean(meanSpk{2}(:,4)) nanmean(meanSpk{2}(:,2)) ; nanmean(meanSpk{3}(:,4)) nanmean(meanSpk{3}(:,2))]);
        xticklabels(condNames);
    elseif nCond == 2
        subplot(1,2,1);
        bar([nanmean(meanSpk{1}(:,3)) nanmean(meanSpk{1}(:,1)); nanmean(meanSpk{2}(:,3))  nanmean(meanSpk{2}(:,1))]);
        xticklabels(condNames);
        title('Spike rate (Hz)'); legend('Non-red cells','Red cells');
        subplot(1,2,2);
        bar([nanmean(meanSpk{1}(:,4)) nanmean(meanSpk{1}(:,2)); nanmean(meanSpk{2}(:,4)) nanmean(meanSpk{2}(:,2))]);
        xticklabels(condNames);
    end
    title('Spike number'); legend('Non-red cells','Red cells');
else
    if nCond > 2
        subplot(1,2,1);
        bar([nanmean(meanSpk{1}(:,1)); nanmean(meanSpk{2}(:,1)); nanmean(meanSpk{3}(:,1))]);
        xticklabels(condNames);
        title('Spike rate (Hz)');
        subplot(1,2,2);
        bar([nanmean(meanSpk{1}(:,2)); nanmean(meanSpk{2}(:,2)); nanmean(meanSpk{3}(:,2))]);
        xticklabels(condNames);
    elseif nCond == 2
        subplot(1,2,1);
        bar([nanmean(meanSpk{1}(:,1)); nanmean(meanSpk{2}(:,1))]);
        xticklabels(condNames);
        title('Spike rate (Hz)');
        subplot(1,2,2);
        bar([nanmean(meanSpk{1}(:,2)); nanmean(meanSpk{2}(:,2))]);
        xticklabels(condNames);
    end
    title('Spike number'); legend('Red cells','Non-red cells');
end

results = struct2table(results);

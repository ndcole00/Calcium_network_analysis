function analyse_deconvolved(deconv)

arguments
    deconv cell
end

nCond = length(deconv);

%% Recalculate spike times, remove empty cells
for ii = 1:nCond
    for nn = 1:size(deconv{ii}.dF,1)
        ISI{ii}(nn) = mean(diff(deconv{ii}.spkTimes{nn})) * 0.6;
        ISI_std{ii}(nn) = std(diff(deconv{ii}.spkTimes{nn})) * 0.6;
        spkN(nn,ii) = length(deconv{ii}.spkTimes{nn});
        if spkN(nn,ii) > 0
            deconv{ii}.spkTimes{nn} = sort(deconv{ii}.spkTimes{nn});
            newSpikes = deconv{ii}.spkTimes{nn}(1);
            for spk = 2:length(deconv{ii}.spkTimes{nn})
                if deconv{ii}.spkTimes{nn}(spk-1) < deconv{ii}.spkTimes{nn}(spk) - 0.1
                    newSpikes = [newSpikes;deconv{ii}.spkTimes{nn}(spk)];
                end
            end
        end
        deconv{ii}.newSpikes{nn} = newSpikes;
        newSpkN(nn,ii) = length(deconv{ii}.newSpikes{nn});
    end
    condLabels{ii} = deconv{ii}.condName;
end

%% Example traces
figure('Name','Example DF/F traces');
for ii = 1:nCond
    subplot(1,nCond,ii);
    avDF = nanmean(deconv{ii}.dF,2);
    [~,cells] = sortrows(avDF,'descend');
    for i = 1:40
        if deconv{ii}.iscell(cells(i)) == 0
            plot(deconv{ii}.dF(cells(i),:)+i/10,'k');
        else
            plot(deconv{ii}.dF(cells(i),:)+i/10,'r');
        end
        hold on;
    end
end
figure('Name','Example predicted calcium traces');
for ii = 1:nCond
    subplot(1,nCond,ii);
    avDF = nanmean(deconv{ii}.predTrace,2);
    [~,cells] = sortrows(avDF,'descend');
    for i = 1:40
        if deconv{ii}.iscell(cells(i)) == 0
            plot(deconv{ii}.predTrace(cells(i),:)/max(deconv{ii}.predTrace(cells(i),:))+i,'k');
        else
            plot(deconv{ii}.predTrace(cells(i),:)/max(deconv{ii}.predTrace(cells(i),:))+i,'r');
        end
        hold on;
    end
end

figure('Name','Mean bar plots');
yData = NaN(nCond,2);
subplot(2,2,1);
for ii = 1:nCond
    yData(ii,1) = nanmean(deconv{ii}.dF(deconv{ii}.iscell==0,:),'all');
    yData(ii,2) = nanmean(deconv{ii}.dF(deconv{ii}.iscell==1,:),'all');
end
bar(yData);
title('DF/F');
xticklabels(condLabels);
subplot(2,2,2);
for ii = 1:nCond
    yData(ii,1) = nanmean(deconv{ii}.spkN(deconv{ii}.iscell==0),'all');
    yData(ii,2) = nanmean(deconv{ii}.spkN(deconv{ii}.iscell==1),'all');
end
bar(yData);
title('Number of spikes');
xticklabels(condLabels);
subplot(2,2,3);
for ii = 1:nCond
    yData(ii,1) = nanmean(deconv{ii}.spkRate(deconv{ii}.iscell==0),'all');
    yData(ii,2) = nanmean(deconv{ii}.spkRate(deconv{ii}.iscell==1),'all');
end
bar(yData);
title('Firing rate (Hz)');
xticklabels(condLabels);
subplot(2,2,4);
for ii = 1:nCond
    yData(ii,1) = nanmean(deconv{ii}.spkAmplitude(deconv{ii}.iscell==0),'all');
    yData(ii,2) = nanmean(deconv{ii}.spkAmplitude(deconv{ii}.iscell==1),'all');
end
bar(yData);
title('Spike amplitude');
xticklabels(condLabels);

figure('Name','Median bar plots');
subplot(2,2,1);
for ii = 1:nCond
    yData(ii,1) = nanmedian(deconv{ii}.spkN(deconv{ii}.iscell==0),'all');
    yData(ii,2) = nanmedian(deconv{ii}.spkN(deconv{ii}.iscell==1),'all');
end
bar(yData);
xticklabels(condLabels);
title('Number of spikes');
subplot(2,2,2);
for ii = 1:nCond
    yData(ii,1) = nanmedian(deconv{ii}.spkRate(deconv{ii}.iscell==0),'all');
    yData(ii,2) = nanmedian(deconv{ii}.spkRate(deconv{ii}.iscell==1),'all');
end
bar(yData);
xticklabels(condLabels);
title('Firing rate (Hz)');
subplot(2,2,3);
for ii = 1:nCond
    yData(ii,1) = nanmedian(deconv{ii}.spkAmplitude(deconv{ii}.iscell==0),'all');
    yData(ii,2) = nanmedian(deconv{ii}.spkAmplitude(deconv{ii}.iscell==1),'all');
end
bar(yData);
xticklabels(condLabels);
title('Spike amplitude');
subplot(2,2,4);
for ii = 1:nCond
    yData(ii,1) = nanmedian(newSpkN(deconv{ii}.iscell==0,ii),'all');
    yData(ii,2) = nanmedian(newSpkN(deconv{ii}.iscell==1,ii),'all');
end
bar(yData);
title('New spike number');
xticklabels(condLabels);


%
% for ii = 1:1
%     pltIdx = 1;
%     figure;
%     for nn = 1:size(deconv{ii}.dF,1)
%         if pltIdx > 100
%             figure;
%             pltIdx = 1;
%         end
%         subplot(10,10,pltIdx);
%         if deconv{ii}.iscell(nn) == 1
%             plot(deconv{ii}.dF(nn,:),'r');
%         else
%             plot(deconv{ii}.dF(nn,:),'k');
%         end
%         hold on;
%         if ~isempty(deconv{ii}.spkTimes{nn})
%              xline(deconv{ii}.spkTimes{nn},'b--');
%         end
%         ylabel(sprintf('%d',nn));
%         set(gca,'xtick',[]);
%
% %         if pltIdx == 100 || nn == size(deconv{ii}.dF,1)
% %             print('Individual_neuron_traces.eps',"-deps","-append");
% %         end
%         pltIdx = pltIdx + 1;
%     end
% end

% % Nice activity cells for example DF/F plots
% figure('Name','Example cell DF/F plots');
% pltIdx = 1;
% for ii = 1:nCond
%     if ii == 1
%         cells = [65,95,256,260,270,343,375,432,478,497,501];
%     elseif ii == 2
%         cells = NaN;
%     elseif ii == 3
%         cells = [5,25,51,276];
%     end
%
%     for nn = 1:size(deconv{ii}.dF,1)
%         if any(nn==cells)
%             subplot(8,2,pltIdx);
%             plot(deconv{ii}.dF(nn,:),'b');
%             hold on;
%             plot(deconv{ii}.predTrace(nn,:),'g');
%             xline(deconv{ii}.spkTimes{nn},'y');
%             ylim([0 0.3]);
%             pltIdx = pltIdx + 1;
%         end
%     end
% end

figure('Name','Inter-spike-interval histograms');
for ii = 1:nCond
    subplot(2,nCond,ii);
    bins = linspace(0,150,40);
    histogram(ISI{ii}(deconv{ii}.iscell==1),'BinEdges',bins,'Normalization','probability','FaceColor','r','EdgeColor','none');
    hold on;
    xline(median(ISI{ii}(deconv{ii}.iscell==1)),'r--');
    histogram(ISI{ii}(deconv{ii}.iscell==0),'BinEdges',bins,'Normalization','probability','FaceColor','b','EdgeColor','none');
    xline(median(ISI{ii}(deconv{ii}.iscell==0)),'b--');
    xlabel('Mean inter-spike-interval (s)');

    subplot(2,nCond,ii+nCond);
    bins = linspace(0,200,40);
    histogram(ISI_std{ii}(deconv{ii}.iscell==1),'BinEdges',bins,'Normalization','probability','FaceColor','r','EdgeColor','none');
    hold on;
    xline(median(ISI_std{ii}(deconv{ii}.iscell==1)),'r--');
    histogram(ISI_std{ii}(deconv{ii}.iscell==0),'BinEdges',bins,'Normalization','probability','FaceColor','b','EdgeColor','none');
    xline(median(ISI_std{ii}(deconv{ii}.iscell==0)),'b--');
    xlabel('Mean inter-spike-interval s.d.');

    if ii == nCond
        legend({'Red cells','Red cells median','Non-red cells','Non-red cells median'});
    end
end
a = 1;

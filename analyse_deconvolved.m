function analyse_deconvolved(deconv)

arguments
    deconv cell
end

nCond = length(deconv);


for ii = 1:nCond
    if ii == 1
        cells_to_remove = [22, 55, 86, 100, 133, 140, 161, 179, 181, 189, 209, 238, 253, 272, 387];
    elseif ii == 2
        cells_to_remove = [13, 20, 21, 112, 138, 166,184, 258, 279, 291, 352, 356, 364, 388, 423, 437, 439, 448];
    elseif ii == 3
        cells_to_remove = [10 81 160 165 222 253 261 275 279 282 292, 323, 325, 333];
    end
    deconv{ii}.spkN(cells_to_remove) = NaN;
    deconv{ii}.predTrace(cells_to_remove,:) = NaN;
    deconv{ii}.dF(cells_to_remove,:) = NaN;
    deconv{ii}.spkAmplitude(cells_to_remove,:) = NaN;
    for nn = 1:size(deconv{ii}.dF,1)
        ISI{ii}(nn) = mean(diff(deconv{ii}.spkTimes{nn})) * 0.6;
        ISI_std{ii}(nn) = std(diff(deconv{ii}.spkTimes{nn})) * 0.6;
        spkN(nn,ii) = length(deconv{ii}.spkTimes{nn});
        if any(nn==cells_to_remove)
            deconv{ii}.spkTimes{nn} = NaN;
        end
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
end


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

if nCond > 2
    figure('Name','Mean bar plots');
    subplot(2,2,1);
    bar([nanmean(deconv{1}.dF(deconv{1}.iscell==0,:),'all'), nanmean(deconv{1}.dF(deconv{1}.iscell==1,:),'all');...
        nanmean(deconv{2}.dF(deconv{2}.iscell==0,:),'all'), nanmean(deconv{2}.dF(deconv{2}.iscell==1,:),'all'); ...
        nanmean(deconv{3}.dF(deconv{3}.iscell==0,:),'all'), nanmean(deconv{3}.dF(deconv{3}.iscell==1,:),'all')]);
    title('DF/F');
    subplot(2,2,2);
    bar([nanmean(deconv{1}.spkN(deconv{1}.iscell==0),'all'), nanmean(deconv{1}.spkN(deconv{1}.iscell==1),'all');...
        nanmean(deconv{2}.spkN(deconv{2}.iscell==0),'all'), nanmean(deconv{2}.spkN(deconv{2}.iscell==1),'all'); ...
        nanmean(deconv{3}.spkN(deconv{3}.iscell==0),'all'), nanmean(deconv{3}.spkN(deconv{3}.iscell==1),'all')]);
    title('Number of spikes');
    subplot(2,2,3);
    bar([nanmean(deconv{1}.spkRate(deconv{1}.iscell==0),'all'), nanmean(deconv{1}.spkRate(deconv{1}.iscell==1),'all');...
        nanmean(deconv{2}.spkRate(deconv{2}.iscell==0),'all'), nanmean(deconv{2}.spkRate(deconv{2}.iscell==1),'all'); ...
        nanmean(deconv{3}.spkRate(deconv{3}.iscell==0),'all'), nanmean(deconv{3}.spkRate(deconv{3}.iscell==1),'all')]);
    title('Firing rate (Hz)');
    subplot(2,2,4);
    bar([nanmean(deconv{1}.spkAmplitude(deconv{1}.iscell==0,:),'all'), nanmean(deconv{1}.spkAmplitude(deconv{1}.iscell==1,:),'all');...
        nanmean(deconv{2}.spkAmplitude(deconv{2}.iscell==0,:),'all'), nanmean(deconv{2}.spkAmplitude(deconv{2}.iscell==1,:),'all'); ...
        nanmean(deconv{3}.spkAmplitude(deconv{3}.iscell==0,:),'all'), nanmean(deconv{3}.spkAmplitude(deconv{3}.iscell==1,:),'all')]);
    title('Spike amplitude');

figure('Name','Median bar plots');
subplot(2,2,1);
bar([nanmedian(deconv{1}.spkN(deconv{1}.iscell==0),'all'), nanmedian(deconv{1}.spkN(deconv{1}.iscell==1),'all');...
    nanmedian(deconv{2}.spkN(deconv{2}.iscell==0),'all'), nanmedian(deconv{2}.spkN(deconv{2}.iscell==1),'all'); ...
    nanmedian(deconv{3}.spkN(deconv{3}.iscell==0),'all'), nanmedian(deconv{3}.spkN(deconv{3}.iscell==1),'all')]);
title('Number of spikes');
subplot(2,2,2);
bar([nanmedian(deconv{1}.spkRate(deconv{1}.iscell==0),'all'), nanmedian(deconv{1}.spkRate(deconv{1}.iscell==1),'all');...
    nanmedian(deconv{2}.spkRate(deconv{2}.iscell==0),'all'), nanmedian(deconv{2}.spkRate(deconv{2}.iscell==1),'all'); ...
    nanmedian(deconv{3}.spkRate(deconv{3}.iscell==0),'all'), nanmedian(deconv{3}.spkRate(deconv{3}.iscell==1),'all')]);
title('Firing rate (Hz)');
subplot(2,2,3);
bar([nanmedian(deconv{1}.spkAmplitude(deconv{1}.iscell==0,:),'all'), nanmedian(deconv{1}.spkAmplitude(deconv{1}.iscell==1,:),'all');...
    nanmedian(deconv{2}.spkAmplitude(deconv{2}.iscell==0,:),'all'), nanmedian(deconv{2}.spkAmplitude(deconv{2}.iscell==1,:),'all'); ...
    nanmedian(deconv{3}.spkAmplitude(deconv{3}.iscell==0,:),'all'), nanmedian(deconv{3}.spkAmplitude(deconv{3}.iscell==1,:),'all')]);
title('Spike amplitude');
subplot(2,2,4);
bar([nanmedian(newSpkN(deconv{1}.iscell==0,1),'all'), nanmedian(newSpkN(deconv{1}.iscell==1,1),'all');...
    nanmedian(newSpkN(deconv{2}.iscell==0,2),'all'), nanmedian(newSpkN(deconv{2}.iscell==1,2),'all'); ...
    nanmedian(newSpkN(deconv{3}.iscell==0,3),'all'), nanmedian(newSpkN(deconv{3}.iscell==1,3),'all')]);
title('New spike number');

elseif nCond == 2
    
    figure('Name','Mean bar plots');
    subplot(2,2,1);
    bar([nanmean(deconv{1}.dF(deconv{1}.iscell==0,:),'all'), nanmean(deconv{1}.dF(deconv{1}.iscell==1,:),'all');...
        nanmean(deconv{2}.dF(deconv{2}.iscell==0,:),'all'), nanmean(deconv{2}.dF(deconv{2}.iscell==1,:),'all')]);
    title('DF/F');
    subplot(2,2,2);
    bar([nanmean(deconv{1}.spkN(deconv{1}.iscell==0),'all'), nanmean(deconv{1}.spkN(deconv{1}.iscell==1),'all');...
        nanmean(deconv{2}.spkN(deconv{2}.iscell==0),'all'), nanmean(deconv{2}.spkN(deconv{2}.iscell==1),'all')]);
    title('Number of spikes');
    subplot(2,2,3);
    bar([nanmean(deconv{1}.spkRate(deconv{1}.iscell==0),'all'), nanmean(deconv{1}.spkRate(deconv{1}.iscell==1),'all');...
        nanmean(deconv{2}.spkRate(deconv{2}.iscell==0),'all'), nanmean(deconv{2}.spkRate(deconv{2}.iscell==1),'all')]);
    title('Firing rate (Hz)');
    subplot(2,2,4);
    bar([nanmean(deconv{1}.spkAmplitude(deconv{1}.iscell==0,:),'all'), nanmean(deconv{1}.spkAmplitude(deconv{1}.iscell==1,:),'all');...
        nanmean(deconv{2}.spkAmplitude(deconv{2}.iscell==0,:),'all'), nanmean(deconv{2}.spkAmplitude(deconv{2}.iscell==1,:),'all')]);
    title('Spike amplitude');

    figure('Name','Median bar plots');
    subplot(2,2,1);
    bar([nanmedian(deconv{1}.spkN(deconv{1}.iscell==0),'all'), nanmedian(deconv{1}.spkN(deconv{1}.iscell==1),'all');...
        nanmedian(deconv{2}.spkN(deconv{2}.iscell==0),'all'), nanmedian(deconv{2}.spkN(deconv{2}.iscell==1),'all')]);
    title('Number of spikes');
    subplot(2,2,2);
    bar([nanmedian(deconv{1}.spkRate(deconv{1}.iscell==0),'all'), nanmedian(deconv{1}.spkRate(deconv{1}.iscell==1),'all');...
        nanmedian(deconv{2}.spkRate(deconv{2}.iscell==0),'all'), nanmedian(deconv{2}.spkRate(deconv{2}.iscell==1),'all')]);
    title('Firing rate (Hz)');
    subplot(2,2,3);
    bar([nanmedian(deconv{1}.spkAmplitude(deconv{1}.iscell==0,:),'all'), nanmedian(deconv{1}.spkAmplitude(deconv{1}.iscell==1,:),'all');...
        nanmedian(deconv{2}.spkAmplitude(deconv{2}.iscell==0,:),'all'), nanmedian(deconv{2}.spkAmplitude(deconv{2}.iscell==1,:),'all')]);
    title('Spike amplitude');
    subplot(2,2,4);
    bar([nanmedian(newSpkN(deconv{1}.iscell==0,1),'all'), nanmedian(newSpkN(deconv{1}.iscell==1,1),'all');...
        nanmedian(newSpkN(deconv{2}.iscell==0,2),'all'), nanmedian(newSpkN(deconv{2}.iscell==1,2),'all')]);
    title('New spike number');
end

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

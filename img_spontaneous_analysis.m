function newDeconv = img_spontaneous_analysis(directory)

arguments
    directory string = ''
end

timeWindow = 100:580; % time window (in frames) to use - 1:601 is the default
params.f = 2; % imaging rate (Hz)
params.g = 0.5; % time constant (s)
params.Nsamples = 400; % number of iterations to perform

f1 = figure('Name','Inter-spike-interval histograms');
f2 = figure('Name','Normalised spiking rastermaps');
f3 = figure('Name','Activity histograms');
f4 = figure('Name','DF/F rastermaps');
f5 = figure('Name','Mean F comparison barplots');
f6 = figure('Name','Example DF/F plots');
f7 = figure('Name','Red cells DF/F plots');
f8 = figure('Name','Standard deviation histograms');


if ~exist(directory)
    directory = 'D:\Fatemeh\TAU-infected\';
end
files = dir(directory);
files = files(3:end);
nCond = height(files);
stats = cell(nCond,1); subCond = cell(nCond,1); dF = cell(nCond,1); iscell = cell(nCond,1); itiAll = cell(nCond,1); spksNormAll = cell(nCond,1); F = cell(nCond,1); Fneu = cell(nCond,1); newDeconv =  cell(nCond,1); deconv =  cell(nCond,1);std_dev = cell(nCond,1);
oldDeconv = cell(nCond,1);
condNames = cell(height(files),1);
% cycle through different condition folders
for ii = 1:height(files)
    condNames{ii} = files(ii).name;
    currentDirectory = fullfile(directory,files(ii).name);
    secondFiles = dir(fullfile(directory,files(ii).name));
    secondFiles = secondFiles(3:end);
    subCondName{ii} = cell(height(secondFiles),1);
    % cycle through sub-condition folders
    for file = 1:height(secondFiles)
        subDirectory = fullfile(currentDirectory,secondFiles(file).name);
        subfiles = dir(subDirectory);
        subfiles = subfiles(3:end);
        % cycle through folders for individual sessions
        for session = 1:height(subfiles)
            currentFiles = dir(fullfile(subDirectory,subfiles(session).name));
            currentFiles = currentFiles(3:end);
            if length(currentFiles) > 0
                if strcmp(currentFiles(1).name,'Fall.mat')
                    data = load(fullfile(subDirectory,subfiles(session).name,currentFiles(1).name));
                else
                    continue;
                end
                % for cropping out cells with unusual deconvolved traces
                if 0
                    maxSpikes = max(data.spks,[],2) > 10; % crop out cells with abnormal firing patterns
                    data.F(maxSpikes,:) = [];
                    data.Fneu(maxSpikes,:) = [];
                    data.spks(maxSpikes,:) = [];
                    data.iscell(maxSpikes,:) = [];
                end
                % store dF/F and iscell (red/non-red labelling)
                temp_df = NaN(size(data.Fneu,1),length(timeWindow));
                temp_stats = NaN(size(data.F,1),3);
                for nn = 1:size(data.F,1)
                    temp_trace = (data.F(nn,:)-data.Fneu(nn,:))./data.Fneu(nn,:);
                    %temp_trace = data.F(nn,:) - 0.7 * data.Fneu(nn,:); % how suite2p does it
                    temp_df(nn,:) = (data.F(nn,timeWindow)-min(data.F(nn,timeWindow)))./min(data.F(nn,timeWindow));
                    sd(nn) = std(temp_trace);
                    %temp_df(nn,:) = detrend(temp_df(nn,:),0);
                    temp_trace = detrend(temp_trace,2);
                    temp_trace = temp_trace - min(temp_trace,[],'all');
                    temp_df(nn,:) = temp_trace(timeWindow);
                    % store spatial / session information for later analysis
                    temp_stats(nn,1:2) = data.stat{nn}.med;
                    temp_stats(nn,3) = session;
                    %                 trace = (temp_df(nn,:));
                    %                 if mode(trace(1:200)) > (mode(trace(201:400)) + std(trace)*2) || mode(trace(1:200)) < (mode(trace(201:400)-  std(trace)*2))
                    %                     temp_df(nn,:) = NaN;
                    %                     count = count + 1;
                    %                 end
                    %                 if mode(trace(101:300)) > (mode(trace([1:100,301:400])) + std(trace)*2) || mode(trace(101:300)) < (mode(trace([1:100,301:400])-  std(trace)*2))
                    %                     temp_df(nn,:) = NaN;
                    %                     count = count + 1;
                    %                 end
                    if sd(nn) > 0.1
                        %                     temp_df(nn,:) = NaN;
                    end
                    %p1 = ranksum(temp_df(nn,1:200),temp_df(nn,201:400));
                    %p2 = ranksum(temp_df(nn,[1:100,301:400]),temp_df(nn,101:300));
                    %if p1 < 0.001 || p2 < 0.001
                    %temp_df(nn,:) = NaN;
                    %end
                    %temp_df(nn,:) = medfilt1(temp_df(nn,:));
                    %temp_df(nn,:) = temp_df(nn,:) - min(temp_df(nn,:),[],'all');
                end
                dF{ii} = [dF{ii};temp_df];
                F{ii} = [F{ii};data.F(:,timeWindow)];
                Fneu{ii} = [Fneu{ii};data.Fneu(:,timeWindow)];
                oldDeconv{ii} = [oldDeconv{ii};data.spks];
                std_dev{ii} = [std_dev{ii};sd'];
                stats{ii} = [stats{ii};temp_stats];
                iscell{ii} = [iscell{ii};data.iscell(:,1)];
                deconv{ii} = [iscell{ii};data.spks(:,1)];
                spksNorm = data.spks(:,timeWindow);
                % normalise deconvolved data for making rastermaps later
                itiN = NaN(size(spksNorm,1),2);
                for nn = 1:size(spksNorm,1)
                    spksNorm(nn,:) = spksNorm(nn,:) / max(spksNorm(nn,:));
                    % calculate inter-spike-interval for each neuron
                    count = 0; iti = [];
                    for tIdx = 1:size(spksNorm,2)
                        if spksNorm(nn,tIdx) == 0
                            count = count + 1;
                        elseif spksNorm(nn,tIdx) > 0 && count ~= 0
                            iti = [iti;count];
                            count = 0;
                        end
                    end
                    iti = iti/params.f; % put iti in seconds
                    itiN(nn,1) = mean(iti);
                    itiN(nn,2) = std(iti);
                end
                itiAll{ii} = [itiAll{ii};itiN];
                spksNormAll{ii} = [spksNormAll{ii};spksNorm];
                subCond{ii} = [subCond{ii};ones(size(spksNorm,1),1)*file];
                condName{ii} = files(ii).name;
                subCondName{ii}{file} = secondFiles(file).name;
            end
        end
    end

    % plot inter-spike-interval histograms
    set(0,"CurrentFigure",f1);
    subplot(2,nCond,ii);
    bins = linspace(0,10,40);
    histogram(itiAll{ii}(iscell{ii}==1,1),'BinEdges',bins,'Normalization','probability','FaceColor','r','EdgeColor','none');
    hold on;
    xline(median(itiAll{ii}(iscell{ii}==1,1)),'r--');
    histogram(itiAll{ii}(iscell{ii}==0,1),'BinEdges',bins,'Normalization','probability','FaceColor','b','EdgeColor','none');
    xline(median(itiAll{ii}(iscell{ii}==0,1)),'b--');
    xlabel('Inter-spike-interval (s)');
    ylabel('Proportion of neurons');
    if ii == nCond
        legend({'Red cells','Red cells median','Non-red cells','Non-red cells median'});
    end
    title(condNames{ii});

    % plot inter-spike-interval standard deviation histograms
    subplot(2,nCond,ii+nCond);
    bins = linspace(0,10,40);
    histogram(itiAll{ii}(iscell{ii}==1,2),'BinEdges',bins,'Normalization','probability','FaceColor','r','EdgeColor','none');
    hold on;
    xline(median(itiAll{ii}(iscell{ii}==1,2)),'r--');
    histogram(itiAll{ii}(iscell{ii}==0,2),'BinEdges',bins,'Normalization','probability','FaceColor','b','EdgeColor','none');
    xline(median(itiAll{ii}(iscell{ii}==0,2)),'b--');
    xlabel('Inter-spike-interval sd');
    ylabel('Proportion of neurons');
    if ii == nCond
        legend({'Red cells','Red cells median','Non-red cells','Non-red cells median'});
    end

    % plot normalised spike rastermaps
    set(0,"CurrentFigure",f2);
    subplot(1,nCond,ii);
    meanSpks = mean(spksNormAll{ii},2);
    [~,sortIdx] = sortrows(meanSpks);
    imagesc(1:length(timeWindow),1:size(spksNormAll{ii},1),[spksNormAll{ii}(sortIdx(iscell{ii}==1),:);spksNormAll{ii}(sortIdx(iscell{ii}==0),:)]);
    yline(sum(iscell{ii}),'w--');
    title(condNames{ii});

    % plot histograms of mean DF/F
    set(0,"CurrentFigure",f3);
    subplot(3,nCond,ii);
    meanActivity = mean(deconv{ii},2);
    bins = linspace(0,max(meanActivity),40);
    histogram(meanActivity(iscell{ii}==1,1),'BinEdges',bins,'Normalization','probability','FaceColor','r','EdgeColor','none');
    hold on;
    xline(median(meanActivity(iscell{ii}==1,1)),'r--');
    histogram(meanActivity(iscell{ii}==0,1),'BinEdges',bins,'Normalization','probability','FaceColor','b','EdgeColor','none');
    xline(median(meanActivity(iscell{ii}==0,1)),'b--');
    xlabel('Mean spikes');
    ylabel('Proportion of neurons');
    if ii == nCond
        legend({'Red cells','Red cells median','Non-red cells','Non-red cells median'});
    end
    title(condNames{ii});

    subplot(3,nCond,ii+nCond);
    meanActivity = mean(spksNormAll{ii},2);
    bins = linspace(0,max(meanActivity),40);
    histogram(meanActivity(iscell{ii}==1,1),'BinEdges',bins,'Normalization','probability','FaceColor','r','EdgeColor','none');
    hold on;
    xline(median(meanActivity(iscell{ii}==1,1)),'r--');
    histogram(meanActivity(iscell{ii}==0,1),'BinEdges',bins,'Normalization','probability','FaceColor','b','EdgeColor','none');
    xline(median(meanActivity(iscell{ii}==0,1)),'b--');
    xlabel('Mean normalised spikes');
    ylabel('Proportion of neurons');
    if ii == nCond
        legend({'Red cells','Red cells median','Non-red cells','Non-red cells median'});
    end

    subplot(3,nCond,ii+nCond*2);
    meanActivity = nanmean(dF{ii},2);
    bins = linspace(0,max(meanActivity),40);
    histogram(meanActivity(iscell{ii}==1,1),'BinEdges',bins,'Normalization','probability','FaceColor','r','EdgeColor','none');
    hold on;
    xline(median(meanActivity(iscell{ii}==1,1)),'r--');
    histogram(meanActivity(iscell{ii}==0,1),'BinEdges',bins,'Normalization','probability','FaceColor','b','EdgeColor','none');
    xline(median(meanActivity(iscell{ii}==0,1)),'b--');
    xlabel('Mean DF/F');
    ylabel('Proportion of neurons');
    if ii == nCond
        legend({'Red cells','Red cells median','Non-red cells','Non-red cells median'});
    end

    % plot DF/F rastermaps
    set(0,"CurrentFigure",f4);
    subplot(1,nCond,ii);
    meanSpks = mean(dF{ii},2);
    [~,sortIdx] = sortrows(meanSpks);
    imagesc(1:length(timeWindow),1:size(dF{ii},1),[dF{ii}(sortIdx(iscell{ii}==1),:);dF{ii}(sortIdx(iscell{ii}==0),:)]);
    yline(sum(iscell{ii}),'w--');
    title(condNames{ii});

    % plot mean F bars
    set(0,"CurrentFigure",f5);
    if nCond > 2
        set(0,"CurrentFigure",f5);
        subplot(1,3,1);
        bar([mean(F{1}(iscell{1}==0,:),'all'),mean(F{1}(iscell{1}==1,:),'all');...
            mean(F{2}(iscell{2}==0,:),'all'),mean(F{2}(iscell{2}==1,:),'all');...
            mean(F{3}(iscell{3}==0,:),'all'),mean(F{3}(iscell{3}==1,:),'all')]);
        xticklabels(condNames);
        title('Raw F');
        subplot(1,3,2);
        bar([mean(Fneu{1}(iscell{1}==0,:),'all'),mean(Fneu{1}(iscell{1}==1,:),'all');...
            mean(Fneu{2}(iscell{2}==0,:),'all'),mean(Fneu{2}(iscell{2}==1,:),'all');...
            mean(Fneu{3}(iscell{3}==0,:),'all'),mean(Fneu{3}(iscell{3}==1,:),'all')]);
        xticklabels(condNames);
        title('Fneu');
        subplot(1,3,3);
        bar([nanmean(dF{1}(iscell{1}==0,:),'all'),nanmean(dF{1}(iscell{1}==1,:),'all');...
            nanmean(dF{2}(iscell{2}==0,:),'all'),nanmean(dF{2}(iscell{2}==1,:),'all');...
            nanmean(dF{3}(iscell{3}==0,:),'all'),nanmean(dF{3}(iscell{3}==1,:),'all')]);
        xticklabels(condNames);
        title('DF/F');
    elseif nCond == 2
        subplot(1,3,1);
        bar([mean(F{1}(iscell{1}==0,:),'all'),mean(F{1}(iscell{1}==1,:),'all');...
            mean(F{2}(iscell{2}==0,:),'all'),mean(F{2}(iscell{2}==1,:),'all')]);
        xticklabels(condNames);
        title('Raw F');
        subplot(1,3,2);
        bar([mean(Fneu{1}(iscell{1}==0,:),'all'),mean(Fneu{1}(iscell{1}==1,:),'all');...
            mean(Fneu{2}(iscell{2}==0,:),'all'),mean(Fneu{2}(iscell{2}==1,:),'all')]);
        xticklabels(condNames);
        title('Fneu');
        subplot(1,3,3);
        bar([nanmean(dF{1}(iscell{1}==0,:),'all'),nanmean(dF{1}(iscell{1}==1,:),'all');...
            nanmean(dF{2}(iscell{2}==0,:),'all'),nanmean(dF{2}(iscell{2}==1,:),'all')]);
    end

    % plot example 20 cells from each condition
    set(0,"CurrentFigure",f6);
    pltIdx = 1;
    cells = find(iscell{ii}==0);
    cells = randsample(cells,20);
    for pp = 1:20
        subplot(20,nCond*2,(pltIdx*nCond*2)-((-2*ii)+(nCond*2)+1));
        plot(timeWindow,dF{ii}(cells(pp),:),'k');
        set(gca,'xtick',[]);
        ylabel(sprintf('Neuron %d',cells(pp)));
        pltIdx = pltIdx + 1;
    end
    pltIdx = 1;
    cells = find(iscell{ii}==1);
    cells = randsample(cells,20);
    for pp = 1:20
        subplot(20,nCond*2,(pltIdx*nCond*2)-((-2*ii)+(nCond*2)));
        plot(timeWindow,dF{ii}(cells(pp),:),'r');
        set(gca,'xtick',[]);
        ylabel(sprintf('Neuron %d',cells(pp)));
        pltIdx = pltIdx + 1;
    end

    % plot all the red cells
    set(0,"CurrentFigure",f7);
    subplot(1,nCond,ii);
    redData = dF{ii}(iscell{ii}==1,:);
    for nn = 1:size(redData,1)
        plot(redData(nn,:)+nn/2); hold on;
    end
    ylim([0 (size(redData,1)/2)+1])

    set(0,"CurrentFigure",f8);
    subplot(1,3,ii);
    bins = linspace(0,max(std_dev{ii},[],'all'),40);
    histogram(std_dev{ii}(iscell{ii}==1),'BinEdges',bins,'Normalization','probability','FaceColor','r','EdgeColor','none');
    hold on;
    xline(median(std_dev{ii}(iscell{ii}==1)),'r--');
    histogram(std_dev{ii}(iscell{ii}==0),'BinEdges',bins,'Normalization','probability','FaceColor','b','EdgeColor','none');
    xline(median(std_dev{ii}(iscell{ii}==0)),'b--');
    xlabel('SD');
    ylabel('Proportion of neurons');
    if ii == nCond
        legend({'Red cells','Red cells median','Non-red cells','Non-red cells median'});
    end
    title(condNames{ii});
    xlim([0 0.4]);
    
    if size(dF{ii},1) < 1000
        fprintf('\nProcessing neuron %3.0f of %d...',001,size(dF{ii},1));
    else
        fprintf('\nProcessing neuron %4.0f of %d...',0001,size(dF{ii},1));
    end
    for nn = 1:size(dF{ii},1)
        try
            spiking = cont_ca_sampler(dF{ii}(nn,:),params);
            if iscell{ii}(nn) == 1
                a = 1;
            end
            if any(nn==[6,22,65,86,95,100])
                a= 1;
            end
            newDeconv{ii}.spkAmplitude(nn,:) = spiking.Am';
            newDeconv{ii}.spkRate(nn) = mode(spiking.ld);
            sN = NaN(length(spiking.ss),1); 
            for tt = 1:length(spiking.ss)
                sN(tt) = length(spiking.ss{tt});
            end
            idxs = find(sN==mode(sN));
            spikeTimes = NaN(length(idxs),mode(sN));
            for tt = 1:mode(sN)
                for idx = 1:length(idxs)
                    spikeTimes(idx,tt) = spiking.ss{idxs(idx)}(tt);
                end
            end
            newDeconv{ii}.spkTimes{nn} = mean(spikeTimes,1);
            newDeconv{ii}.spkN(nn) = mode(spiking.ns);
            newDeconv{ii}.spkVariation(nn) = max(spiking.ns) - min(spiking.ns);
            newDeconv{ii}.predTrace(nn,:) = predicted_calcium_trace(spiking,dF{ii}(nn,:));
        catch

            newDeconv{ii}.spkAmplitude(nn,:) = NaN;
            newDeconv{ii}.spkRate(nn) = NaN;
            newDeconv{ii}.spkN(nn) = NaN;
            newDeconv{ii}.spkTimes{nn} = NaN;
            newDeconv{ii}.spkVariation(nn) = NaN;
            newDeconv{ii}.predTrace(nn,:) = NaN;
        end
        if size(dF{ii},1) < 1000
            fprintf('\b\b\b\b\b\b\b\b\b\b\b\b\b%3.0f of %d...',nn,size(dF{ii},1));
        else
            fprintf('\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b%4.0f of %d...',nn,size(dF{ii},1));
        end
    end
    newDeconv{ii}.iscell = iscell{ii};
    newDeconv{ii}.dF = dF{ii};
    newDeconv{ii}.stats = stats{ii};
    newDeconv{ii}.subCond = subCond{ii};
    newDeconv{ii}.condName = condName{ii};
    newDeconv{ii}.subCondName = subCondName{ii};
    newDeconv{ii}.oldDeconv = oldDeconv{ii};
    fprintf('done!');






end



end





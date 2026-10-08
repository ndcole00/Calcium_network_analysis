function plot_all_cells_condition(deconv,options)

arguments
    deconv cell
    options.normalise logical = 1
end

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

for ii = 1:nCond
        figure('Name',sprintf('%s',condNames{ii}));
        subplot(1,2,1);
        data = deconv{ii}.predTrace(deconv{ii}.iscell==1,:);
        matrix = NaN(sum(newSessList{ii}==ss),size(deconv{ii}.predTrace,2));
        for nn = 1:size(data,1)
            hold on;
                if options.normalise
                    yData = deconv{ii}.predTrace(nn,:)/max(deconv{ii}.predTrace(nn,:));
                else
                    yData  = deconv{ii}.predTrace(nn,:);
                end

                    plot(1:size(deconv{ii}.predTrace,2),yData+nn,'k','LineWidth',1);
                matrix(nn,:) = deconv{ii}.predTrace(nn,:);
        end
        ylim([0.5 nn+0.5])
        title('Normalised predicted Ca trace');
        subplot(1,2,2);
        imagesc(1:nn,1:size(deconv{ii}.predTrace,2),flipud(matrix));
        ylabel('Neurons'); xlabel('Frames');
        title('Un-normalised predicted Ca trace');
end
%% For repackaging data to fit format expected by CalNetExploreR
% Puts relevant data into two structures (time-series data and
% position/red cell labelling information) to be read better in R

function output = format_for_calnetexp(deconv,options)

arguments
    deconv cell
    options.normalise logical = 0
    options.redCellOnly logical = 1
end

nCond = length(deconv);

for ii = 1:nCond

    if options.normalise
        for nn = 1:size(deconv{ii}.predTrace,1)
            deconv{ii}.predTrace(nn,:) = deconv{ii}.predTrace(nn,:) / max(deconv{ii}.predTrace(nn,:));
        end
    end

    sessIdx = 0;

    nSubCond = length(unique(deconv{ii}.subCond));
    for sc = 1:nSubCond
        nSessions = length(unique(deconv{ii}.stats(deconv{ii}.subCond==sc,3)));

        for ss = 1:nSessions
            sessIdx = sessIdx + 1;
            % exclude strange sessions - H9
            %             if ii == 1
            %                 if any(sessIdx==[7,9,10,13,16])
            %                     continue
            %                 end
            %             elseif ii == 2
            %                 if any(sessIdx==[7,8,9,10,11])
            %                     continue
            %                 end
            %             end
            if options.redCellOnly
            dF = deconv{ii}.dF(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc&deconv{ii}.iscell==1,:);
            predCa = deconv{ii}.predTrace(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc&deconv{ii}.iscell==1,:);
            cellInfo = deconv{ii}.stats(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc&deconv{ii}.iscell==1,:);
             Label = deconv{ii}.iscell(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc&deconv{ii}.iscell==1);
             subCond = deconv{ii}.subCond(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc&deconv{ii}.iscell==1);
            else
            dF = deconv{ii}.dF(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc,:);
            predCa = deconv{ii}.predTrace(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc,:);
            cellInfo = deconv{ii}.stats(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc,:);
            Label = deconv{ii}.iscell(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc);
             subCond = deconv{ii}.subCond(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc);
            end
            X = cellInfo(:,1);
            Y = cellInfo(:,2);
            Cell_ID = 1:size(cellInfo,1);
           
            
            cellInfo = table(X,Y,Cell_ID',Label,subCond);
            if ~isempty(dF)
                writematrix(dF,sprintf('DF_cond%d_subcond%d_session%d.csv',ii,sc,ss));
                writematrix(predCa,sprintf('PredCa_cond%d_subcond%d_session%d.csv',ii,sc,ss));
                writetable(cellInfo,sprintf('cellInfo_cond%d_subcond%d_session%d.csv',ii,sc,ss));
            end
        end
    end
    dF = deconv{ii}.dF(~isnan(deconv{ii}.spkRate),:);
    predCa = deconv{ii}.predTrace(~isnan(deconv{ii}.spkRate),:);
    cellInfo = deconv{ii}.stats(~isnan(deconv{ii}.spkRate),:);
    X = cellInfo(:,1);
    Y = cellInfo(:,2);
    Cell_ID = 1:size(cellInfo,1);
    Label = deconv{ii}.iscell(~isnan(deconv{ii}.spkRate));
    subCond = deconv{ii}.subCond(~isnan(deconv{ii}.spkRate));
    cellInfo = table(X,Y,Cell_ID',Label,subCond);
    writematrix(dF,sprintf('DF_cond%d_session_allCells.csv',ii));
    writematrix(predCa,sprintf('PredCa_cond%d_session_allCells.csv',ii));
    writetable(cellInfo,sprintf('cellInfo_cond%d_session_allCells.csv',ii));
end

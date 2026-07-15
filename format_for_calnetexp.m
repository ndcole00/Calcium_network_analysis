%% For repackaging data to fit format expected by CalNetExploreR
% Puts relevant data into two structures (time-series data and
% position/red cell labelling information) to be read better in R

function output = format_for_calnetexp(deconv)

arguments
    deconv cell
end

nCond = length(deconv);

for ii = 1:nCond

    nSubCond = length(unique(deconv{ii}.subCond));
    for sc = 1:nSubCond
        nSessions = length(unique(deconv{ii}.stats(deconv{ii}.subCond==sc,3)));
        for ss = 1:nSessions
            dF = deconv{ii}.dF(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc,:);
            predCa = deconv{ii}.predTrace(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc,:);
            cellInfo = deconv{ii}.stats(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc,:);
            X = cellInfo(:,1);
            Y = cellInfo(:,2);
            Cell_ID = 1:size(cellInfo,1);
            Label = deconv{ii}.iscell(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc);
            subCond = deconv{ii}.subCond(deconv{ii}.stats(:,3)==ss&~isnan(deconv{ii}.spkRate')&deconv{ii}.subCond==sc);
            cellInfo = table(X,Y,Cell_ID',Label,subCond);
            writematrix(dF,sprintf('DF_cond%d_subcond%d_session%d.csv',ii,sc,ss));
            writematrix(predCa,sprintf('PredCa_cond%d_subcond%d_session%d.csv',ii,sc,ss));
            writetable(cellInfo,sprintf('cellInfo_cond%d_subcond%d_session%d.csv',ii,sc,ss));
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

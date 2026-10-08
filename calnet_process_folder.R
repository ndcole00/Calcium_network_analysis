# Load the package

library(CalNetExploreR)
library(ggpubr)

dataFolder <- 'D:\\Fatemeh\\H9_analysis\\Timepoints_100-580_cropped\\'
files <- list.files(dataFolder,pattern="cellInfo")
colNames = c("top5pc_variance","top1pc_variance","clustering_coefficient","global_efficiency","total_connections_labeled_to_unlabeled","total_possible_connections_labeled_to_unlabeled",
             "proportion_labeled_to_unlabeled","total_connections_labeled_to_labeled","total_possible_connections_labeled_to_labeled","proportion_labeled_to_labeled","sd_event_frequency_per_min",
             "mean_event_frequency_per_min","condition_ID","session_ID")

collectedResults = data.frame(matrix(nrow=length(files),ncol=length(colNames)))
colnames(collectedResults) = colNames
redCells = FALSE

frame_rate <- 1.6666666
correlation_threshold <- 0.3
count <- 1

for (ii in 1:length(files)){
  
  coordinates <- read.csv(sprintf('%s\\%s',dataFolder,files[ii]))
  filename <- strsplit(files[ii],"_")
  
  if (length(filename[[1]]) < 5){
  calcium_matrix <- read.csv(sprintf('%sPredCa_%s_%s_%s',dataFolder,filename[[1]][2],filename[[1]][3],filename[[1]][4]),skip=0,header=FALSE)
  #calcium_matrix <- read.csv(sprintf('%sDF_%s_%s_%s',dataFolder,filename[[1]][2],filename[[1]][3],filename[[1]][4]),skip=0,header=FALSE)
  condN = as.numeric(substr(files[ii],14,14))
  subN = as.numeric(substr(files[ii],23,23))
  sessN = as.numeric(substr(files[ii],32,32))
  if (!is.na(subN) & !is.na(sessN)){
  colnames(coordinates)[3] <- "Cell"
  coordinates$Label[coordinates$Label==0] = "FALSE"
  coordinates$Label[coordinates$Label==1] = "TRUE"

#calcium_matrix <- calcium_matrix[,100:401]

  # Run the full analysis pipeline
  results <- pipeline(
    calcium_matrix = calcium_matrix,
    coordinates = coordinates,
    dendrogram = TRUE,
    correlation_threshold = correlation_threshold,
    frame_rate = frame_rate,
    lag.max = 1,
    big_community_min_members = 5,
    cell_labels="TRUE",
    samplename = "example_sample"
  )
  ggsave(plot=results$network_plot,file=sprintf('%snetwork_plot_cond%d_subCond%d_sess%d.svg',dataFolder,condN,subN,sessN))
  pca_result <- pca(calcium_matrix = results$normalized_matrix, binarize = TRUE, plot = TRUE)
  ggsave(plot=pca_result,file=sprintf('%spca_plot_cond%d_subCond%d_sess%d.svg',dataFolder,condN,subN,sessN))
  
  
  
  collectedResults$top5pc_variance[count] <- results$top5pc_variance
  collectedResults$top1pc_variance[count] <- pca_result@data$eig[1]
  collectedResults$clustering_coefficient[count] <- results$clustering_coefficient
  collectedResults$global_efficiency[count] <- results$global_efficiency
  collectedResults$total_connections_labeled_to_unlabeled[count] <- results$total_connections_labeled_to_unlabeled
  collectedResults$proportion_labeled_to_unlabeled[count] <- results$proportion_labeled_to_unlabeled
  collectedResults$total_connections_labeled_to_labeled[count] <- results$total_connections_labeled_to_labeled
  collectedResults$total_possible_connections_labeled_to_labeled[count] <- results$total_possible_connections_labeled_to_labeled
  collectedResults$proportion_labeled_to_labeled[count] <- results$proportion_labeled_to_labeled
  collectedResults$sd_event_frequency_per_min[count] <- sd(results$event_frequency_per_min)
  collectedResults$mean_event_frequency_per_min[count] <- results$mean_event_frequency_per_min
  collectedResults$total_possible_connections_labeled_to_unlabeled[count] <- results$total_possible_connections_labeled_to_unlabeled
  collectedResults$condition_ID[count] <- condN
  collectedResults$session_ID[count] <- sessN
  collectedResults$subCondition_ID[count] <- subN
  
  
  connections = numeric()
  for (nn in 1:length(results$network)){
    connections[nn] = length(results$network[[nn]][[1]])
  }
  
  collectedResults$nonredConnectivity[count] <- sum(connections[coordinates$Label=="FALSE"]) / ((sum(coordinates$Label=="FALSE")*nrow(coordinates))-sum(coordinates$Label=="FALSE"))
  collectedResults$redConnectivity[count] <- sum(connections[coordinates$Label=="TRUE"]) / ((sum(coordinates$Label=="TRUE")*nrow(coordinates))-sum(coordinates$Label=="TRUE"))
  collectedResults$overallConnectivity[count] <- sum(connections) / (nrow(coordinates)^2 - nrow(coordinates))
  
  count = count + 1
  }
  }
}

collectedResults$top4pc_diff <- collectedResults$top5pc_variance - collectedResults$top1pc_variance
write.csv(file=sprintf('%s\\collectedResults.csv',dataFolder),collectedResults)

if (length(unique(collectedResults$condition_ID))==3){
compare_conds <- list(c(1,2),c(2,3),c(1,3))
}else{
compare_conds <- list(c(1,2))}

condLabels = c("3R","4R","Control")
#condLabels = c("3.5M","6M")
collectedResults <- subset(collectedResults,!is.na(session_ID))

ggboxplot(collectedResults, x="condition_ID",y='top5pc_variance',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds) # Add pairwise comparisons p-value

ggboxplot(collectedResults, x="condition_ID",y='top1pc_variance',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='clustering_coefficient',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='global_efficiency',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='proportion_labeled_to_labeled',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='mean_event_frequency_per_min',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='sd_event_frequency_per_min',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='top4pc_diff',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='nonredConnectivity',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='redConnectivity',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='overallConnectivity',
          color = "condition_ID" , palette = "jco", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='proportion_labeled_to_labeled',
          color = "condition_ID" , palette = "jco", facet.by = "subCondition_ID", add=c("mean_se","jitter")) +
  scale_x_discrete(labels = condLabels) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='mean_event_frequency_per_min',
          color = "condition_ID" , palette = "jco", facet.by = "subCondition_ID", add=c("mean_se","jitter")) +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(collectedResults, x="condition_ID",y='sd_event_frequency_per_min',
          color = "condition_ID" , palette = "jco", facet.by = "subCondition_ID", add=c("mean_se","jitter")) +
  stat_compare_means(comparisons = compare_conds)

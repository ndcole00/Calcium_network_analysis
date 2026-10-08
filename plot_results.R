library(ggpubr)

collectedResults <- read.csv('D:\\Fatemeh\\H9_analysis\\Timepoints_100-580_cropped\\collectedResults.csv')
connectivity <- read.csv('D:\\Fatemeh\\H9_analysis\\Timepoints_100-580_cropped\\connectivity_results.csv')

connectivity$condition[connectivity$condition==1] <- "3R"
connectivity$condition[connectivity$condition==2] <- "4R"
connectivity$condition[connectivity$condition==3] <- "Control"
connectivity$redCell[connectivity$redCell==0] <- "Non-red"
connectivity$redCell[connectivity$redCell==1] <- "Red"

compare_conds <- list(c(1,2),c(2,3),c(1,3))
#compare_conds <- list(c(1,2))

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

ggboxplot(connectivity, x="condition",y='spkRate',
          facet.by = "redCell", palette = "jco") +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(connectivity, x="condition",y='connectivity_Ca',
          facet.by = "redCell", palette = "jco") +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(connectivity, x="condition",y='connectivity_DF',
          facet.by = "redCell", palette = "jco") +
  stat_compare_means(comparisons = compare_conds)

compare_conds <- list(c(1,2))

ggboxplot(connectivity, x="redCell",y='spkRate',
          facet.by = "condition", palette = "jco") +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(connectivity, x="redCell",y='connectivity_Ca',
          facet.by = "condition", palette = "jco") +
  stat_compare_means(comparisons = compare_conds)

ggboxplot(connectivity, x="redCell",y='connectivity_DF',
          facet.by = "condition", palette = "jco") +
  stat_compare_means(comparisons = compare_conds)
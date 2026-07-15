# Load the package

library(CalNetExploreR)

calcium_matrix <- as.matrix(read.csv("D:\\Fatemeh\\Exported_data\\tWindow_100_401\\PredCa_cond1_session1.csv",skip=0,header=FALSE))
coordinates <- read.csv("D:\\Fatemeh\\Exported_data\\tWindow_100_401\\cellinfo_cond1_session1.csv")
colnames(coordinates)[3] <- "Cell"
coordinates$Label[coordinates$Label==0] = "FALSE"
coordinates$Label[coordinates$Label==1] = "TRUE"
frame_rate <- 1.6666666
correlation_threshold <- 0.5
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
  #cell_labels="TRUE",
  samplename = "example_sample"
)

# Access the results
print(results$population_activity_plot)  # View population activity plot
print(results$network_plot)             # View network plot
print(results$degree_plot)              # View degree distribution plot


# Population Activity Plot with a dendrogram
population_plot <- population_activity(binarized_calcium_matrix = results$binarized_matrix, binarize = TRUE, dendrogram = FALSE)
print(population_plot)

# PCA Analysis with a scree plot
pca_result <- pca(calcium_matrix = results$normalized_matrix, binarize = FALSE, plot = TRUE)
print(pca_result)

# Create a network from the binarized matrix
network <- make_network(binarized_calcium_matrix = results$binarized_matrix, lag.max = 1, correlation_threshold = correlation_threshold)

# Plot the network with community labels
network_plot <- plot_network(graph = network, coordinates = coordinates, label = "communities", correlation_threshold = correlation_threshold)
print(network_plot)

# Degree Distribution Plot
degree_plot <- degrees(graph = network, plot = TRUE)
print(degree_plot)

# Power Spectral Density Analysis Plot
psd_plot <- PSD.plt(calcium_matrix = results$normalized_matrix, binarize = TRUE, frame_rate = frame_rate)
print(psd_plot)

# Calculate events per minute
events_per_min_results <- events_per_min(binarized_calcium_matrix = results$binarized_matrix,frame_rate = frame_rate, mean_all = TRUE)
print(events_per_min_results)


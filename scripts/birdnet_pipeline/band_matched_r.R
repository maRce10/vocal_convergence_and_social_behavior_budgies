# Band-matched comparison (0.5-8 kHz): BirdNET (band-limited) and spectral features.
# For each space: parallel analysis, UMAP 2D at k = 10, 15, 30, Louvain Q, silhouette.
# Shuffled-data control at k = 15 (PCs shuffled per column, then the same pipeline).
work <- Sys.getenv("BIRDNET_WORK", "birdnet_work")  # relative to the project root
suppressMessages({library(FNN); library(igraph); library(uwot); library(cluster)})
N_PERM <- 20; PERC <- 0.95; SUB <- 10000
set.seed(1)
parallel_eig <- function(Xs) {
  obs <- prcomp(Xs, center = FALSE, scale. = FALSE)$sdev^2
  null <- matrix(0, N_PERM, length(obs))
  for (r in seq_len(N_PERM)) null[r, ] <- prcomp(apply(Xs, 2, sample), center = FALSE, scale. = FALSE)$sdev^2
  list(obs = obs, thr = apply(null, 2, quantile, probs = PERC))
}
keep_n <- function(obs, thr) { k <- 0; for (i in seq_along(obs)) { if (obs[i] > thr[i]) k <- i else break }; k }
knn_graph <- function(X, K) {
  nn <- get.knn(X, k = K)$nn.index
  simplify(graph_from_edgelist(cbind(rep(seq_len(nrow(X)), K), as.vector(nn)), directed = FALSE))
}
score <- function(X, K) {
  G <- knn_graph(X, K); cl <- cluster_louvain(G); lab <- membership(cl)
  sub <- sample(nrow(X), min(SUB, nrow(X)))
  c(Q = modularity(cl), communities = max(lab), silhouette = mean(silhouette(lab[sub], dist(X[sub, ]))[, "sil_width"]))
}
run_space <- function(X, name) {
  Xs <- scale(X)
  pe <- parallel_eig(Xs)
  n <- keep_n(pe$obs, pe$thr)
  cat(name, "PCs kept:", n, "\n", flush = TRUE)
  eig <- data.frame(space = name, PC = seq_along(pe$obs), eigenvalue = pe$obs, threshold = pe$thr,
                    share = pe$obs / sum(pe$obs))
  Z <- prcomp(Xs, center = FALSE, scale. = FALSE)$x[, seq_len(n), drop = FALSE]
  res <- list(); eig_out <- eig; coords <- NULL
  res[[length(res) + 1]] <- data.frame(space = name, k = NA, rep = "PCs", t(score(Z, 15)))
  for (K in c(10, 15, 30)) {
    U <- umap(Z, n_neighbors = K, n_components = 2, min_dist = 0, seed = 1)
    s <- score(U, K)
    res[[length(res) + 1]] <- data.frame(space = name, k = K, rep = "UMAP", t(s))
    if (K == 15) coords <- U
    cat(name, "k =", K, ":", round(s, 3), "\n", flush = TRUE)
  }
  # shuffled-data control at k = 15
  Zn <- apply(Z, 2, sample)
  nullres <- rbind(
    data.frame(space = name, rep = "PCs (shuffled)", t(score(Zn, 15))),
    data.frame(space = name, rep = "UMAP (shuffled)", t(score(umap(Zn, n_neighbors = 15, n_components = 2, min_dist = 0, seed = 1), 15))))
  list(results = do.call(rbind, res), null = nullres, eig = eig_out, coords = coords)
}

# spectral features (same band, window and overlap as MFCC)
sp <- readRDS(file.path(work, "spectro_analysis.RDS"))
Xs_sp <- as.matrix(sp[, sapply(sp, is.numeric) & names(sp) != "selec"])
Xs_sp <- Xs_sp[, apply(Xs_sp, 2, function(x) sd(x) > 0), drop = FALSE]
out_sp <- run_space(Xs_sp, "Spectral")

# BirdNET, band-limited to 0.5-8 kHz
n <- 49573
X_bp <- matrix(readBin(file.path(work, "birdnet_bp.f32"), "numeric", n = n * 1024, size = 4), nrow = n, byrow = TRUE)
out_bp <- run_space(X_bp, "BirdNET")

res <- rbind(out_sp$results, out_bp$results)
nul <- rbind(out_sp$null, out_bp$null)
eig <- rbind(out_sp$eig, out_bp$eig)
write.csv(res, file.path(work, "band_matched_results.csv"), row.names = FALSE)
write.csv(nul, file.path(work, "band_matched_null.csv"), row.names = FALSE)
write.csv(eig, file.path(work, "band_matched_eigen.csv"), row.names = FALSE)
meta <- read.csv(file.path(work, "mfcc_features.csv"))[, c("ID", "group", "block")]
write.csv(rbind(cbind(space = "Spectral", meta, UMAP1 = out_sp$coords[, 1], UMAP2 = out_sp$coords[, 2]),
                cbind(space = "BirdNET", meta, UMAP1 = out_bp$coords[, 1], UMAP2 = out_bp$coords[, 2])),
          file.path(work, "band_matched_umap_k15.csv"), row.names = FALSE)
print(res); print(nul)
cat("done\n")

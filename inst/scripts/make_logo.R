#!/usr/bin/env Rscript
# Reproducible generator for man/figures/logo.svg and man/figures/logo.png.
# Partitions the unit hemisphere S^2 under a spherical Gaussian cosine kernel
# with uniform seam erosion and high-contrast planar graph coloring, framed in
# a Bioconductor-styled pointy-top hexagon (1024 x 1182 px).

out_dir <- file.path("man", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pal_bioc <- c(
    bioc_cyan  = "#00B4D8",
    bioc_green = "#8AC926",
    coral      = "#F25F5C",
    amber      = "#FFCA3A",
    cobalt     = "#3A86FF",
    violet     = "#9B5DE5",
    tangerine  = "#FF8811",
    magenta    = "#EC4899",
    emerald    = "#10B981"
)

col_rgb <- t(grDevices::col2rgb(pal_bioc)) / 255
n_pal <- nrow(col_rgb)
hue_dist <- as.matrix(stats::dist(col_rgb))

set.seed(202608)
N_sub <- 155L
idx <- seq_len(N_sub)
ang <- idx * 2.39996323
z_s <- 1.0 - (idx - 0.5) / N_sub * 1.05
r_xy <- sqrt(pmax(0, 1 - z_s^2))
S_pts <- cbind(r_xy * cos(ang), r_xy * sin(ang), z_s)

for (it in seq_len(50L)) {
    dots <- tcrossprod(S_pts)
    diag(dots) <- -1
    close_mask <- dots > cos(0.21)
    if (any(close_mask)) {
        for (i in seq_len(N_sub)) {
            nbrs <- which(close_mask[i, ])
            if (length(nbrs) > 0L) {
                w <- (dots[i, nbrs] - cos(0.21))
                push <- colSums(sweep(-S_pts[nbrs, , drop = FALSE], 1L, w, "*")) +
                    length(nbrs) * mean(w) * S_pts[i, ]
                v <- S_pts[i, ] + 0.18 * push
                if (v[3L] < -0.05) v[3L] <- -0.05
                S_pts[i, ] <- v / sqrt(sum(v^2))
            }
        }
    }
}

set.seed(202619)
K <- 14L
S_jit <- S_pts + matrix(stats::rnorm(N_sub * 3L, 0, 0.055), N_sub, 3L)
hc <- stats::hclust(stats::dist(S_jit), method = "ward.D2")
sub_cl <- stats::cutree(hc, k = K)
sub_w <- stats::runif(N_sub, 0.75, 1.35)

R_disk <- 326
G_N <- 720L
grid_seq <- seq(-350, 350, length.out = G_N)
step_g <- grid_seq[2L] - grid_seq[1L]
gx <- matrix(rep(grid_seq, times = G_N), G_N, G_N)
gy <- matrix(rep(grid_seq, each = G_N), G_N, G_N)

in_disk <- (gx^2 + gy^2) <= (R_disk^2)
nx <- gx / R_disk
ny <- gy / R_disk
nz <- sqrt(pmax(0, 1 - nx^2 - ny^2))

sigma_sph <- 0.105
valid_cells <- which(in_disk)
N_mat <- cbind(nx[valid_cells], ny[valid_cells], nz[valid_cells])
kern_val <- exp(-(1.0 - tcrossprod(N_mat, S_pts)) / (sigma_sph^2))

score_by_k <- matrix(0, nrow = length(valid_cells), ncol = K)
for (k in seq_len(K)) {
    idx_k <- which(sub_cl == k)
    score_by_k[, k] <- as.vector(kern_val[, idx_k, drop = FALSE] %*% sub_w[idx_k])
}
raw_lbl <- max.col(score_by_k, ties.method = "first")
tiny_k <- which(tabulate(raw_lbl, nbins = K) < 2600L)
if (length(tiny_k) > 0L) score_by_k[, tiny_k] <- -1
label_vec <- as.integer(factor(max.col(score_by_k, ties.method = "first")))
K <- max(label_vec)

label_mat <- matrix(0L, G_N, G_N)
label_mat[valid_cells] <- label_vec

set.seed(42)
adj <- matrix(FALSE, K, K)
shifts <- expand.grid(dx = c(-16L, -8L, 0L, 8L, 16L), dy = c(-16L, -8L, 0L, 8L, 16L))
shifts <- shifts[!(shifts$dx == 0L & shifts$dy == 0L), ]
valid_arr <- which(in_disk, arr.ind = TRUE)
for (s in seq_len(nrow(shifts))) {
    r2 <- valid_arr[, 1L] + shifts$dx[s]
    c2 <- valid_arr[, 2L] + shifts$dy[s]
    keep <- r2 >= 1L & r2 <= G_N & c2 >= 1L & c2 <= G_N
    idx1 <- valid_arr[keep, , drop = FALSE]
    idx2 <- cbind(r2[keep], c2[keep])
    l1 <- label_mat[idx1]
    l2 <- label_mat[idx2]
    ok_pair <- l1 > 0L & l2 > 0L & l1 != l2
    if (any(ok_pair)) {
        pairs <- unique(cbind(l1[ok_pair], l2[ok_pair]))
        adj[pairs] <- TRUE
        adj[pairs[, c(2L, 1L), drop = FALSE]] <- TRUE
    }
}

cent_x <- vapply(seq_len(K), function(k) mean(gx[label_mat == k]), numeric(1L))
cent_y <- vapply(seq_len(K), function(k) mean(gy[label_mat == k]), numeric(1L))
cent_dist <- as.matrix(stats::dist(cbind(cent_x, cent_y)))

best_coloring <- NULL
best_score <- -1e9
for (trial in seq_len(6000L)) {
    col_assign <- integer(K)
    ord <- if (trial %% 2L == 0L) {
        order(rowSums(adj) + stats::runif(K, 0, 0.5), decreasing = TRUE)
    } else {
        sample(K)
    }
    ok <- TRUE
    for (u in ord) {
        nbr_cols <- col_assign[which(adj[u, ])]
        nbr_cols <- nbr_cols[nbr_cols > 0L]
        near_cols <- col_assign[which(cent_dist[u, ] < 410)]
        near_cols <- near_cols[near_cols > 0L]
        tab_c <- tabulate(col_assign, nbins = n_pal)
        cands <- which(tab_c < 2L & !(seq_len(n_pal) %in% unique(c(nbr_cols, near_cols))))
        if (length(cands) == 0L) cands <- which(tab_c < 2L & !(seq_len(n_pal) %in% nbr_cols))
        if (length(cands) == 0L) cands <- setdiff(seq_len(n_pal), nbr_cols)
        if (length(cands) == 0L) { ok <- FALSE; break }
        if (length(nbr_cols) == 0L) {
            col_assign[u] <- sample(cands, 1L)
        } else {
            min_d <- vapply(cands, function(cc) min(hue_dist[cc, nbr_cols]), numeric(1L))
            col_assign[u] <- cands[which.max(min_d + stats::runif(length(cands), 0, 0.04))]
        }
    }
    if (!ok) next
    edge_idx <- which(adj & upper.tri(adj), arr.ind = TRUE)
    edge_dists <- apply(edge_idx, 1L, function(e) hue_dist[col_assign[e[1L]], col_assign[e[2L]]])
    same_pairs <- which(outer(col_assign, col_assign, "==") & upper.tri(cent_dist), arr.ind = TRUE)
    min_same_sep <- if (nrow(same_pairs) > 0L) min(cent_dist[same_pairs]) else 700
    sc <- min(edge_dists) * 100 + mean(edge_dists) * 15 + (min_same_sep / 100) * 10
    if (sc > best_score) {
        best_score <- sc
        best_coloring <- col_assign
    }
}

r_erode_px <- 4.8
r_cells <- ceiling(r_erode_px / step_g)
disk_offsets <- expand.grid(di = -r_cells:r_cells, dj = -r_cells:r_cells)
disk_offsets <- disk_offsets[(disk_offsets$di * step_g)^2 + (disk_offsets$dj * step_g)^2 <= r_erode_px^2, ]

is_seam <- matrix(FALSE, G_N, G_N)
for (s in seq_len(nrow(disk_offsets))) {
    r_src <- pmin(pmax(1L, seq_len(G_N) + disk_offsets$di[s]), G_N)
    c_src <- pmin(pmax(1L, seq_len(G_N) + disk_offsets$dj[s]), G_N)
    is_seam <- is_seam | (label_mat[r_src, c_src] != label_mat)
}
eroded_label <- label_mat
eroded_label[is_seam] <- 0L

idx_g <- seq_len(G_N)
G_round <- exp(-outer(idx_g, idx_g, "-")^2 / (2 * 4.8^2))
G_round <- G_round / rowSums(G_round)

cx0 <- 512
cy0 <- 666
sc <- 0.92
paths <- vector("list", K)
for (k in seq_len(K)) {
    Ik <- matrix(as.numeric(eroded_label == k), G_N, G_N)
    if (sum(Ik) < 20) next
    Ik_sm <- G_round %*% Ik %*% G_round
    clines <- grDevices::contourLines(grid_seq, grid_seq, Ik_sm, levels = 0.46)
    d_parts <- character()
    for (cl in clines) {
        if (length(cl$x) < 6L) next
        keep_v <- seq(1L, length(cl$x), by = 2L)
        xs <- cx0 + cl$x[keep_v] * sc
        ys <- cy0 - cl$y[keep_v] * sc
        d_parts <- c(d_parts, paste0(
            sprintf("M %.1f %.1f ", xs[1L], ys[1L]),
            paste(sprintf("L %.1f %.1f", xs[-1L], ys[-1L]), collapse = " "),
            " Z"
        ))
    }
    paths[[k]] <- paste(d_parts, collapse = " ")
}

hex_pts_str <- function(cx, cy, r) {
    angs <- (-90 + 60 * (0:5)) * pi / 180
    paste(sprintf("%.2f,%.2f", cx + r * cos(angs), cy + r * sin(angs)), collapse = " ")
}

W <- 1024L
H <- 1182L
R_vis <- (R_disk + 2.5) * sc

svg_lines <- c(
    sprintf('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d">', W, H, W, H),
    sprintf('  <polygon points="%s" fill="#0092AC"/>', hex_pts_str(512, 591, 591)),
    sprintf('  <polygon points="%s" fill="#0D2233"/>', hex_pts_str(512, 591, 557)),
    sprintf('  <circle cx="%.1f" cy="%.1f" r="%.1f" fill="#081521" stroke="#1B4965" stroke-width="3.5"/>', cx0, cy0, R_vis)
)
for (k in seq_len(K)) {
    if (!is.null(paths[[k]]) && nzchar(paths[[k]])) {
        svg_lines <- c(svg_lines, sprintf('  <path d="%s" fill="%s"/>', paths[[k]], pal_bioc[best_coloring[k]]))
    }
}
svg_lines <- c(
    svg_lines,
    '  <text x="512" y="288" text-anchor="middle" font-family="Aller, Avenir Next, Helvetica Neue, Arial, sans-serif" font-size="100" font-weight="700" letter-spacing="0.5" fill="#FFFFFF">embedome</text>',
    "</svg>"
)

svg_out <- file.path(out_dir, "logo.svg")
png_out <- file.path(out_dir, "logo.png")
writeLines(svg_lines, svg_out)
if (nzchar(Sys.which("rsvg-convert"))) {
    system2("rsvg-convert", c("-w", "1024", "-h", "1182", svg_out, "-o", png_out))
}

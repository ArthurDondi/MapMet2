# =============================================================================
# Shared cluster bubble-plot helper for the phenotyping notebook (adapted from
# MapMetSC's code/bubbleplot.R).
#
# plot_cluster_bubble() draws a per-cluster bubble plot with cell-count barplots
# on top: one barplot per level of `group_col` (MapMet2: the timepoint, i.e.
# control / DE / T1 / T2 / REL), or a single barplot when group_col is NULL.
# Expects `spe`, `mat`, `plot_dir`, `date_prefix` in the calling environment.
# =============================================================================

library(ComplexHeatmap)
library(circlize)
library(grid)
library(viridis)

# Base seed for the (cosmetic) random cluster palettes.
color_seed_base <- 221228

# Canonical ordering of cluster levels (numeric if all-digit, else alphabetical).
get_cluster_levels <- function(values) {
  cluster_levels <- unique(as.character(values))
  cluster_levels <- cluster_levels[!is.na(cluster_levels)]
  cluster_levels <- cluster_levels[nzchar(cluster_levels)]

  if (length(cluster_levels) && all(grepl("^\\d+$", cluster_levels))) {
    cluster_levels <- as.character(sort(as.integer(cluster_levels)))
  } else {
    cluster_levels <- sort(cluster_levels)
  }

  cluster_levels
}

# Deterministic random palette for a set of cluster levels.
generate_cluster_colors <- function(cluster_levels, seed = color_seed_base) {
  non_gray_colors <- colors()[
    grep("\\bgr[ae]y", grDevices::colors(), invert = TRUE)
  ]

  set.seed(seed)
  setNames(
    sample(
      non_gray_colors,
      length(cluster_levels),
      replace = length(cluster_levels) > length(non_gray_colors)
    ),
    cluster_levels
  )
}

# S3 print method: no-op so the caller's print() does not re-draw.
print.heatmap_drawn <- function(x, ...) invisible(NULL)

plot_cluster_bubble <- function(cluster_col, save_name,
                                annotation_level = c("cluster", "metacluster"),
                                col_annotation  = NULL,
                                metacluster_col = "metacluster",
                                group_col       = NULL,
                                group_colors    = NULL,
                                ncells_break_at = "auto",
                                ncells_scale    = "break",
                                ncells_max_above = 3,
                                ncells_break_exclude = NULL,
                                column_title    = "",
                                plot_width      = 16,
                                plot_height     = 14,
                                barplot_height  = NULL) {
  annotation_level <- match.arg(annotation_level)
  # Scale of the cell-count barplots: "break" (default; linear axis, with an
  # axis break when a few bars dominate), saved as save_name. "log" (log10(count
  # + 1) axis) is no longer drawn by default; ncells_scale = c("break", "log")
  # draws both, the log one as save_name with "_log" before ".pdf".
  ncells_scale <- unique(match.arg(ncells_scale, c("break", "log"), several.ok = TRUE))
  if (length(ncells_scale) > 1) {
    args <- mget(names(formals(sys.function())), envir = environment())
    for (sc in ncells_scale)
      do.call(plot_cluster_bubble, utils::modifyList(args, list(
        ncells_scale = sc,
        save_name    = if (sc == "log") sub("(\\.pdf)?$", "_log.pdf", save_name) else save_name)))
    return(invisible(structure(list(), class = "heatmap_drawn")))
  }

  # Plot size: bar/dendrogram heights scale with plot_height (defaults reproduce
  # 4 cm bar / 1.5 cm dendrogram); barplot_height overrides.
  if (is.null(barplot_height)) {
    barplot_height <- unit(plot_height * 4 / 14, "cm")
  } else if (!inherits(barplot_height, "unit")) {
    barplot_height <- unit(barplot_height, "cm")
  }
  dend_height <- unit(plot_height * 1.5 / 14, "cm")

  # Cluster vector (+ optional grouping for the count barplots)
  cluster_vec <- as.character(colData(spe)[[cluster_col]])
  group_vec   <- if (!is.null(group_col) && group_col %in% names(colData(spe))) {
    as.character(colData(spe)[[group_col]])
  } else {
    NULL
  }

  # Expression matrix
  mat_df <- as.data.frame(t(mat))

  exp_mat_ <- aggregate(
    mat_df,
    by = list(cluster = cluster_vec),
    FUN = function(x) {
      pos_vals <- x[x > 0]
      if (length(pos_vals) == 0) return(0)
      median(log1p(pos_vals))
    }
  )

  cluster_names <- exp_mat_$cluster

  exp_mat <- exp_mat_[, -1, drop = FALSE]
  rownames(exp_mat) <- cluster_names
  exp_mat <- t(as.matrix(exp_mat))

  # Row-scale expression to 0-1
  rmin <- apply(exp_mat, 1, min, na.rm = TRUE)
  rmax <- apply(exp_mat, 1, max, na.rm = TRUE)
  den  <- rmax - rmin

  exp_mat <- (exp_mat - rmin) / den

  exp_mat[is.nan(exp_mat)] <- 0
  exp_mat[is.infinite(exp_mat)] <- 0

  clusters <- colnames(exp_mat)

  # Fraction of cells expressing each marker, per cluster
  percent_mat <- sapply(seq_len(nrow(mat)), function(i) {

    row_vals <- mat[i, ]
    pos <- row_vals[row_vals > 0]

    if (length(pos) == 0) {

      out <- rep(0, length(clusters))
      names(out) <- clusters
      return(out)
    }

    thresh <- quantile(pos, 0.2, na.rm = TRUE)

    row_bin <- ifelse(row_vals > thresh, 1, 0)

    tapply(
      row_bin,
      factor(cluster_vec, levels = clusters),
      mean
    )
  })

  percent_mat <- t(percent_mat)

  percent_mat <- percent_mat[, clusters, drop = FALSE]

  percent_mat[is.na(percent_mat)] <- 0
  percent_mat[percent_mat < 0.1] <- 0.1

  # Cell counts: one barplot per group level (ordered as in group_colors, others
  # appended alphabetically), or a single barplot over all cells.
  if (is.null(group_vec)) {
    count_list <- list(all = table(factor(cluster_vec, levels = clusters)))
    bar_fill   <- c(all = "grey40")
  } else {
    present      <- unique(group_vec[!is.na(group_vec)])
    group_levels <- c(intersect(names(group_colors), present),
                      sort(setdiff(present, names(group_colors))))
    count_list   <- setNames(lapply(group_levels, function(g)
      table(factor(cluster_vec[group_vec %in% g], levels = clusters))), group_levels)
    bar_fill     <- setNames(rep("grey40", length(group_levels)), group_levels)
    known        <- intersect(group_levels, names(group_colors))
    bar_fill[known] <- group_colors[known]
  }
  # Keep the stacked barplots within the original height budget; with more than
  # two stacked barplots, label only 0 and the axis maximum.
  few_ticks <- length(count_list) > 2
  if (few_ticks) barplot_height <- barplot_height * (2 / length(count_list))

  # Barplot info helper (optional axis break)
  fs_axis   <- if (few_ticks) 10 else 12
  fmt_count <- function(x) ifelse(x == 0, "0",
                           ifelse(x >= 1e6, paste0(signif(x / 1e6, 3), "M"),
                           ifelse(x >= 1000, paste0(signif(x / 1000, 3), "k"), as.character(x))))
  # largest "nice" number (1, 2, 2.5, 5 x 10^n) <= x
  nice_floor <- function(x) {
    if (!(x >= 1)) return(0)
    p <- 10^floor(log10(x)); m <- c(1, 2, 2.5, 5, 10)
    p * max(m[m <= x / p + 1e-9])
  }
  # Metaclusters left out of the break: with ncells_break_exclude (metacluster
  # names, e.g. "granulocytes"), each barplot is broken one cell above its
  # tallest bar of the OTHER metaclusters, so that only bars of the excluded
  # metaclusters can go above the break (none above: no break).
  excluded_bar <- rep(FALSE, length(clusters))
  if (length(ncells_break_exclude) && metacluster_col %in% names(colData(spe))) {
    meta_of <- tapply(as.character(colData(spe)[[metacluster_col]]),
                      factor(cluster_vec, levels = clusters),
                      function(x) names(which.max(table(x))))
    excluded_bar <- as.character(meta_of[clusters]) %in% ncells_break_exclude
  }
  # "auto" break, per barplot: the k tallest bars (k <= ncells_max_above) go
  # above the break when the k-th is more than twice the (k+1)-th (the first
  # such drop, smallest k); the axis is then broken one cell above the
  # (k+1)-th bar. Otherwise no break.
  auto_break <- function(v) {
    s <- sort(v[v > 0], decreasing = TRUE)
    for (k in seq_len(min(ncells_max_above, length(s) - 1)))
      if (s[k] > 2 * s[k + 1]) return(s[k + 1] + 1)
    Inf
  }
  # Height of the band above the break: one label height, so that the break
  # mark sits right under the max label and the tick below the break cannot
  # overlap the max label
  bar_h_cm <- tryCatch(convertHeight(barplot_height, "cm", valueOnly = TRUE), error = function(e) 2)
  top_frac <- min(0.45, max(0.06, 1.05 * (fs_axis / 72 * 2.54) / bar_h_cm))

  make_barplot_info <- function(v) {
    v_num   <- as.numeric(v)
    max_val <- max(v_num, na.rm = TRUE)

    if (ncells_scale == "log") {
      # y = log10(count + 1): 0 stays 0; a tick per decade (10, 100, 1k, ...),
      # labelled every decade when there is room, else every 2nd / 3rd one
      top_dec <- max(1, ceiling(log10(max_val + 1)))
      decs    <- seq_len(top_dec)
      lab_h   <- 1.2 * fs_axis / 72 * 2.54
      every   <- max(1, ceiling(lab_h / (bar_h_cm / top_dec)))
      labs    <- ifelse(decs %% every == 0 | decs == top_dec, fmt_count(10^decs), "")
      # the top label keeps its room: drop a label right under it if too close
      if (every > 1 && top_dec > 1 && (top_dec - 1) %% every == 0) labs[top_dec - 1] <- ""
      return(list(
        values      = log10(v_num + 1),
        upper       = log10(10^top_dec + 1),
        axis_param  = list(at = c(0, log10(10^decs + 1)), labels = c("0", labs),
                           gp = gpar(fontsize = fs_axis)),
        needs_break = FALSE
      ))
    }
    brk     <- if (any(excluded_bar)) {
      if (all(excluded_bar)) Inf else max(v_num[!excluded_bar], 0, na.rm = TRUE) + 1
    } else if (identical(ncells_break_at, "auto")) auto_break(v_num) else as.numeric(ncells_break_at)

    if (max_val <= brk) {
      # tick step scales with the group size (small groups stay readable)
      step       <- 10^floor(log10(max(max_val, 1)))
      y_axis_max <- max(step, ceiling(max_val / step) * step)
      at <- if (few_ticks) c(0, y_axis_max) else seq(0, y_axis_max, by = step)
      return(list(
        values      = v_num,
        upper       = y_axis_max,
        axis_param  = list(at = at, labels = fmt_count(at), gp = gpar(fontsize = fs_axis)),
        needs_break = FALSE
      ))
    }

    # Break case: above-break bars are drawn up to the top of the axis, in a
    # band of top_frac of the barplot height, each with its count written in
    # that band. Below the break: 0 and one tick, the largest round number
    # (1, 2, 2.5 or 5 x 10^n) not above 80% of the break, so that its label
    # stays clear of the break mark.
    ylim_max    <- brk / (1 - top_frac)
    values_plot <- ifelse(v_num > brk, ylim_max, v_num)
    at_below    <- unique(c(0, nice_floor(0.8 * brk)))
    above       <- which(v_num > brk)
    list(
      values           = values_plot,
      upper            = ylim_max,
      axis_param       = list(at = at_below, labels = fmt_count(at_below),
                              gp = gpar(fontsize = fs_axis)),
      needs_break      = TRUE,
      break_y_npc      = brk / ylim_max,
      above_break_orig = above,
      above_labels     = fmt_count(signif(v_num[above], 3)),
      n_total          = length(v_num)
    )
  }

  # Cluster / metacluster colours
  if (annotation_level == "metacluster") {
    # one metacluster per cluster (aggregate with max, as in the original)
    metaclust_by_cluster <- aggregate(
      colData(spe)[[metacluster_col]],
      list(cluster = cluster_vec),
      max
    )
    meta_by_cluster <- setNames(
      as.character(metaclust_by_cluster$x),
      as.character(metaclust_by_cluster$cluster)
    )
    annot_values <- meta_by_cluster[clusters]
    annot_name <- "metacluster"
    annot_colors <- metadata(spe)$color_vectors$col_metacluster
  } else {
    color_key <- paste0("col_", cluster_col)
    # deterministic per-name seed offset
    seed_offset <- sum(utf8ToInt(cluster_col))

    existing_colors <- metadata(spe)$color_vectors[[color_key]]
    if (is.null(existing_colors) ||
        !all(clusters %in% names(existing_colors)) ||
        any(is.na(existing_colors[clusters]))) {
      existing_colors <- generate_cluster_colors(
        cluster_levels = clusters,
        seed = color_seed_base + seed_offset
      )
      metadata(spe)$color_vectors[[color_key]] <- existing_colors
    }

    annot_values <- clusters
    annot_name <- cluster_col
    annot_colors <- existing_colors[clusters]
  }

  if (!is.null(col_annotation)) {
    annot_colors <- col_annotation
  }

  levels_from_colors <- names(annot_colors)
  annot_levels <- if (!is.null(levels_from_colors)) {
    intersect(levels_from_colors, unique(annot_values))
  } else {
    unique(annot_values)
  }
  if (length(annot_levels) == 0) {
    annot_levels <- unique(annot_values)
  }

  col_for_annot <- setNames(list(annot_colors), annot_name)

  # Roundness: mean (clipped) solidity of the cells of each cluster, as in
  # MapMetSC's bubble plots (blue = least round, red = roundest cluster)
  solidity_col <- intersect(c("solidity_clipped", "solidity"), names(colData(spe)))[1]
  roundness <- NULL
  if (!is.na(solidity_col)) {
    roundness <- tapply(as.numeric(colData(spe)[[solidity_col]]),
                        factor(cluster_vec, levels = clusters), mean, na.rm = TRUE)[clusters]
    r_rng <- range(roundness, na.rm = TRUE)
    if (diff(r_rng) == 0) r_rng <- r_rng + c(-1e-6, 1e-6)
    col_for_annot$roundness <- circlize::colorRamp2(c(r_rng[1], mean(r_rng), r_rng[2]),
                                                    c("blue", "white", "red"))
  }

  info_list <- lapply(count_list, make_barplot_info)
  cluster_annotation_list <- setNames(
    list(factor(annot_values, levels = annot_levels)),
    annot_name
  )
  if (!is.null(roundness)) cluster_annotation_list$roundness <- unname(roundness)

  col_fun <- circlize::colorRamp2(
    c(0, 0.5, 1),
    viridis(100)[c(1, 50, 100)]
  )

  # Column annotation (one count barplot per group)
  bar_annos <- setNames(
    lapply(names(info_list), function(nm) {
      info <- info_list[[nm]]
      anno_barplot(
        info$values,
        ylim       = c(0, info$upper),
        height     = barplot_height,
        gp         = gpar(fill = bar_fill[[nm]]),
        axis_param = info$axis_param
      )
    }),
    paste0("ncells_", names(info_list))
  )

  column_ha <- do.call(
    HeatmapAnnotation,
    c(
      cluster_annotation_list,
      bar_annos,
      list(
        col = col_for_annot,
        show_legend = TRUE,
        gap = unit(1.5, "mm")   # space between the stacked count barplots
      )
    )
  )

  # Bubble cell: circle sized by percent expressed, coloured by expression
  cell_fun <- function(j, i, x, y, w, h, fill) {

    grid.rect(
      x, y, w, h,
      gp = gpar(col = NA, fill = NA)
    )

    grid.circle(
      x = x,
      y = y,
      r = percent_mat[i, j] / 2 * min(unit.c(w, h)),
      gp = gpar(
        fill = col_fun(exp_mat[i, j]),
        col = NA
      )
    )
  }

  lgd_list <- list(

    Legend(
      # labels shown as percentages; circle radii stay on the 0-1 scale
      labels = c(0, 25, 50, 75, 100),
      title = "percentage expressed",

      graphics = lapply(
        c(0, 0.25, 0.5, 0.75, 1),
        function(r) {

          function(x, y, w, h)
            grid.circle(
              x = x,
              y = y,
              r = r * unit(2, "mm"),
              gp = gpar(fill = "black")
            )
        }
      )
    )
  )

  hp <- Heatmap(
    exp_mat,

    heatmap_legend_param = list(title = "expression"),

    column_title = column_title,

    top_annotation = column_ha,

    col = col_fun,

    rect_gp = gpar(type = "none"),

    clustering_distance_columns = "pearson",

    clustering_method_columns = "average",

    row_labels = sapply(
      strsplit(rownames(exp_mat), "_"),
      "[[",
      1
    ),

    cell_fun = cell_fun,

    show_row_dend = FALSE,

    column_dend_height = dend_height,

    row_names_gp = gpar(fontsize = 15),

    column_names_gp = gpar(fontsize = 15),

    column_names_rot = 45,

    # raise the column-label height cap so long rotated labels aren't truncated
    column_names_max_height = max_text_width(
      colnames(exp_mat),
      gp = gpar(fontsize = 15)
    ),

    border = "black"
  )

  # Break-mark decoration helper
  add_break_marks <- function(anno_name, info, drawn_hp) {
    if (!info$needs_break) return(invisible(NULL))

    col_ord <- column_order(drawn_hp)
    if (is.list(col_ord)) col_ord <- unlist(col_ord)
    n_tot <- info$n_total
    b_y   <- info$break_y_npc
    gap   <- 0.04   # white erasure gap height (npc)

    decorate_annotation(anno_name, {
      pushViewport(viewport(clip = "off"))

      for (orig_idx in info$above_break_orig) {
        vis <- match(orig_idx, col_ord)
        if (is.na(vis)) next
        xc <- (vis - 0.5) / n_tot
        bw <- 0.8  / n_tot

        # white gap to break the bar
        grid.rect(
          x = xc, y = b_y - gap / 2,
          width = bw, height = gap,
          just  = c("center", "bottom"),
          default.units = "npc",
          gp = gpar(fill = "white", col = NA)
        )

        # zigzag across the bar
        xs <- c(xc - bw/2, xc - bw/4, xc, xc + bw/4, xc + bw/2)
        ys <- b_y + c(-gap * 0.6, gap * 0.6, -gap * 0.6, gap * 0.6, -gap * 0.6)
        grid.polyline(
          x = xs, y = ys,
          default.units = "npc",
          gp = gpar(col = "black", lwd = 1.5)
        )

        # the bar's count, on a white box in the band above the break
        lab <- info$above_labels[match(orig_idx, info$above_break_orig)]
        y_l <- (b_y + gap * 0.6 + 1) / 2
        lgp <- gpar(fontsize = fs_axis - 1)
        grid.rect(x = xc, y = y_l, width = grobWidth(textGrob(lab, gp = lgp)) + unit(1, "mm"),
                  height = unit(1, "npc") * (1 - b_y - gap * 0.6) * 0.95,
                  default.units = "npc", gp = gpar(fill = "white", col = NA))
        grid.text(lab, x = xc, y = y_l, default.units = "npc", gp = lgp)
      }

      # zigzag break mark on the y-axis
      grid.polyline(
        x = unit(c(-2.5, -1.5, -2.5), "mm"),
        y = unit(c(b_y - gap * 0.6, b_y, b_y + gap * 0.6), "npc"),
        gp = gpar(col = "black", lwd = 1.5)
      )

      popViewport()
    })
  }

  # Draw, decorate, save
  full_path <- file.path(plot_dir, paste0(date_prefix, "_", save_name))
  pdf(full_path, width = plot_width, height = plot_height)
  hp_drawn <- draw(hp, annotation_legend_list = lgd_list,
                   padding = unit(c(2, 55, 2, 2), "mm"))
  for (nm in names(info_list)) {
    add_break_marks(paste0("ncells_", nm), info_list[[nm]], hp_drawn)
  }
  dev.off()
  message("Saved: ", full_path)

  # Draw again for interactive display; return a silent marker so the caller's
  # print() does not trigger another re-draw.
  hp_drawn <- draw(hp, annotation_legend_list = lgd_list,
                   padding = unit(c(2, 55, 2, 2), "mm"))
  for (nm in names(info_list)) {
    add_break_marks(paste0("ncells_", nm), info_list[[nm]], hp_drawn)
  }

  invisible(structure(list(), class = "heatmap_drawn"))
}

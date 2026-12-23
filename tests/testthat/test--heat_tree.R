library(metacoder)
library(testthat)
context("Tree plotting")


my_data <- parse_tax_data(hmp_otus[1:5, ], class_cols = "lineage", class_sep = ";",
                       class_key = c(tax_rank = "info", tax_name = "taxon_name"),
                       class_regex = "^(.+)__(.+)$")


test_that("basic tree plotting works", {
  expect_true(!is.null(heat_tree(my_data,
                                 node_size = n_obs,
                                 node_color = n_obs,
                                 node_label = taxon_names,
                                 tree_label = taxon_names,
                                 layout = "fruchterman-reingold")))
})

test_that("A single taxon can be plotted", {
  expect_true(!is.null(heat_tree(filter_taxa(my_data, 1),
                                 node_size = n_obs,
                                 node_color = n_obs,
                                 node_label = taxon_names,
                                 tree_label = taxon_names,
                                 layout = "fruchterman-reingold")))
})

test_that("Plotting with infinite inputs works ", {
  my_data$data$x <- n_obs(my_data)
  my_data$data$x[1] <- Inf
  my_data$data$x[2] <- -Inf

  expect_warning(heat_tree(my_data,
                           node_label = taxon_names,
                           node_size = x,
                           node_color = x))
})


test_that("A maximum node size can be set without a minimum", {
  max_node_radius <- function(...) {
    set.seed(1)
    plot <- heat_tree(ex_taxmap, node_size = n_obs, make_node_legend = FALSE,
                      make_edge_legend = FALSE, ...)
    shapes <- plot$layers[[1]]$data
    shapes <- shapes[grepl("_node$", shapes$group), ]
    max(vapply(split(shapes$x, as.character(shapes$group)),
               function(x) diff(range(x)) / 2, numeric(1)))
  }
  expect_lte(max_node_radius(node_size_range = c(NA, 0.01)), 0.0101)
  expect_lte(max_node_radius(node_size_range = c(NA, 0.05)), 0.0501)
})

test_that("tree_color_trans is used for tree colors", {
  # Two trees are needed since only root values are used to color trees
  two_trees <- parse_tax_data(data.frame(x = c("A;B", "A;C", "D;E", "F;G", "F;G", "F;G", "F;H", "F;H")),
                              class_cols = "x", class_sep = ";")
  plot_colors <- function(...) {
    set.seed(1)
    plot <- heat_tree(two_trees, tree_color = n_obs, ...)
    unique(as.character(plot$layers[[1]]$data$color))
  }
  expect_false(identical(plot_colors(tree_color_trans = "linear"),
                         plot_colors(tree_color_trans = "log10")))
  expect_identical(plot_colors(tree_color_trans = "linear", edge_color_trans = "linear"),
                   plot_colors(tree_color_trans = "linear", edge_color_trans = "log10"))
})

test_that("Custom transformation functions can be used", {
  plot_shapes <- function(trans) {
    set.seed(1)
    plot <- heat_tree(ex_taxmap, node_size = n_obs, node_color = n_supertaxa,
                      node_size_trans = trans, node_color_trans = trans)
    list(shapes = plot$layers[[1]]$data, text = plot$layers[[2]]$data$label)
  }
  expect_equal(plot_shapes(function(x) x), plot_shapes("linear"))
  expect_error(heat_tree(ex_taxmap, node_size = taxon_name), "taxon_name")
})

test_that("Size legend labels match the plotted sizes", {
  size_labels <- function(trans, interval) {
    legend <- metacoder:::make_plot_legend(
      x = 0, y = 0, length = 1, width_range = c(0.1, 1),
      width_trans_range = metacoder:::transform_data(trans, interval),
      width_stat_range = interval,
      width_stat_trans = metacoder:::transform_data(trans, inverse = TRUE, interval = interval),
      group_prefix = "test", color_range = "grey", color_stat_range = NULL,
      label_count = 3, width_sig_fig = 5
    )
    as.numeric(legend$labels$label)
  }
  # The middle of the legend is the value halfway between the transformed limits
  expect_equal(size_labels("linear", c(1, 100)), c(1, 50.5, 100))
  expect_equal(size_labels("area", c(1, 100)), c(1, 30.25, 100))
  expect_equal(size_labels("log10", c(1, 100)), c(1, 10, 100))
  expect_equal(size_labels(sqrt, c(0, 100)), c(0, 25, 100), tolerance = 0.001)
})

test_that("heat_tree_matrix orders treatments to match the data", {
  order_treatments <- metacoder:::order_treatments
  # The default order from compare_groups is preserved
  expect_equal(order_treatments(c("A", "A", "B"), c("B", "C", "C")), c("A", "B", "C"))
  # Treatment 1 always comes before treatment 2, even if not all pairs are used
  expect_equal(order_treatments(c("B", "A"), c("C", "B")), c("A", "B", "C"))
  # No order can represent circular comparisons
  expect_error(order_treatments(c("C", "A", "B"), c("A", "B", "C")), "circular")
})

test_that("heat_tree_matrix does not reverse comparisons", {
  samples <- hmp_samples[hmp_samples$body_site %in% c("Nose", "Saliva", "Skin"), ]
  my_data$data$tax_abund <- calc_taxon_abund(my_data, "tax_data", cols = samples$sample_id)
  compare <- function(combinations) {
    compare_groups(my_data, "tax_abund", cols = samples$sample_id,
                   groups = samples$body_site, combinations = combinations)
  }
  my_data$data$diff_table <- compare(list(c("Skin", "Nose"), c("Nose", "Saliva"), c("Saliva", "Skin")))
  expect_error(heat_tree_matrix(my_data, "diff_table", node_size = n_obs,
                                node_color = mean_diff),
               "circular")
  my_data$data$diff_table <- compare(list(c("Saliva", "Skin"), c("Nose", "Saliva"), c("Nose", "Skin")))
  expect_s3_class(heat_tree_matrix(my_data, "diff_table", node_size = n_obs,
                                   node_color = mean_diff), "ggplot")
})


if (file.exists("Rplots.pdf")) {
  file.remove("Rplots.pdf")
}
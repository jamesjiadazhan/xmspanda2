# Color palettes

# Colors of a palette by name
get_hexcolors_for_palettes <-
  function(color.palette = c("custom1", "wong", "npg", "jama", "jco", "lancet", "nejm"), alpha.col = 1) {
    if (color.palette[1] == "custom1") {
      color.palette <- c("#474A49", "#92C147", "#F79646", "#8064A2", "#11BCFF", "#0F7BA0")
    } else {
      if (color.palette[1] == "wong") {
        # https://www.nature.com/articles/nmeth.1618
        # remove black
        color.palette <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
      } else {
        if (color.palette[1] == "npg") {
          colfunc <- pal_npg_custom(alpha = alpha.col)
          color.palette <- colfunc(10)
        } else {
          if (color.palette[1] == "nejm") {
            colfunc <- pal_nejm_custom(alpha = alpha.col)
            color.palette <- colfunc(8)
          } else {
            if (color.palette[1] == "jco") {
              colfunc <- pal_jco_custom(alpha = alpha.col)
              color.palette <- colfunc(10)
            } else {
              if (color.palette[1] == "jama") {
                colfunc <- pal_jama_custom(alpha = alpha.col)
                color.palette <- colfunc(7)
              } else {
                if (color.palette[1] == "lancet") {
                  colfunc <- pal_lancet_custom(alpha = alpha.col)
                  color.palette <- colfunc(9)
                } else {
                }
              }
            }
          }
        }
      }
    }
    return(color.palette)
  }

# Colors for the groups of a box plot
get_boxplot_colors <-
  function(boxplot.col.opt, class_labels_levels) {
    alphacol <- 0.4

    if (is_missing(boxplot.col.opt)) {
      col_vec <- rep(c("white"), length(class_labels_levels))
      boxplot.col.opt <- col_vec
    }

    if (boxplot.col.opt[1] == "default") {
      col_vec <- c(
        "#CC0000", "#AAC000", "blue", "mediumpurple4", "mediumpurple1", "blueviolet", "cornflowerblue", "cyan4", "skyblue",
        "darkgreen", "seagreen1", "green", "yellow", "orange", "pink", "coral1", "palevioletred2",
        "red", "saddlebrown", "brown", "brown3", "white", "darkgray", "aliceblue",
        "aquamarine", "aquamarine3", "bisque", "burlywood1", "lavender", "khaki3", "black"
      )
    } else {
      if (boxplot.col.opt[1] == "topo") {
        col_vec <- topo.colors(length(class_labels_levels), alpha = alphacol)
      } else {
        if (boxplot.col.opt[1] == "heat") {
          col_vec <- heat.colors(length(class_labels_levels), alpha = alphacol)
        } else {
          if (boxplot.col.opt[1] == "rainbow") {
            col_vec <- rainbow(length(class_labels_levels), start = 0, end = alphacol)
          } else {
            if (boxplot.col.opt[1] == "terrain") {
              col_vec <- cm.colors(length(class_labels_levels), alpha = alphacol)
            } else {
              if (boxplot.col.opt[1] == "colorblind") {
                if (length(class_labels_levels) < 9) {
                  col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "grey57")
                } else {
                  col_vec <- c(
                    "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35B2", "#4DBBD5B2", "#00A087B2", "#3C5488B2", "#F39B7FB2", "#8491B4B2", "#91D1C2B2", "#DC0000B2", "#7E6148B2",
                    "#374E55B2", "#DF8F44B2", "#00A1D5B2", "#B24745B2", "#79AF97B2", "#6A6599B2", "#80796BB2", "#0073C2B2", "#EFC000B2", "#868686B2", "#CD534CB2", "#7AA6DCB2", "#003C67B2", "grey57"
                  )
                }
              } else {
                check_brewer <- grep(pattern = "brewer", x = boxplot.col.opt)

                if (length(check_brewer) > 0) {
                  boxplot.col.opt <- gsub(x = boxplot.col.opt, pattern = "brewer.", replacement = "")
                  col_vec <- colorRampPalette(brewer_palette(boxplot.col.opt))(length(class_labels_levels))
                } else {
                  if (boxplot.col.opt[1] == "journal") {
                    col_vec <- c(
                      "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF",
                      "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#B09C85FF", "#5F559BFF",
                      "#808180FF", "#20854EFF", "#FFDC91FF", "#B24745FF",
                      "#374E55FF", "#8F7700FF", "#5050FFFF", "#6BD76BFF",
                      "#E64B3519", "#4DBBD519", "#631879E5", "grey75"
                    )
                    if (length(class_labels_levels) < 8) {
                      col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "grey75")
                    } else {
                      if (length(class_labels_levels) <= 28) {
                        col_vec <- c(
                          "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF",
                          "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#B09C85FF", "#5F559BFF",
                          "#808180FF", "#20854EFF", "#FFDC91FF", "#B24745FF",
                          "#374E55FF", "#8F7700FF", "#5050FFFF", "#6BD76BFF", "#8BD76BFF",
                          "#E64B3519", "#9DBBD0FF", "#631879E5", "#666666", "grey75"
                        )
                      } else {
                        colfunc <- colorRampPalette(c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "grey75"))
                        col_vec <- colfunc(length(class_labels_levels))

                        col_vec <- col_vec[sample(col_vec)]
                      }
                    }
                  } else {
                    col_vec <- boxplot.col.opt
                  }
                }
              }
            }
          }
        }
      }
    }

    return(col_vec)
  }

# Nature Publishing Group
pal_npg_custom <-
  function(palette = c("nrc"), alpha = 1) {
    palette <- match.arg(palette)
    if (alpha > 1L | alpha <= 0L) {
      stop("alpha must be in (0, 1]")
    }
    raw_cols <- c(
      "Cinnabar" = "#E64B35", "Shakespeare" = "#4DBBD5",
      "PersianGreen" = "#00A087", "Chambray" = "#3C5488",
      "Apricot" = "#F39B7F", "WildBlueYonder" = "#8491B4",
      "MonteCarlo" = "#91D1C2", "Monza" = "#DC0000",
      "RomanCoffee" = "#7E6148", "Sandrift" = "#B09C85"
    )
    raw_cols_rgb <- col2rgb(raw_cols)
    alpha_cols <- rgb(raw_cols_rgb[1L, ], raw_cols_rgb[2L, ],
      raw_cols_rgb[3L, ],
      alpha = alpha * 255L, names = names(raw_cols),
      maxColorValue = 255L
    )
    color_palette(unname(alpha_cols))
  }

# New England Journal of Medicine
pal_nejm_custom <-
  function(palette = c("default"), alpha = 1) {
    palette <- match.arg(palette)
    if (alpha > 1L | alpha <= 0L) {
      stop("alpha must be in (0, 1]")
    }
    raw_cols <- c(
      "TallPoppy" = "#BC3C29", "DeepCerulean" = "#0072B5",
      "Zest" = "#E18727", "Eucalyptus" = "#20854E",
      "WildBlueYonder" = "#7876B1", "Gothic" = "#6F99AD",
      "Salomie" = "#FFDC91", "FrenchRose" = "#EE4C97"
    )
    raw_cols_rgb <- col2rgb(raw_cols)
    alpha_cols <- rgb(raw_cols_rgb[1L, ], raw_cols_rgb[2L, ],
      raw_cols_rgb[3L, ],
      alpha = alpha * 255L, names = names(raw_cols),
      maxColorValue = 255L
    )
    color_palette(unname(alpha_cols))
  }

# JAMA
pal_jama_custom <-
  function(palette = c("default"), alpha = 1) {
    palette <- match.arg(palette)
    if (alpha > 1L | alpha <= 0L) {
      stop("alpha must be in (0, 1]")
    }
    raw_cols <- c(
      "Limed Spruce" = "#374E55", "Anzac" = "#DF8F44",
      "Cerulean" = "#00A1D5", "Apple Blossom" = "#B24745",
      "Acapulco" = "#79AF97", "Kimberly" = "#6A6599",
      "Makara" = "#80796B"
    )

    raw_cols_rgb <- col2rgb(raw_cols)
    alpha_cols <- rgb(raw_cols_rgb[1L, ], raw_cols_rgb[2L, ],
      raw_cols_rgb[3L, ],
      alpha = alpha * 255L, names = names(raw_cols),
      maxColorValue = 255L
    )
    color_palette(unname(alpha_cols))
  }

# Journal of Clinical Oncology
pal_jco_custom <-
  function(palette = c("default"), alpha = 1) {
    palette <- match.arg(palette)
    if (alpha > 1L | alpha <= 0L) {
      stop("alpha must be in (0, 1]")
    }
    raw_cols <- c(
      "Lochmara" = "#0073C2", "Corn" = "#EFC000",
      "Gray" = "#868686", "ChestnutRose" = "#CD534C",
      "Danube" = "#7AA6DC", "RegalBlue" = "#003C67",
      "Olive" = "#8F7700", "MineShaft" = "#3B3B3B",
      "WellRead" = "#A73030", "KashmirBlue" = "#4A6990"
    )

    raw_cols_rgb <- col2rgb(raw_cols)
    alpha_cols <- rgb(raw_cols_rgb[1L, ], raw_cols_rgb[2L, ],
      raw_cols_rgb[3L, ],
      alpha = alpha * 255L, names = names(raw_cols),
      maxColorValue = 255L
    )
    color_palette(unname(alpha_cols))
  }

# Lancet
pal_lancet_custom <-
  function(palette = c("lanonc"), alpha = 1) {
    palette <- match.arg(palette)
    if (alpha > 1L | alpha <= 0L) {
      stop("alpha must be in (0, 1]")
    }
    raw_cols <- c(
      "CongressBlue" = "#00468B", "Red" = "#ED0000",
      "Apple" = "#42B540", "BondiBlue" = "#0099B4",
      "TrendyPink" = "#925E9F", "MonaLisa" = "#FDAF91",
      "Carmine" = "#AD002A", "Edward" = "#ADB6B6",
      "CodGray" = "#1B1919"
    )

    raw_cols_rgb <- col2rgb(raw_cols)
    alpha_cols <- rgb(raw_cols_rgb[1L, ], raw_cols_rgb[2L, ],
      raw_cols_rgb[3L, ],
      alpha = alpha * 255L, names = names(raw_cols),
      maxColorValue = 255L
    )
    color_palette(unname(alpha_cols))
  }

# Show the colors of a palette
view_color_img <-
  function(color.palette = c("custom1", "npg", "jama", "jco", "lancet", "nejm"), alpha.col = 1) {
    color.palette <- get_hexcolors_for_palettes(color.palette, alpha.col = alpha.col)

    n <- length(color.palette)
    plot(NULL, xlim = c(0, 1), ylim = c(n, 0), axes = FALSE, xlab = "", ylab = "")
    rect(0, seq_len(n) - 1, 1, seq_len(n), col = color.palette)
    text(0.5, seq_len(n) - 0.5, color.palette)
  }

# Color scale for publication figures
scale_colour_Publication <-
  function(...) {
    discrete_scale("colour", "Publication", color_palette(c("#386cb0", "#fdb462", "#7fc97f", "#ef3b2c", "#662506", "#a6cee3", "#fb9a99", "#984ea3", "#ffff33")), ...)
  }

# Fill scale for publication figures
scale_fill_Publication <-
  function(...) {
    discrete_scale("fill", "Publication", color_palette(c("#386cb0", "#fdb462", "#7fc97f", "#ef3b2c", "#662506", "#a6cee3", "#fb9a99", "#984ea3", "#ffff33")), ...)
  }

# ggplot2 theme for publication figures
theme_Publication <-
  function(base_size = 14, base_family = "") {
    (theme_plain(base_size = base_size, base_family = base_family)
    + theme(
        plot.title = element_text(
          face = "bold",
          size = rel(1.2), hjust = 0.5
        ),
        text = element_text(),
        panel.background = element_rect(colour = NA),
        plot.background = element_rect(colour = NA),
        panel.border = element_rect(colour = NA),
        axis.title = element_text(face = "bold", size = rel(1)),
        axis.title.y = element_text(angle = 90, vjust = 2),
        axis.title.x = element_text(vjust = -0.2),
        axis.text = element_text(),
        axis.line = element_line(colour = "black"),
        axis.ticks = element_line(),
        panel.grid.major = element_line(colour = "#f0f0f0"),
        panel.grid.minor = element_blank(),
        legend.key = element_rect(colour = NA),
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.key.size = unit(0.2, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.title = element_text(face = "italic"),
        plot.margin = unit(c(10, 5, 5, 5), "mm"),
        strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
        strip.text = element_text(face = "bold")
      ))
  }

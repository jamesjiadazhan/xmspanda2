# Color palettes

# Colors of a palette by name; other names and colors are returned as they are. alpha.col is the
# transparency of the journal palettes (1 = not transparent).
get_hexcolors_for_palettes <-
  function(color.palette = c("custom1", "wong", "npg", "jama", "jco", "lancet", "nejm"), alpha.col = 1) {
    case_when(
      color.palette[1] == "custom1" ~ c("#474A49", "#92C147", "#F79646", "#8064A2", "#11BCFF", "#0F7BA0"),
      # https://www.nature.com/articles/nmeth.1618 without black
      color.palette[1] == "wong" ~ c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"),
      color.palette[1] == "npg" ~ pal_npg_custom(alpha = alpha.col)(10),
      color.palette[1] == "nejm" ~ pal_nejm_custom(alpha = alpha.col)(8),
      color.palette[1] == "jco" ~ pal_jco_custom(alpha = alpha.col)(10),
      color.palette[1] == "jama" ~ pal_jama_custom(alpha = alpha.col)(7),
      color.palette[1] == "lancet" ~ pal_lancet_custom(alpha = alpha.col)(9),
      .default = color.palette
    )
  }

# Fixed colors of the palettes "default", "colorblind" and "journal"
default_colors <- c(
  "#CC0000", "#AAC000", "blue", "mediumpurple4", "mediumpurple1", "blueviolet", "cornflowerblue", "cyan4", "skyblue",
  "darkgreen", "seagreen1", "green", "yellow", "orange", "pink", "coral1", "palevioletred2",
  "red", "saddlebrown", "brown", "brown3", "white", "darkgray", "aliceblue",
  "aquamarine", "aquamarine3", "bisque", "burlywood1", "lavender", "khaki3", "black"
)

# first the colors for up to 8 groups, then those for more groups
colorblind_colors <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "grey57")
colorblind_colors_many <- c(
  "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7",
  "#E64B35B2", "#4DBBD5B2", "#00A087B2", "#3C5488B2", "#F39B7FB2", "#8491B4B2", "#91D1C2B2", "#DC0000B2", "#7E6148B2",
  "#374E55B2", "#DF8F44B2", "#00A1D5B2", "#B24745B2", "#79AF97B2", "#6A6599B2", "#80796BB2",
  "#0073C2B2", "#EFC000B2", "#868686B2", "#CD534CB2", "#7AA6DCB2", "#003C67B2", "grey57"
)

# first the colors for up to 7 groups, then those for up to 28 groups
journal_colors <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "grey75")
journal_colors_many <- c(
  "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF",
  "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#B09C85FF", "#5F559BFF",
  "#808180FF", "#20854EFF", "#FFDC91FF", "#B24745FF",
  "#374E55FF", "#8F7700FF", "#5050FFFF", "#6BD76BFF", "#8BD76BFF",
  "#E64B3519", "#9DBBD0FF", "#631879E5", "#666666", "grey75"
)

# Colors of the "journal" palette for n groups
journal_palette <- function(n) {
  if (n <= 28) {
    return(if (n < 8) journal_colors else journal_colors_many)
  }
  # NOTE: sample() gets the colors instead of their positions, so with more than 28
  # groups this returns NA (no color). Kept as in the original package.
  colors <- colorRampPalette(journal_colors)(n)
  colors[sample(colors)]
}

# Colors of the groups in a plot. `option` is the name of a palette ("default", "topo",
# "heat", "rainbow", "terrain", "colorblind", "journal" or "brewer.<name>") or a vector
# of colors. `custom` sets how a vector of colors is matched to the groups:
#   "ramp":   repeat the colors, or interpolate them if there are fewer colors than groups
#   "repeat": repeat the colors
#   "single": repeat a single color, use several colors as they are
#   "asis":   use the colors as they are
palette_colors <- function(option, n_colors, alphacol, custom = c("ramp", "repeat", "single", "asis"), n_groups = n_colors) {
  custom <- match.arg(custom)
  case_when(
    # named palettes
    option[1] == "default" ~ default_colors,
    option[1] == "topo" ~ topo.colors(n_colors, alpha = alphacol),
    option[1] == "heat" ~ heat.colors(n_colors, alpha = alphacol),
    option[1] == "rainbow" ~ rainbow(n_colors, start = 0, end = alphacol),
    option[1] == "terrain" ~ cm.colors(n_colors, alpha = alphacol),
    option[1] == "colorblind" ~ if (n_colors < 9) colorblind_colors else colorblind_colors_many,
    any(grepl("brewer", option)) ~ colorRampPalette(brewer_palette(sub("brewer.", "", option)))(n_colors),
    option[1] == "journal" ~ journal_palette(n_groups),
    # colors chosen by the user
    custom == "asis" || (custom == "single" && length(option) > 1) ~ option,
    custom == "ramp" && length(option) > 1 && length(option) < n_groups ~ colorRampPalette(option)(n_groups),
    .default = rep(option, n_groups)
  )
}

# Colors of the clusters in a heatmap; differs from palette_colors() only in one
# transparent color of the "colorblind" palette
cluster_palette <- function(option, n_colors, alphacol, n_groups) {
  if (option[1] == "colorblind" && n_colors < 9) {
    return(colorblind_colors_many[c(1:7, length(colorblind_colors_many))])
  }
  palette_colors(option, n_colors, alphacol, custom = "asis", n_groups = n_groups)
}

# Colors of the values in a heatmap. Other names are RColorBrewer palettes when they
# start with "brewer." or when other = "brewer"; otherwise "RdBu" is used.
heatmap_palette <- function(option, other = c("RdBu", "brewer")) {
  other <- match.arg(other)
  red_blue <- brewer.pal(10, "RdBu")
  colors <- case_when(
    option[1] == "topo" ~ topo.colors(256),
    option[1] == "heat" ~ heat.colors(256),
    option[1] == "yellowblue" ~ colorRampPalette(c("yellow", "blue"))(256),
    option[1] %in% c("redblue", "RdBu") ~ colorRampPalette(red_blue)(256),
    option[1] == "redyellowgreen" ~ colorRampPalette(c("red", "yellow", "green"))(299),
    option[1] == "yellowwhiteblue" ~ colorRampPalette(c("yellow2", "white", "blue"))(256),
    option[1] == "redwhiteblue" ~ colorRampPalette(c("red", "white", "blue"))(256),
    other == "brewer" || any(grepl("brewer.", option)) ~ colorRampPalette(brewer_palette(sub("brewer.", "", option)))(256),
    option[1] %in% c("blueorange", "orangeblue") ~ colorRampPalette(c("orange", "blue"))(256),
    .default = colorRampPalette(red_blue)(256)
  )
  # "bluered" and "blueorange" are the reversed versions of the other palettes
  if (option[1] %in% c("bluered", "blueorange") && other == "RdBu") colors else rev(colors)
}

# Colors for the groups of a box plot
get_boxplot_colors <-
  function(boxplot.col.opt, class_labels_levels) {
    if (is_missing(boxplot.col.opt)) {
      boxplot.col.opt <- rep("white", length(class_labels_levels))
    }
    palette_colors(boxplot.col.opt, n_colors = length(class_labels_levels), alphacol = 0.4, custom = "asis")
  }

# ---- Colors of scientific journals ----

# Add transparency to named colors and return them as a palette function (n -> n colors).
# alpha: from 0 (not included) to 1 = not transparent.
transparent_palette <- function(raw_cols, alpha) {
  if (alpha > 1L | alpha <= 0L) {
    stop("alpha must be in (0, 1]")
  }
  raw_cols_rgb <- col2rgb(raw_cols)
  alpha_cols <- rgb(raw_cols_rgb[1L, ], raw_cols_rgb[2L, ], raw_cols_rgb[3L, ],
    alpha = alpha * 255L, names = names(raw_cols), maxColorValue = 255L
  )
  color_palette(unname(alpha_cols))
}

# Nature Publishing Group
pal_npg_custom <-
  function(palette = c("nrc"), alpha = 1) {
    palette <- match.arg(palette)
    raw_cols <- c(
      "Cinnabar" = "#E64B35", "Shakespeare" = "#4DBBD5",
      "PersianGreen" = "#00A087", "Chambray" = "#3C5488",
      "Apricot" = "#F39B7F", "WildBlueYonder" = "#8491B4",
      "MonteCarlo" = "#91D1C2", "Monza" = "#DC0000",
      "RomanCoffee" = "#7E6148", "Sandrift" = "#B09C85"
    )
    transparent_palette(raw_cols, alpha)
  }

# New England Journal of Medicine
pal_nejm_custom <-
  function(palette = c("default"), alpha = 1) {
    palette <- match.arg(palette)
    raw_cols <- c(
      "TallPoppy" = "#BC3C29", "DeepCerulean" = "#0072B5",
      "Zest" = "#E18727", "Eucalyptus" = "#20854E",
      "WildBlueYonder" = "#7876B1", "Gothic" = "#6F99AD",
      "Salomie" = "#FFDC91", "FrenchRose" = "#EE4C97"
    )
    transparent_palette(raw_cols, alpha)
  }

# JAMA
pal_jama_custom <-
  function(palette = c("default"), alpha = 1) {
    palette <- match.arg(palette)
    raw_cols <- c(
      "Limed Spruce" = "#374E55", "Anzac" = "#DF8F44",
      "Cerulean" = "#00A1D5", "Apple Blossom" = "#B24745",
      "Acapulco" = "#79AF97", "Kimberly" = "#6A6599",
      "Makara" = "#80796B"
    )
    transparent_palette(raw_cols, alpha)
  }

# Journal of Clinical Oncology
pal_jco_custom <-
  function(palette = c("default"), alpha = 1) {
    palette <- match.arg(palette)
    raw_cols <- c(
      "Lochmara" = "#0073C2", "Corn" = "#EFC000",
      "Gray" = "#868686", "ChestnutRose" = "#CD534C",
      "Danube" = "#7AA6DC", "RegalBlue" = "#003C67",
      "Olive" = "#8F7700", "MineShaft" = "#3B3B3B",
      "WellRead" = "#A73030", "KashmirBlue" = "#4A6990"
    )
    transparent_palette(raw_cols, alpha)
  }

# Lancet
pal_lancet_custom <-
  function(palette = c("lanonc"), alpha = 1) {
    palette <- match.arg(palette)
    raw_cols <- c(
      "CongressBlue" = "#00468B", "Red" = "#ED0000",
      "Apple" = "#42B540", "BondiBlue" = "#0099B4",
      "TrendyPink" = "#925E9F", "MonaLisa" = "#FDAF91",
      "Carmine" = "#AD002A", "Edward" = "#ADB6B6",
      "CodGray" = "#1B1919"
    )
    transparent_palette(raw_cols, alpha)
  }

# Show the colors of a palette as a column of labeled rectangles
view_color_img <-
  function(color.palette = c("custom1", "npg", "jama", "jco", "lancet", "nejm"), alpha.col = 1) {
    color.palette <- get_hexcolors_for_palettes(color.palette, alpha.col = alpha.col)

    n <- length(color.palette)
    plot(NULL, xlim = c(0, 1), ylim = c(n, 0), axes = FALSE, xlab = "", ylab = "")
    rect(0, seq_len(n) - 1, 1, seq_len(n), col = color.palette)
    text(0.5, seq_len(n) - 0.5, color.palette)
  }

# ---- ggplot2 colors and theme for publication figures ----

publication_colors <- c(
  "#386cb0", "#fdb462", "#7fc97f", "#ef3b2c", "#662506", "#a6cee3", "#fb9a99", "#984ea3", "#ffff33"
)

# Color scale for publication figures
scale_colour_Publication <-
  function(...) {
    discrete_scale("colour", "Publication", color_palette(publication_colors), ...)
  }

# Fill scale for publication figures
scale_fill_Publication <-
  function(...) {
    discrete_scale("fill", "Publication", color_palette(publication_colors), ...)
  }

# ggplot2 theme for publication figures: bold titles, light grid lines and the legend below the plot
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

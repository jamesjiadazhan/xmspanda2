# Server of the full app of xmspanda2
# Runs the analyses that are selected in the user interface (ui.R) and shows the results.

# uploads up to 100 MB; show the complete error messages in the app
options(shiny.maxRequestSize = 100 * 1024^2)
options(shiny.sanitize.errors = FALSE)

source("R/load_packages.R")
source("R/server_helpers.R", local = TRUE)

server <- function(input, output, session) {
  # ==== Statistical analysis page ====

  # check$count: 1 = the input files are fine and the analysis can start
  # done$count: 1 = the analysis is finished
  # id1: ID of the notification that is shown at the moment
  check <- reactiveValues(count = 0)
  done <- reactiveValues(count = 0)
  id1 <- NULL

  # ---- Selected analysis mode and feature selection methods ----

  # Returns the argument that belongs to the selected analysis mode and design (NULL if there is none).
  # Only this argument is evaluated. The UI has one list of methods for each of the four cases:
  # featselmethodi, featselmethodii, featselmethodiii and featselmethodiv (in the order of the arguments)
  pick_by_mode <- function(classification = NULL, classification_paired = NULL,
                           regression = NULL, regression_paired = NULL) {
    if (input$analysismode == "classification" && input$pairedanalysis == "FALSE") {
      classification
    } else if (input$analysismode == "classification" && input$pairedanalysis == "TRUE") {
      classification_paired
    } else if (input$analysismode == "regression" && input$pairedanalysis == "FALSE") {
      regression
    } else if (input$analysismode == "regression" && input$pairedanalysis == "TRUE") {
      regression_paired
    } else {
      NULL
    }
  }

  # The next outputs are not shown. The UI uses them to decide which settings are visible,
  # so they have to be calculated although they are hidden (suspendWhenHidden = FALSE)

  # Is a method selected that uses p-values?
  output$checkpvalue <- reactive({
    pick_by_mode(
      classification = any(input$featselmethodi %in% c(
        "limma", "limma2way", "limmarobust", "limma2wayrobust", "lm1wayanova", "lm2wayanova",
        "lmreg", "logitreg", "rfesvm", "ttest", "wilcox", "RF", "MARS", "pamr"
      )),
      classification_paired = any(input$featselmethodii %in% c(
        "limma1wayrepeat", "limma2wayrepeat", "limma1wayrepeatrobust", "limma2wayrepeatrobust",
        "lm1wayanovarepeat", "lm2wayanovarepeat", "ttestrepeat", "wilcoxrepeat"
      )),
      regression = any(input$featselmethodiii %in% c("lmreg", "RF", "MARS")),
      regression_paired = any(input$featselmethodiv %in% c("lmregrepeat", "plsrepeat", "splsrepeat"))
    )
  })
  outputOptions(output, "checkpvalue", suspendWhenHidden = FALSE)

  # Is a method selected that uses the VIP (variable importance) of PLS?
  output$checkvip <- reactive({
    pick_by_mode(
      classification = any(input$featselmethodi %in% c("pls", "o1pls", "spls")),
      classification_paired = any(input$featselmethodii %in% c("spls1wayrepeat", "spls2wayrepeat")),
      regression = any(input$featselmethodiii %in% c("pls", "o1pls", "spls")),
      regression_paired = any(input$featselmethodiv %in% c("lmregrepeat", "plsrepeat", "splsrepeat"))
    )
  })
  outputOptions(output, "checkvip", suspendWhenHidden = FALSE)

  # Is a method selected that needs the maximum number of variables?
  output$checkmax_varsel <- reactive({
    pick_by_mode(
      classification = any(input$featselmethodi %in% c("rfesvm", "RF", "spls")),
      classification_paired = any(input$featselmethodii %in% c("spls1wayrepeat", "spls2wayrepeat")),
      regression = any(input$featselmethodiii %in% c("RF", "spls"))
    )
  })
  outputOptions(output, "checkmax_varsel", suspendWhenHidden = FALSE)

  # The results can be aggregated if more than one method is selected
  output$checkaggregationmethod <- reactive({
    pick_by_mode(
      classification = length(input$featselmethodi) > 1,
      classification_paired = length(input$featselmethodii) > 1,
      regression = length(input$featselmethodiii) > 1
    )
  })
  outputOptions(output, "checkaggregationmethod", suspendWhenHidden = FALSE)

  # The number of permutations can only be changed if the permutation test is switched on
  observe({
    if (input$permu_switch == TRUE) {
      shinyjs::enable("pls_permut_count")
    } else {
      shinyjs::disable("pls_permut_count")
    }
  })

  # Selected feature selection methods at the time of the click on the start button
  featselmethod_check <- eventReactive(input$go, {
    pick_by_mode(
      classification = input$featselmethodi,
      classification_paired = input$featselmethodii,
      regression = input$featselmethodiii,
      regression_paired = input$featselmethodiv
    )
  })

  # Output folder in the home directory. The name has the date and time of the start
  session_outloc <- eventReactive(input$go, {
    if (input$outloc == "") {
      dated_folder("~/xmsPANDAout")
    } else {
      dated_folder(paste0("~/", input$outloc))
    }
  })

  # ---- Check of the numeric settings ----

  # TRUE if all numeric settings are fine. Shows an alert for each wrong setting
  all_alert <- reactive({
    numreplicate_message <- NULL
    if (!is.integer(input$numreplicate)) {
      numreplicate_message <- "'Number of technical replicates' argument should be a integer."
    } else if (input$numreplicate < 1 | input$numreplicate > 10) {
      numreplicate_message <- paste0(
        "'Number of technical replicates' argument should be ",
        "not smaller than 1 or larger than 10."
      )
    }

    checks <- c(
      show_alert(session, "numreplicateAlert", numreplicate_message),
      check_number(session, input, "summarization_ratio", "Maximum missing value ratio", 0, 1),
      check_number(session, input, "all_missing_thresh", "Minimum non-missing sample ratio", 0, 1),
      check_number(session, input, "rsd_filt_list", "Minimum overall variance"),
      check_number(session, input, "group_missing_thresh", "Minimum non-missing sample ratio for group", 0, 1),
      check_number(session, input, "pvalue_thresh", "P-value threshold", 0, 1),
      check_number(session, input, "fdrthresh", "False discovery threshold", 0, 1),
      check_number(session, input, "foldchangethresh", "Fold change threshold", 0, 100),
      check_number(session, input, "kfold", "k for k-fold Cross Validation", 1, 10000),
      check_number(session, input, "pls_vip_thresh", "VIP threshold", 1, 100),
      check_number(session, input, "pls_ncomp", "Max number of components to consider"),
      check_number(session, input, "max_comp_sel", "Number of components to use for VIP selection"),
      check_number(session, input, "pls_permut_count", "Number of permutations for calculating p-values"),
      check_number(session, input, "max_varsel", "Max number of variables to be used"),
      check_number(session, input, "abs_cor_thresh", "Absolute correlation threshold", 0, 1),
      check_number(session, input, "cor_fdrthresh", "FDR threshold for correlation analysis", 0, 1)
    )
    all(checks)
  })

  # Reload the page in the browser
  observeEvent(input$resetAll, {
    runjs("history.go(0);")
  })

  # ---- Input files ----

  # Stop with a message in the app if a file is missing or has the wrong format,
  # or if no feature selection method is selected
  validate_main_inputs <- function() {
    shiny::validate(
      need(input$featuretable, "No datasetA provided. Please upload dataset A in 'Choose Files'."),
      need(
        is_text_file(input$featuretable),
        "The format of datasetA is not correct. Please upload the file with correct format."
      ),
      need(input$classlabel, "No class label file provided. Please upload class label file in 'Choose Files'."),
      need(
        is_text_file(input$classlabel),
        "The format of class label file is not correct. Please upload the file with correct format."
      ),
      need(featselmethod_check(), "No feature selection method was selected. Please select at least one method.")
    )
  }

  # Click on the start button: check the input files, then allow the analysis to start.
  # The check runs twice: in renderText() to show the message, and directly to stop here
  observeEvent(input$go, {
    output$nText2 <- renderText({
      validate_main_inputs()
    })
    validate_main_inputs()
    check$count <- 1

    id1 <<- showNotification(
      paste(
        "Starting processing now. Your results will be available for download shortly.",
        "The processing time depends on the number of methods used."
      ),
      duration = NULL
    )

    # remove the figures of the previous analysis
    output$output_results <- renderUI({})
  })

  # Feature table. NA if no file was uploaded
  featuretable <- eventReactive(input$go, {
    if (input$go != 0 & check$count == 1 & !is.null(input$featuretable$name)) {
      read_uploaded_file(input$featuretable)
    } else {
      NA
    }
  })

  # Class labels. NA if no file was uploaded
  classlabel <- eventReactive(input$go, {
    if (input$go != 0 & check$count == 1 & !is.null(input$classlabel$name)) {
      read_uploaded_file(input$classlabel)
    } else {
      NA
    }
  })

  # ---- Run the analysis ----

  # Convert the settings, run diffexp() and prepare the download and the figures
  output$nText <- renderPrint({
    ready <- input$go != 0 & check$count == 1 & !is.null(featselmethod_check()) &
      is.data.frame(featuretable()) & is.data.frame(classlabel()) & all_alert() == TRUE
    if (ready) {
      # settings of the correlation and network analysis; fixed values if it is switched off
      globalcor <- as_flag(input$globalcor)
      WGCNAmodules <- as_flag(input$WGCNAmodules)
      globalclustering <- as_flag(input$globalclustering)
      if (globalcor) {
        abs_cor_thresh <- input$abs_cor_thresh
        cor_fdrthresh <- input$cor_fdrthresh
        cor_method <- input$cor_method
        networktype <- input$networktype
      } else {
        abs_cor_thresh <- 0.4
        cor_fdrthresh <- 0.2
        cor_method <- "spearman"
        networktype <- "complete"
      }

      # convert the text of the select boxes
      summarize.replicates <- as_flag(input$use_summarizion)
      pca_ellipse <- as_flag(input$pca_ellipse)
      pairedanalysis <- as_flag(input$pairedanalysis)
      missing_val <- if (input$missing_val == "0") 0 else NA

      # thresholds; the default is used if an input is empty
      pvalue_thresh <- value_or_default(input$pvalue_thresh, 0.05)
      foldchangethresh <- value_or_default(input$foldchangethresh, 0)
      fdrthresh <- value_or_default(input$fdrthresh, 0.2)
      pls_vip_thresh <- value_or_default(input$pls_vip_thresh, 2)
      kfold <- value_or_default(input$kfold, 10)
      max_varsel <- value_or_default(input$max_varsel, 100)

      # FDR method without the explanation in parentheses, e.g. "BH (...)" becomes "BH"
      fdr_method <- gsub(" \\(.*\\)", "", value_or_default(input$fdr_method, "BH"))

      # number of permutations; NA = no permutation test
      pls_permut_count <- NA
      if (shiny::isTruthy(input$pls_permut_count) && input$permu_switch == TRUE) {
        pls_permut_count <- input$pls_permut_count
      }

      # method to combine the results of several feature selection methods; NA = do not combine
      aggregation_method <- gsub(" \\(.*\\)", "", value_or_default(input$aggregation_method, "none"))
      if (aggregation_method == "none") {
        aggregation_method <- NA
      }

      # differential network analysis
      if (input$netbasedfeatranking_switch == FALSE) {
        degree_rank_method <- NA
        differential.network.analysis <- FALSE
      } else {
        degree_rank_method <- "DiffRank"
        differential.network.analysis <- TRUE
      }

      # -1 = no legend
      hca.cex.legend <- if (input$hca.cex.legend == (-1)) NA else input$hca.cex.legend

      ggplot.type1.val <- if (input$ggplot.type1 == "None") NA else input$ggplot.type1

      # colors for up and down in the Manhattan and volcano plots
      manhattanplot.col.opt <- switch(input$heatmap_color_scheme,
        redblue = c("red3", "darkblue"),
        bluered = c("darkblue", "red3"),
        blueorange = c("darkblue", "orange"),
        orangeblue = c("orange", "darkblue")
      )

      # see the manual of diffexp() for more arguments and their description
      demetabs_res <- try(diffexp(
        # 1) input files and output folder
        Xmat = featuretable(),
        parentoutput_dir = session_outloc(),
        Ymat = classlabel(),
        feature_table_file = NA,
        class_labels_file = NA,
        input.intensity.scale = input$input_intensity_scale,

        # 2) preprocessing: summary of the replicates, filters for missing values, imputation,
        # transformation and normalization
        num_replicates = input$numreplicate,
        summarize.replicates = summarize.replicates,
        summary.method = input$summarization_method,
        summary.na.replacement = input$summary_na_replacement,
        rep.max.missing.thresh = input$summarization_ratio,
        all.missing.thresh = input$all_missing_thresh,
        group.missing.thresh = input$group_missing_thresh,
        missing.val = missing_val,
        log2transform = FALSE, medcenter = FALSE, znormtransform = FALSE,
        quantile_norm = FALSE, lowess_norm = FALSE, madscaling = FALSE,
        normalization.method = input$normmethod,
        TIC_norm = FALSE,
        rsd.filt.list = input$rsd_filt_list,

        # 3) feature selection
        pairedanalysis = pairedanalysis,
        featselmethod = featselmethod_check(),
        pvalue.thresh = pvalue_thresh,
        fdrthresh = fdrthresh,
        fdrmethod = fdr_method,
        kfold = kfold,
        networktype = networktype,
        samplermindex = NA,
        numtrees = 5000,
        analysismode = input$analysismode,
        pls_vip_thresh = pls_vip_thresh,
        num_nodes = parallel::detectCores(),
        max_varsel = max_varsel,
        pls_ncomp = input$pls_ncomp,
        pred.eval.method = "BER",
        rocfeatlist = seq(2, 10, 1),
        rocfeatincrement = TRUE,
        rocclassifier = "svm",
        foldchangethresh = foldchangethresh,
        optselect = input$optselect,
        max_comp_sel = input$max_comp_sel,
        saveRda = FALSE,
        pls.permut.count = pls_permut_count,
        pca.ellipse = pca_ellipse,
        ellipse.conf.level = 0.95,
        svm.acc.tolerance = 5,
        pamr.threshold.select.max = FALSE,
        aggregation.method = aggregation_method,
        mars.gcv.thresh = 1,
        pls.vip.selection = input$pls.vip.selection,
        limmadecideTests = input$limmadecideTests,
        lme.modeltype = input$lme.modeltype,

        # 4) WGCNA and global clustering (HCA and EM clustering)
        wgcnarsdthresh = input$rsd_filt_list,
        WGCNAmodules = WGCNAmodules,
        globalclustering = globalclustering,

        # 5) correlation and network analysis with the selected features
        cor.method = cor_method,
        abs.cor.thresh = abs_cor_thresh,
        cor.fdrthresh = cor_fdrthresh,
        globalcor = globalcor,
        target.metab.file = NA,
        target.mzmatch.diff = 10,
        target.rtmatch.diff = NA,
        max.cor.num = NA,
        degree_rank_method = degree_rank_method,

        # 6) plots and other options
        output.device.type = "png",
        pca.cex.val = 6,
        legendlocation = "bottomleft",
        net_node_colors = c("green", "red"),
        net_legend = FALSE,
        manhattanplot.col.opt = manhattanplot.col.opt,
        heatmap.col.opt = input$heatmap_color_scheme,
        aggregation.max.iter = 100,
        plots.width = input$plots.width,
        plots.height = input$plots.height,
        plots.type = "cairo",
        cex.plots = input$cex.plots,
        add.pvalues = input$boxplot.pvalues,
        add.jitter = input$boxplot.jitter,
        timeseries.lineplots = input$timeseries.lineplots,
        alphabetical.order = input$alphabetical.order,
        ylab_text = input$ylabel.text,
        kegg_species_code = "hsa",
        database = "pathway",
        reference_set = NA,
        match_class_dist = TRUE,
        differential.network.analysis = differential.network.analysis,
        log2.transform.constant = input$log2.transform.constant,
        balance.classes = input$balance.classes,
        balance.classes.sizefactor = 10,
        balance.classes.seed = 1,
        cv.perm.count = 100,
        multiple.figures.perpanel = FALSE,
        hca.labRow.value = input$hca.labRow.value,
        hca.labCol.value = input$hca.labCol.value,
        alpha.col = 1,
        similarity.matrix = input$similarity.matrix,
        outlier.method = input$outlier.method,
        removeRda = TRUE,
        color.palette = input$color.palette,
        plot_DiNa_graph = FALSE,
        limma.contrasts.type = input$limma.contrasts.type,
        hca.cex.legend = hca.cex.legend,
        plot.boxplots.raw = input$plot.boxplots.raw,
        boxplot.type = input$boxplot.type,
        vcovHC.type = input$vcovHC.type,
        ggplot.type1 = ggplot.type1.val,
        facet.nrow = input$facet.nrow
      ), silent = TRUE)

      check$count <- 0
      done$count <- 1
      if (is(demetabs_res, "try-error")) {
        # the analysis failed: show the error message
        msg <- paste(
          "Error processing the data. Click on download button to save the partial results",
          "and review the Log.txt file. Error message:", demetabs_res
        )
        observeEvent(req(done$count == 1), {
          if (!is.null(id1)) {
            removeNotification(id1)
            id1 <<- showNotification(msg, duration = 60)
          }
        })
      } else {
        zip_results(session_outloc())
        print("Processing complete. Please click on download button to save the results.")

        observeEvent(req(done$count == 1), {
          if (!is.null(id1)) {
            removeNotification(id1)
            id1 <<- showNotification(
              "Processing complete. Please click on download button to save the results.",
              duration = 60
            )
          }

          # choices for the figures: the selected methods and, if there are several, the aggregated results
          featselmethodout <- featselmethod_check()
          if (length(featselmethodout) > 1 & !input$aggregation_method == "none") {
            featselmethodout <- c("AggregatedResults", featselmethodout)
          }

          # area with the figure (left) and the choice of the method and the figure (right)
          output$output_results <- renderUI({
            column(
              12,
              column(12, style = "padding-top:10px;padding-left:0;", tags$div(h4("Output"))),
              column(8,
                align = "center", style = "display:block; margin-left: auto;margin-right:auto;",
                imageOutput("myImage", width = "400px", height = "400px", inline = TRUE)
              ),
              column(
                4,
                div(
                  style = "margin-bottom:40px;",
                  selectInput(width = "250px", "methodout", "Choose method to display figures:", featselmethodout)
                ),
                uiOutput("figureradio")
              )
            )
          })
        })
      }

      # renderPrint() would also show the value of the last line
      invisible(NULL)
    }
  })

  # ---- Figures and download ----

  # Show the figures of the selected method
  observeEvent(input$methodout, {
    if (input$methodout == "AggregatedResults") {
      figure_dir <- paste0(session_outloc(), "/AggregatedResults")
    } else {
      # folder of the method: "<method>signalthresh..." in Stage2
      stage2_dirs <- list.dirs(paste0(session_outloc(), "/Stage2"), recursive = FALSE, full.names = FALSE)
      folder <- grep(paste0("^", input$methodout, "signalthresh"), stage2_dirs, value = TRUE)
      figure_dir <- paste(session_outloc(), "Stage2", folder, sep = "/")
    }
    figure_files <- list.files(figure_dir, ".png", recursive = TRUE, full.names = FALSE)

    if (length(figure_files) >= 1) {
      # one radio button for each figure
      output$figureradio <- renderUI({
        div(
          div(style = "margin-bottom:10px;", tags$label("Figure Choices", `for` = "figure_choices")),
          awesomeRadio(
            inputId = "figure_choices", label = NULL, choices = paste("Figure", seq_along(figure_files)),
            selected = "Figure 1", status = "primary"
          )
        )
      })

      # The selected figure. The folder is built here again, so that the image is updated
      # if the output folder or the method changes
      output$myImage <- renderImage(
        {
          req(input$figure_choices)
          if (input$methodout == "AggregatedResults") {
            figure_dir <- paste0(session_outloc(), "/AggregatedResults")
          } else {
            figure_dir <- paste(session_outloc(), "Stage2", folder, sep = "/")
          }
          figure_number <- as.numeric(gsub("Figure ", "", input$figure_choices))
          list(
            src = normalizePath(file.path(figure_dir, figure_files[figure_number])),
            width = 600, height = 600,
            alt = "This is an image"
          )
        },
        deleteFile = FALSE
      )
    }
  })

  # Zip file with all results
  output$downloadData <- download_zip(session_outloc)

  # Small csv file to test the download
  output$downloadDatatest <- downloadHandler(
    filename = function() {
      paste0("dataset-", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(mtcars, file)
    }
  )

  # ==== Additional analysis page ====

  # ---- Comparison of normalization methods ----

  # normcheck2$count: 1 = the input is fine and the analysis can start
  # normdone2$count: 1 = the analysis is finished
  # normid3: ID of the notification that is shown at the moment
  normcheck2 <- reactiveValues(count = 0)
  normdone2 <- reactiveValues(count = 0)
  normid3 <- NULL

  # Click on the start button: reset the status
  observeEvent(input$normstart, {
    normcheck2$count <- 0
  })

  # Check the data file (in renderText() to show the message, and directly to stop here), then start
  observeEvent(input$normstart, {
    output$normText4 <- renderText({
      validate_data_file(input$norminput1)
    })
    validate_data_file(input$norminput1)
    normcheck2$count <- 1
    normid3 <<- showNotification("Data is processing now.", duration = NULL)
  })

  # Feature table
  norm_metab_data <- reactive({
    if (input$normstart != 0 & normcheck2$count == 1) {
      read_uploaded_file(input$norminput1)
    }
  })

  # Class labels
  norm_class_data <- reactive({
    if (input$normstart != 0 & normcheck2$count == 1) {
      read_uploaded_file(input$norminput2)
    }
  })

  # Output folder
  session_outloc2 <- eventReactive(input$normstart, {
    dated_folder("~/xmsPANDAnormresults")
  })

  # Run the comparison and prepare the download
  output$normText5 <- renderText({
    if (input$normstart != 0 & normcheck2$count == 1) {
      # -1 = no correlation threshold
      abs.cor.thresh <- if (input$abs.cor.thresh == (-1)) NA else input$abs.cor.thresh

      compare.normalization(
        Xmat = norm_metab_data(), Ymat = norm_class_data(), Zmat = NA,
        feature_table_file = NA, parentoutput_dir = session_outloc2(), class_labels_file = NA,
        num_replicates = value_or_default(input$norm_numreplicate, 1), feat.filt.thresh = NA,
        summarize.replicates = as_flag(input$norm_use_summarizion), summary.method = input$norm_summarization_method,
        all.missing.thresh = value_or_default(input$norm_all_missing_thresh, 0.5),
        group.missing.thresh = value_or_default(input$norm_group_missing_thresh, 0.8),
        missing.val = 0, samplermindex = NA, rep.max.missing.thresh = value_or_default(input$norm_summarization_ratio, 0.3),
        summary.na.replacement = input$norm_summary_na_replacement,
        featselmethod = "limma", pairedanalysis = FALSE,
        normalization.method = input$normalization.method, input.intensity.scale = "raw",
        abs.cor.thresh = abs.cor.thresh, pvalue.thresh = input$pvalue.thresh, cor.fdrthresh = input$cor.fdrthresh,
        cex.plots = 0.7, plots.width = 8, plots.height = 8, plots.res = 600, plots.type = "cairo",
        heatmap.col.opt = "RdBu", cor.method = "spearman", pca.ellipse = FALSE, ground_truth_file = NA,
        cutree.method = "default", rsd.filt.thresh = value_or_default(input$norm_rsd_filt_list, 0), alphabetical.order = TRUE,
        analysistype = input$analysistype, lme.modeltype = "RI",
        study.design = input$study.design, log2.transform.constant = input$norm_log2.transform.constant
      )

      normdone2$count <- 1
      normcheck2$count <- 0
      zip_results(session_outloc2())
      print("Processing complete. Please click on download button to save the results.")
    } else {
      NULL
    }
  })

  # Analysis finished: replace the notification
  observeEvent(req(normdone2$count == 1), {
    if (!is.null(normid3)) {
      removeNotification(normid3)
      normid3 <<- showNotification(
        "Processing complete. Please click on download button to save the results.",
        duration = NULL
      )
    }
  })

  # Zip file with all results
  output$downloadnormData <- download_zip(session_outloc2)

  # ---- Principal component analysis (PCA) ----

  # pcacheck2$count: 1 = the input is fine and the analysis can start
  # pcadone2$count: 1 = the analysis is finished
  # pcaid3: ID of the notification that is shown at the moment
  pcacheck2 <- reactiveValues(count = 0)
  pcadone2 <- reactiveValues(count = 0)
  pcaid3 <- NULL

  # Check the data file (in renderText() to show the message, and directly to stop here), then start
  observeEvent(input$pcastart, {
    output$pcaText4 <- renderText({
      validate_data_file(input$pcainput1)
    })
    validate_data_file(input$pcainput1)
    pcacheck2$count <- 1
    pcaid3 <<- showNotification("Data is processing now.", duration = NULL)
  })

  # Feature table
  pca_metab_data <- reactive({
    if (input$pcastart != 0 & pcacheck2$count == 1) {
      read_uploaded_file(input$pcainput1)
    }
  })

  # Class labels
  pca_class_data <- reactive({
    if (input$pcastart != 0 & pcacheck2$count == 1) {
      read_uploaded_file(input$pcainput2)
    }
  })

  # Output folder
  session_outloc3 <- eventReactive(input$pcastart, {
    dated_folder("~/xmsPANDApcaresults")
  })

  # Make the plots and prepare the download
  output$pcaText5 <- renderPrint({
    if (input$pcastart != 0 & pcacheck2$count == 1) {
      pca_ellipse <- as_flag(input$pca.ellipse)
      get_pcascoredistplots(
        X = pca_metab_data(), Y = pca_class_data(),
        feature_table_file = NA, parentoutput_dir = session_outloc3(), class_labels_file = NA,
        sample.col.opt = input$pca.sample.color.theme,
        plots.width = 2000, plots.height = 2000, plots.res = 300, alphacol = 0.3, col_vec = NA,
        pairedanalysis = input$pca.pairedanalysis, pca.cex.val = 2, legendlocation = "topright",
        pca.ellipse = pca_ellipse, ellipse.conf.level = 0.95,
        filename = "PCA_results", paireddesign = NA, newdevice = TRUE,
        lineplot.col.opt = input$pca.sample.color.theme,
        lineplot.lty.option = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
        timeseries.lineplots = input$pca.timeseries.lineplots, pcacenter = TRUE, pcascale = TRUE,
        alphabetical.order = input$pca.alphabetical.order,
        study.design = input$pca.analysistype, lme.modeltype = "RI"
      )

      pcadone2$count <- 1
      pcacheck2$count <- 0
      zip_results(session_outloc3())
      print("Processing complete. Please click on download button to save the results.")

      # renderPrint() would also show the value of the last line
      invisible(NULL)
    }
  })

  # Analysis finished: replace the notification and look for the PDF file
  observeEvent(req(pcadone2$count == 1), {
    if (!is.null(pcaid3)) {
      removeNotification(pcaid3)
      pcaid3 <<- showNotification(
        "Processing complete. Click on Download Results to save the results.",
        duration = NULL
      )
    }

    output$pcaoutput_results <- renderText({
      find_result_pdf(session_outloc3())
    })
  })

  # Zip file with all results
  output$downloadpcaData <- download_zip(session_outloc3)

  # ---- Boxplots ----

  # boxplotcheck2$count: 1 = the input is fine and the analysis can start
  # boxplotdone2$count: 1 = the analysis is finished
  # boxplotid3: ID of the notification that is shown at the moment
  boxplotcheck2 <- reactiveValues(count = 0)
  boxplotdone2 <- reactiveValues(count = 0)
  boxplotid3 <- NULL

  # Check the data file (in renderText() to show the message, and directly to stop here), then start
  observeEvent(input$boxplotstart, {
    output$boxplotText4 <- renderText({
      validate_data_file(input$boxplotinput1)
    })
    validate_data_file(input$boxplotinput1)
    boxplotcheck2$count <- 1
    boxplotid3 <<- showNotification("Data is processing now.", duration = NULL)
  })

  # Feature table
  boxplot_metab_data <- reactive({
    if (input$boxplotstart != 0 & boxplotcheck2$count == 1) {
      read_uploaded_file(input$boxplotinput1)
    }
  })

  # Class labels
  boxplot_class_data <- reactive({
    if (input$boxplotstart != 0 & boxplotcheck2$count == 1) {
      read_uploaded_file(input$boxplotinput2)
    }
  })

  # Output folder
  session_boxplotoutloc3 <- eventReactive(input$boxplotstart, {
    dated_folder("~/xmsPANDAboxplots")
  })

  # Make the plots and prepare the download
  output$boxplotText5 <- renderPrint({
    if (input$boxplotstart != 0 & boxplotcheck2$count == 1) {
      # limits of the y-axis; NA = automatic (both limits are -1)
      if (input$boxplot.min.ylim == (-1) && input$boxplot.max.ylim == (-1)) {
        ylim.val <- NA
      } else {
        ylim.val <- c(input$boxplot.min.ylim, input$boxplot.max.ylim)
      }

      get_boxplots(
        X = boxplot_metab_data(), Y = boxplot_class_data(),
        feature_table_file = NA, parentoutput_dir = session_boxplotoutloc3(), class_labels_file = NA,
        boxplot.col.opt = input$boxplot.sample.color.theme,
        alphacol = 1, newdevice = TRUE, cex.plots = 0.8, replace.by.NA = FALSE, pairedanalysis = FALSE,
        filename = "boxplots",
        ylabel = input$boxplot.ylabel.text,
        alphabetical.order = input$boxplot.alphabetical.order, name = NA,
        add.jitter = input$boxplot_jitter_1, add.pvalues = input$boxplot_pvalues_1,
        class.levels = NA, fill.plots = TRUE,
        connectpairedsamples = FALSE, boxplot.type = input$boxplot.type.aa,
        study.design = input$boxplot.analysistype,
        multiple.figures.perpanel = FALSE, ggplot.type1 = input$boxplot.ggplot.type1, replace.outliers = FALSE,
        plot.height = input$boxplot.plots.height, plot.width = input$boxplot.plots.width,
        extra_text = NA, group_by_mat = NA, position_dodge_width = 0.75,
        numnodes = 2, hightlight.points = FALSE, ref.group.val = FALSE, facet.nrow = 1,
        ylim.val = ylim.val
      )

      boxplotdone2$count <- 1
      boxplotcheck2$count <- 0
      zip_results(session_boxplotoutloc3())
      print("Processing complete. Please click on download button to save the results.")

      # renderPrint() would also show the value of the last line
      invisible(NULL)
    }
  })

  # Analysis finished: replace the notification and look for the PDF file
  observeEvent(req(boxplotdone2$count == 1), {
    if (!is.null(boxplotid3)) {
      removeNotification(boxplotid3)
      boxplotid3 <<- showNotification(
        "Processing complete. Click on Download Results to save the results.",
        duration = NULL
      )
    }

    output$boxplotoutput_results <- renderText({
      find_result_pdf(session_boxplotoutloc3())
    })
  })

  # Zip file with all results
  output$downloadboxplotData <- download_zip(session_boxplotoutloc3)

  # ---- Functional class scoring (pathway analysis) ----

  # check2$count: 1 = the input is fine and the analysis can start
  # done2$cluster_table: table with the results (one empty column until the analysis is finished)
  # id3: ID of the notification that is shown at the moment
  check2 <- reactiveValues(count = 0)
  done2 <- reactiveValues(cluster_table = matrix())
  id3 <- NULL

  # Click on the start button: reset the status
  observeEvent(input$start2, {
    check2$count <- 0
  })

  # Check the data file (in renderText() to show the message, and directly to stop here), then start
  observeEvent(input$start2, {
    output$nText4A <- renderText({
      validate_data_file(input$clusterinput)
    })
    validate_data_file(input$clusterinput)
    check2$count <- 1
    id3 <<- showNotification(
      paste0("Data is processing now using the ", input$fcs.database, "  database"),
      duration = NULL
    )
  })

  # Table with the IDs and the statistics of the metabolites
  cluster_metab_data <- reactive({
    if (input$start2 != 0 & check2$count == 1) {
      read_uploaded_file(input$clusterinput)
    }
  })

  # Reference sets of the user, only for the database "custom"
  cluster_metab_data2 <- reactive({
    if (input$start2 != 0 & check2$count == 1 & input$fcs.database == "custom") {
      read_uploaded_file(input$clusterinput2)
    }
  })

  # Annotation file that links the features to the IDs of the database (optional)
  cluster_metab_data3 <- reactive({
    if (input$start2 != 0 & check2$count == 1 & input$fcs.upload.annotation.file == "TRUE") {
      read_uploaded_file(input$clusterinput3)
    }
  })

  # Run the analysis. The result is saved in done2$cluster_table
  output$nText5A <- renderPrint({
    if (input$start2 != 0 & check2$count == 1) {
      # KEGG code of the organism
      kegg_species_code <- switch(isolate(input$kegg_species_code),
        "Homo sapiens(default)" = "hsa",
        "Mus musculus" = "mmu",
        "Pan troglodytes" = "ptr",
        "Macaca mulatta" = "mcc",
        "Bos taurus" = "bta",
        "Rattus norvegicus" = "rno",
        "Danio rerio" = "dre",
        "C. elegans" = "cel",
        "Drosophila melanogaster" = "dme"
      )
      type.statistic <- if (isolate(input$type.statistic) == "TRUE") "p-value" else "other"

      if (isolate(input$fcs.upload.annotation.file) == "TRUE") {
        target.data.annot <- cluster_metab_data3()
      } else {
        target.data.annot <- "none"
      }

      done2$cluster_table <- get_fcs(
        target.data = cluster_metab_data(), target.data.annot = target.data.annot,
        kegg_species_code = kegg_species_code, database = input$fcs.database,
        type.statistic = type.statistic, fcs.min.hits = input$fcs.min.hits,
        reference_set = if (input$fcs.database == "custom") cluster_metab_data2() else NA,
        itrs = input$fcs.itrs
      )
      check2$count <- 0

      # renderPrint() would also show the value of the last line
      invisible(NULL)
    }
  })

  # Hidden outputs for the UI: 1 = show the file input for the reference sets / for the annotation file
  output$checkfcsdatabase <- reactive({
    if (input$fcs.database == "custom") 1 else 0
  })
  outputOptions(output, "checkfcsdatabase", suspendWhenHidden = FALSE)

  output$checkannotfile <- reactive({
    if (input$fcs.upload.annotation.file == "TRUE") 1 else 0
  })
  outputOptions(output, "checkannotfile", suspendWhenHidden = FALSE)

  # Analysis finished (the table has more than one column): replace the notification and show the table
  observeEvent(req(dim(done2$cluster_table)[2] > 1), {
    if (!is.null(id3)) {
      removeNotification(id3)
      id3 <<- showNotification(
        "Processing complete. Click on View Results to view or download the results.",
        duration = NULL
      )
    }

    table1 <- done2$cluster_table
    table1[, 1] <- as.character(table1[, 1])
    # the IDs of the metabolites (XID) are separated by ";". The tab allows line breaks in the table
    table1$XID <- gsub(as.character(table1$XID), pattern = ";", replacement = ";\t")

    # Links to the KEGG website in the first column. The link has the ID of the set and its metabolites,
    # which are marked with the selected color ("<set>+<XID> <color>+<XID> <color>"; modules without color)
    if (input$fcs.database %in% c("pathway", "kegg_atlas", "brite")) {
      is_brite <- input$fcs.database == "brite"
      query <- paste0(table1[, 1], if (is_brite) ".keg+" else "+", table1$XID)
      query <- gsub(query, pattern = ";", replacement = paste0(" ", input$path.bg.color, "+"))
      query <- paste0(query, " ", input$path.bg.color)
      table1[, 1] <- kegg_link(table1[, 1], query, page = if (is_brite) "get_htext" else "show_pathway")
    } else if (input$fcs.database == "module") {
      query <- gsub(paste0(table1[, 1], "+", table1$XID), pattern = ";", replacement = "+")
      table1[, 1] <- kegg_link(table1[, 1], query, page = "show_module")
    }

    lines <- page_lengths(dim(table1)[1])
    output$pathwaytb <- renderDT(
      table1,
      options = list(dom = "lrtip", lengthMenu = lines), rownames = FALSE, escape = FALSE
    )
  })

  # Same table, but the links have only the ID of the pathway
  output$pathwaytb1 <- renderDataTable({
    table <- done2$cluster_table
    table[, 1] <- as.character(table[, 1])

    for (i in 1:dim(table)[1]) {
      if (isolate(input$fcs.database) %in% c("pathway", "kegg_atlas")) {
        table[i, 1] <- kegg_link(table[i, 1], query = table[i, 1])
      }
    }

    lines <- page_lengths(dim(table)[1])
    datatable(table, options = list(dom = "lrtip", lengthMenu = lines), rownames = FALSE, escape = FALSE)
  })

  # Download of the table as csv file
  output$downloadtableData <- downloadHandler(
    filename = function() {
      if (input$fcs.database == "pathway") "pathway_table.csv" else "custom_table.csv"
    },
    content = function(file) {
      write.csv(done2$cluster_table, file, row.names = FALSE)
    }
  )

  # Hidden output for the UI: 1 = there are results
  output$checktable1 <- reactive({
    if (dim(done2$cluster_table)[2] > 1) 1 else 0
  })
  outputOptions(output, "checktable1", suspendWhenHidden = FALSE)

  output$downloadbutton <- renderUI({
    column(12,
      style = "margin-top:20px;text-align:right;",
      downloadButton(
        style = "background-color:#417ee0;color:#ffffff;",
        outputId = "downloadtableData", label = "Download Table"
      )
    )
  })

  # ---- Metabolite quantification ----

  # check3$count: 1 = the input is fine and the analysis can start
  # done3$count: 1 = the analysis is finished
  # id4: ID of the notification that is shown at the moment
  check3 <- reactiveValues(count = 0)
  done3 <- reactiveValues(count = 0)
  id4 <- NULL

  # Stop with a message in the app if a file is missing or has the wrong format, or if no step is selected.
  # The fold change file is only needed for step 3
  validate_quant_inputs <- function() {
    shiny::validate(
      need(input$featuretable_file, "No feature table provided. Please upload your feature table."),
      need(
        is_text_file(input$featuretable_file),
        "The format of feature table is not correct. Please upload the file with correct format."
      ),
      need(input$classlabel_file, "No class label file was provided. Please upload your class label file."),
      need(
        is_text_file(input$classlabel_file),
        "The format of class label file is not correct. Please upload the file with correct format."
      ),
      need(input$ref_meta_file, "No standard metabolite library file was provided. Please upload your data file."),
      need(
        is_text_file(input$ref_meta_file),
        "The format of standard metabolite library file is not correct. Please upload the file with correct format."
      ),
      need(any(c(input$step1, input$step2, input$step3)), "Please select at least one step."),
      if (input$step3) {
        need(input$foldchange_file, "No fold change file was provided. Please upload your data file.")
      },
      if (input$step3) {
        need(
          is_text_file(input$foldchange_file),
          "The format of fold change file is not correct. Please upload the file with correct format."
        )
      }
    )
  }

  # Click on the start button: reset the status
  observeEvent(input$start3, {
    check3$count <- 0
  })

  # Check the input (in renderText() to show the message, and directly to stop here), then start
  observeEvent(input$start3, {
    output$nText6 <- renderText({
      validate_quant_inputs()
    })
    validate_quant_inputs()
    check3$count <- 1
    id4 <<- showNotification("Data is processing now.", duration = NULL)
  })

  # Feature table
  featuretable_file <- reactive({
    if (input$start3 != 0 & check3$count == 1 & !is.null(input$featuretable_file$name)) {
      read_uploaded_file(input$featuretable_file)
    }
  })

  # Class labels
  classlabel_file <- reactive({
    if (input$start3 != 0 & check3$count == 1 & !is.null(input$classlabel_file$name)) {
      read_uploaded_file(input$classlabel_file)
    }
  })

  # Library of the standard metabolites
  ref_meta_file <- reactive({
    if (input$start3 != 0 & check3$count == 1 & !is.null(input$ref_meta_file$name)) {
      read_uploaded_file(input$ref_meta_file)
    }
  })

  # Fold changes for the KEGG maps; NA if step 3 is not selected
  foldchange_file <- reactive({
    if (input$start3 != 0 & check3$count == 1 & input$step3 & !is.null(input$foldchange_file$name)) {
      read_uploaded_file(input$foldchange_file)
    } else {
      NA
    }
  })

  # Output folder
  session_outloc_quant <- reactive({
    dated_folder("~/metabolite_quantification_analysis_results")
  })

  # Run the selected steps of the quantification and prepare the download
  output$nText7 <- renderText({
    if (input$start3 != 0 & check3$count == 1) {
      isolate({
        # numbers of the selected steps, e.g. "13" for the steps 1 and 3
        steps <- paste0("", if (input$step1) "1", if (input$step2) "2", if (input$step3) "3")

        # settings of step 1
        groupcheck <- FALSE
        targetID <- NA
        if (input$step1) {
          groupcheck <- as_flag(input$groupcheck)
          if (input$targetID != "") {
            targetID <- unlist(strsplit(input$targetID, split = ","))
          }
        }

        # settings of step 3 (KEGG maps)
        minhit <- 3
        highcolor <- "red"
        lowcolor <- "blue"
        if (input$step3) {
          highcolor <- input$highcolor
          lowcolor <- input$lowcolor
          minhit <- required_number(input$minhit, "Minimum #metablites hits in KEGG map")
        }

        # settings of all steps
        summarize_replicates <- as_flag(input$summarize_replicates)
        num_replicate2 <- required_number(input$num_replicate2, "Number of technical replicates")
        rep_max_missing_thresh <- required_number(input$rep_max_missing_thresh, "Maximum missing value ratio")
        mass_error <- required_number(input$mass_error, "Mass-to-charge tolerance")
        time_error <- required_number(input$time_error, "Retention time tolerance")

        quant(
          Xmat = featuretable_file(), Ymat = classlabel_file(), Wmat = ref_meta_file(), Zmat = foldchange_file(),
          feature_table = NA, class_file = NA, ref_list = NA, foldchange_list = NA,
          outloc = session_outloc_quant(),
          num_replicates = num_replicate2,
          summarize_replicates = summarize_replicates,
          rep.max.missing.thresh = rep_max_missing_thresh,
          summary.method = input$summary_method,
          mass_error = mass_error,
          time_error = time_error,
          percent_node = 1,
          steps = steps,
          min_num_nonmissing = 3,
          targetID = targetID,
          minhit = minhit,
          foldchange_thresh = max(value_or_default(input$foldchange_thresh, 2), 1.1), # base of a logarithm
          groupcheck = groupcheck,
          highcolor = highcolor,
          lowcolor = lowcolor
        )

        done3$count <- 1
        check3$count <- 0
        zip_results(session_outloc_quant())
        print("Processing complete. Please click on download button to save the results.")
      })
    } else {
      NULL
    }
  })

  # Analysis finished: replace the notification
  observeEvent(req(done3$count == 1), {
    if (!is.null(id4)) {
      removeNotification(id4)
      id4 <<- showNotification(
        paste0(
          "Processing complete. Click on download button to save the results. Output location: ",
          session_outloc_quant()
        ),
        duration = NULL
      )
    }
  })

  # Zip file with all results
  output$downloadQdata <- download_zip(session_outloc_quant)

  # Hidden output for the UI: TRUE = the results can be downloaded
  output$done <- reactive({
    done3$count == 1
  })
  outputOptions(output, "done", suspendWhenHidden = FALSE)

  # ==== Help page ====

  # ---- Example feature tables ----

  # with m/z and retention time
  example_feat <- shorten_feature_table(read_example("feature_table_one_or_two_factor_analysis.txt"))
  output$example_feat <- renderTable(example_feat, striped = TRUE)

  # with names or IDs
  example_feat2 <- shorten_feature_table(
    read_example("feature_table_one_or_two_factor_analysis_withNamesorIDs.txt")
  )
  output$example_feat2 <- renderTable(example_feat2, striped = TRUE)

  # ---- Example class label files ----

  # only 16 rows of each file are shown (8 rows of each group if there are groups)
  example_multiclass_comparison <- read_example("classlabels_multiclass_comparison.txt")
  example_multiclass_comparison <- first_rows_of_groups(
    example_multiclass_comparison, example_multiclass_comparison$Factor1, "Group1", "Group2"
  )
  example_multiclass_comparison_covariates <- read_example("classlabels_with_covariates.txt")
  example_multiclass_comparison_covariates <- first_rows_of_groups(
    example_multiclass_comparison_covariates, example_multiclass_comparison_covariates$Class,
    "NonSmoker", "Smoker"
  )
  example_regression <- read_example("classlabels_regression.txt")[1:16, ]
  example_two_way_anova <- read_example("classlabels_two_way_anova.txt")
  example_two_way_anova <- first_rows_of_groups(
    example_two_way_anova, example_two_way_anova$Factor1, "Group1", "Group2"
  )
  example_one_factor_repeatedmeasures <- read_example("classlabels_one_factor_repeatedmeasures.txt")[1:16, ]
  example_two_factor_repeatedmeasures <- read_example("classlabels_two_factor_repeatedmeasures.txt")[1:16, ]

  # Explanation of the class label file for the selected type of analysis
  output$example_classlabel_text <- renderUI({
    explanation <- function(...) {
      tags$p(style = "text-align:justify;font-size: 15px;", paste0(...))
    }
    switch(input$classlabel_option,
      "multiclass comparison" = explanation(
        "To do multiclass comparison, the class labels file should include two columns. The first column",
        " is the the sample ID (or filename) which should correspond to the column name of each sample ",
        "in feature table. The second column is the factor1 (or class1) which contains the group ",
        "information."
      ),
      "multiclass comparison with covariates" = explanation(
        "To do multiclass comparison adjusted for some covariates, the class labels file should include ",
        "sampleID, group information and covariates. The first column is the the sample ID (or filename)",
        " which should correspond to the column name of each sample in feature table. The second column ",
        "is the class which contains the group information. The remaing columns should be covariates ",
        "information."
      ),
      "regression" = explanation(
        "To do the regression analysis (adjusted for covariates), the class labels file should include ",
        "at least two columns. The first column is the the sample ID (or filename) which should ",
        "correspond to the column name of each sample in feature table. The second column is the ",
        "response variable which should be numeric variable. If you want to adjust for some covariates, ",
        "put the covariates information after the first 2 columns."
      ),
      "two-way anova" = explanation(
        "To do the two-way ANOVA analysis, the class labels file should include three columns. The first",
        " column is the the sample ID (or filename) which should correspond to the column name of each ",
        "sample in feature table. The second column is the factor1 information and the third column is ",
        "the factor2 information."
      ),
      "one factor repeatedmeasures" = explanation(
        "To do the one-way ANOVA analysis with repeated-measurement data, the class labels file should ",
        "include three columns. The first column is the the sample ID (or filename) which should ",
        "correspond to the column name of each sample in feature table. The second column is the subject",
        " ID and the third column is the factor1 which contains the group information."
      ),
      "two factor repeatedmeasures" = explanation(
        "To do the two-way ANOVA analysis with repeated-measurement data, the class labels file should ",
        "include four columns. The first column is the the sample ID (or filename) which should ",
        "correspond to the column name of each sample in feature table. The second column is the subject",
        " ID. The third and the fourth column are the factor1 and factor2 information."
      )
    )
  })

  # Example of the class label file for the selected type of analysis
  output$example_classlabel_table <- renderTable(
    {
      switch(input$classlabel_option,
        "multiclass comparison" = example_multiclass_comparison,
        "multiclass comparison with covariates" = example_multiclass_comparison_covariates,
        "regression" = example_regression,
        "two-way anova" = example_two_way_anova,
        "one factor repeatedmeasures" = example_one_factor_repeatedmeasures,
        "two factor repeatedmeasures" = example_two_factor_repeatedmeasures
      )
    },
    striped = TRUE
  )
}

# KEGG tools (optional packages KEGGREST and pathview)

# Compounds of all pathways of a species
get_kegg_compounds <-
  function(kegg_species_code = "hsa", database = "pathway") {
    check_installed("KEGGREST")
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    if (database == "pathway") {
      path_list <- KEGGREST::keggList(kegg_species_code, database = database)

      kegg_pathway_ids <- names(path_list)
      kegg_pathway_ids <- gsub(kegg_pathway_ids, pattern = "path:", replacement = "")
    } else {
      if (database == "module") {
        path_list <- KEGGREST::keggList(database = database)

        kegg_pathway_ids <- names(path_list)
        kegg_pathway_ids <- gsub(kegg_pathway_ids, pattern = "md:", replacement = "")
      } else {
        if (database == "brite") {
          path_list <- KEGGREST::keggList(database = "cpd")
          kegg_cpd_ids <- names(path_list)

          cl <- start_workers(2)
          res <- workers_lapply(cl, 1:length(kegg_cpd_ids), function(x, kegg_cpd_ids) {
            Sys.sleep(0.5)
            keggid <- kegg_cpd_ids[x]
            restemp <- try(get_kegg_compounds_brite(keggid), silent = TRUE)
            Sys.sleep(0.5)
            if (is(restemp, "try-error")) {
            } else {
              return(restemp)
            }
          }, kegg_cpd_ids = kegg_cpd_ids)

          res <- do.call(rbind, res)
          res <- as.data.frame(res)
          colnames(res) <- c("XID", "SetID", "Name", "ExactMass", "Formula")

          kegg_cpd_mat <- cbind(names(path_list), path_list)
          colnames(kegg_cpd_mat) <- c("KEGGID", "Name")
          stop_workers(cl)

          return(res)
        } else {
          if (database == "reaction") {
            path_list <- KEGGREST::keggList(database = database)
            kegg_pathway_ids <- names(path_list)

            kegg_pathway_ids <- gsub(kegg_pathway_ids, pattern = "rn:", replacement = "")
          } else {
            if (database == "disease") {
              path_list <- KEGGREST::keggList(database = database)
              kegg_pathway_ids <- names(path_list)

              kegg_pathway_ids <- gsub(kegg_pathway_ids, pattern = "ds:", replacement = "")
            }
          }
        }
      }
    }

    kegg_pathway_ids <- kegg_pathway_ids
    kegg_comp_list <- {}
    map_res <- {}
    kegg_module_list <- {}

    path_name_id_mapping <- cbind(kegg_pathway_ids, path_list)
    path_name_id_mapping <- as.data.frame(path_name_id_mapping)

    colnames(path_name_id_mapping) <- c("SetID", "Name")

    path_comp_mat <- {}
    cl <- start_workers(max(1, detectCores() * 0.25))
    path_comp_mat <- workers_lapply(cl, 1:length(kegg_pathway_ids), function(p, kegg_pathway_ids) {
      kegg_pathway_id <- kegg_pathway_ids[p]
      Sys.sleep(0.5)
      k1 <- KEGGREST::keggGet(dbentries = kegg_pathway_id)

      kegg_comp_list <- c(kegg_comp_list, k1[[1]]$COMPOUND)

      if (length(kegg_comp_list) < 1) {
        print("bad")
        print(kegg_pathway_id)
        kegg_module_list <- c(kegg_module_list, k1[[1]]$MODULE)
      } else {
        path_comp_mat_temp <- cbind(kegg_pathway_id, names(k1[[1]]$COMPOUND))

        if (length(path_comp_mat_temp) > 0) {
          if (ncol(path_comp_mat_temp) == 2) {
            return(path_comp_mat_temp)
          }
        }
      }
      Sys.sleep(0.05)
    }, kegg_pathway_ids = kegg_pathway_ids)
    stop_workers(cl)
    path_comp_mat <- do.call(rbind, path_comp_mat)

    colnames(path_comp_mat) <- c("SetID", "KEGGID")

    path_comp_mat <- merge(path_name_id_mapping, path_comp_mat, by.x = "SetID", by.y = "SetID")

    t1 <- table(path_comp_mat$SetID)

    cl <- start_workers(max(2, detectCores() * 0.1))

    unique_keggIDs <- unique(path_comp_mat$KEGGID)

    kegg_comp_mat <- workers_lapply(cl, 1:length(unique_keggIDs), function(p, unique_keggIDs) {
      Sys.sleep(0.5)
      k1 <- KEGGREST::keggGet(dbentries = as.character(unique_keggIDs[p]))

      res <- c(as.character(unique_keggIDs[p]), k1[[1]]$EXACT_MASS, k1[[1]]$FORMULA)
      Sys.sleep(0.5)
      return(res)
    }, unique_keggIDs = unique_keggIDs)
    stop_workers(cl)

    kegg_comp_mat <- do.call(rbind, kegg_comp_mat)

    kegg_comp_mat <- as.data.frame(kegg_comp_mat)
    colnames(kegg_comp_mat) <- c("XID", "ExactMass", "Formula")
    path_comp_mat <- merge(path_comp_mat, kegg_comp_mat, by = "KEGGID")

    colnames(path_comp_mat) <- c("XID", "SetID", "Name", "ExactMass", "Formula")

    return(path_comp_mat)
  }

# BRITE classes of a compound
get_kegg_compounds_brite <-
  function(keggid) {
    check_installed("KEGGREST")
    Sys.sleep(0.5)
    b1 <- KEGGREST::keggGet(keggid)

    if (length(b1[[1]]$BRITE) > 0) {
      brite_inf <- b1[[1]]$BRITE

      brite_inf <- brite_inf[grep(brite_inf, pattern = "BR:br")]

      brite_ids <- sub(".*(BR:br[0-9]*).*", "\\1", brite_inf)
      brite_name <- gsub(brite_inf, pattern = " [BR:br[0-9]*]", replacement = "")

      exact_mass <- b1[[1]]$EXACT_MASS
      cformula <- b1[[1]]$FORMULA

      r1 <- cbind(as.character(keggid), as.character(brite_ids), as.character(brite_name), exact_mass, cformula)
      colnames(r1) <- c("XID", "SetID", "Name", "ExactMass", "Formula")

      return(r1)
    }
  }

# Draw a KEGG pathway map with fold changes
draw_keggmap <-
  function(targeted_table, outloc, foldchange.thresh = 2, minhit = 3, highcolor = "red", lowcolor = "blue", percent_node = 0.2) {
    # pathview looks up its own data sets on the search path, so it has to be attached
    check_installed("pathview")
    suppressPackageStartupMessages(library(pathview))

    if (length(grep("keggid", colnames(targeted_table), ignore.case = TRUE)) == 0) {
      stop("No KEGG ID was detected in reference list. To draw kegg map, please add one more column named 'KEGGID' to reference list for KEGG ID.")
    }

    iddata <- targeted_table[, "KEGGID"]

    targeted_table[, "map"] <- unlist(mclapply(1:length(iddata), function(j) {
      API <- paste("https://rest.kegg.jp/get/", as.character(iddata[j]), sep = "")
      content <- try(readLines(API), silent = TRUE)
      if (inherits(content, "try-error")) {
        return(NA)
      } else {
        return(paste(gsub("^.*(map[0-9]*).*$", "\\1", content[grep("map[0-9]", content)], perl = TRUE), collapse = ","))
      }
    }, mc.cores = worker_count(detectCores())))

    totalmap <- unique(unlist(strsplit(paste(targeted_table[, "map"][grep("map", targeted_table[, "map"])], collapse = ","), ",")))
    mapdata <- data.frame(mapID = totalmap)

    for (ii in 1:length(totalmap)) {
      mapdata[ii, "ref_mz_time"] <- paste(paste(round(targeted_table[grep(totalmap[ii], targeted_table[, "map"]), "ref_mz"], 5), round(targeted_table[grep(totalmap[ii], targeted_table[, "map"]), "ref_time"], 1), sep = "_"), collapse = "/")
      mapdata[ii, "mz_time"] <- paste(paste(round(targeted_table[grep(totalmap[ii], targeted_table[, "map"]), "mz"], 5), round(targeted_table[grep(totalmap[ii], targeted_table[, "map"]), "time"], 1), sep = "_"), collapse = "/")
      mapdata[ii, "keggid"] <- paste(as.character(targeted_table[grep(totalmap[ii], targeted_table[, "map"]), "KEGGID"]), collapse = "/")
      mapdata[ii, "foldchange"] <- paste(targeted_table[grep(totalmap[ii], targeted_table[, "map"]), "foldchange"], collapse = "/")
    }

    write.table(mapdata, paste(outloc, "keggmapdata.txt", sep = "/"), sep = "\t", row.names = FALSE)

    suppressWarnings(dir.create(paste(outloc, "KEGGmaps", sep = "/"), showWarnings = FALSE))

    print_png <- function(i, mapdata, foldchange.thresh, lowcolor, highcolor, minhit, outloc) {
      # load the required packages
      suppressPackageStartupMessages(library(pathview))

      if (as.character(mapdata[i, 1]) %in% c("map01100", "map01110", "map01130", "map01120", "map00121", "map01060")) {
      } else {
        cpd.data <- as.numeric(unlist(strsplit(as.character(mapdata[i, "foldchange"]), "/")))
        names(cpd.data) <- unlist(strsplit(as.character(mapdata[i, "keggid"]), "/"))
        cpd.data <- cpd.data[!duplicated(cpd.data)]
        if (length(cpd.data) < minhit) {
        } else {
          log.cpd.data <- log(cpd.data, base = foldchange.thresh)
          pathwayid <- gsub("map", "", as.character(mapdata[i, "mapID"]))
          suffix <- paste("highlighted", "_", length(log.cpd.data), "hits", sep = "")
          setwd(paste(outloc, "KEGGmaps", sep = "/"))
          try(pathview(gene.data = NULL, cpd.data = log.cpd.data, pathway.id = pathwayid, cpd.idtype = "kegg", same.layer = TRUE, plot.col.key = TRUE, new.signature = FALSE, low = list(cpd = lowcolor), mid = list(cpd = "grey"), high = list(cpd = highcolor), out.suffix = suffix, species = "ko"), silent = TRUE)
          unlink(paste(paste("ko", pathwayid, sep = ""), "png", sep = "."), recursive = FALSE)
          unlink(paste(paste("ko", pathwayid, sep = ""), "xml", sep = "."), recursive = FALSE)
          print(getwd())
        }
      }
    }

    nu_cores <- detectCores()
    cl <- start_workers(ceiling(nu_cores * as.numeric(percent_node)))
    workers_lapply(cl, 1:nrow(mapdata), print_png, mapdata = mapdata, foldchange.thresh = foldchange.thresh, lowcolor = lowcolor, highcolor = highcolor, minhit = minhit, outloc = outloc)
    stop_workers(cl)
  }

# KEGG tools (optional packages KEGGREST and pathview)

# Downloads the compounds of all pathways of a species, or of all KEGG modules, BRITE classes, reactions or
# diseases. Returns a table with compound (XID), set (SetID, Name), exact mass and formula.
# The pauses (Sys.sleep) limit the number of requests to the KEGG server.
get_kegg_compounds <-
  function(kegg_species_code = "hsa", database = "pathway") {
    check_installed("KEGGREST")
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    # ---- BRITE classes: read from the entry of each compound ----

    if (database == "brite") {
      path_list <- KEGGREST::keggList(database = "cpd")
      kegg_cpd_ids <- names(path_list)

      cl <- start_workers(2)
      res <- workers_lapply(cl, 1:length(kegg_cpd_ids), function(x, kegg_cpd_ids) {
        Sys.sleep(0.5)
        keggid <- kegg_cpd_ids[x]
        restemp <- try(get_kegg_compounds_brite(keggid), silent = TRUE)
        Sys.sleep(0.5)
        if (!is(restemp, "try-error")) {
          return(restemp)
        }
      }, kegg_cpd_ids = kegg_cpd_ids)

      res <- do.call(rbind, res)
      res <- as.data.frame(res)
      colnames(res) <- c("XID", "SetID", "Name", "ExactMass", "Formula")
      stop_workers(cl)

      return(res)
    }

    # ---- IDs and names of the sets ----

    # KEGG adds a prefix to the IDs, e.g. "path:hsa00010"
    id_prefix <- case_when(
      database == "pathway" ~ "path:",
      database == "module" ~ "md:",
      database == "reaction" ~ "rn:",
      database == "disease" ~ "ds:",
      .default = NA
    )
    if (is.na(id_prefix)) {
      stop("Invalid database: ", database, ". Please use pathway, module, reaction, disease or brite.")
    }
    # only the pathways are specific for a species
    if (database == "pathway") {
      path_list <- KEGGREST::keggList("pathway", kegg_species_code)
    } else {
      path_list <- KEGGREST::keggList(database)
    }
    kegg_pathway_ids <- gsub(names(path_list), pattern = id_prefix, replacement = "")

    path_name_id_mapping <- cbind(kegg_pathway_ids, path_list)
    path_name_id_mapping <- as.data.frame(path_name_id_mapping)
    colnames(path_name_id_mapping) <- c("SetID", "Name")

    # ---- Compounds of each set ----

    cl <- start_workers(max(1, detectCores() * 0.25))
    path_comp_mat <- workers_lapply(cl, 1:length(kegg_pathway_ids), function(p, kegg_pathway_ids) {
      kegg_pathway_id <- kegg_pathway_ids[p]
      Sys.sleep(0.5)
      k1 <- KEGGREST::keggGet(dbentries = kegg_pathway_id)

      # sets without compounds are reported and left out
      if (length(k1[[1]]$COMPOUND) < 1) {
        print("bad")
        print(kegg_pathway_id)
      } else {
        path_comp_mat_temp <- cbind(kegg_pathway_id, names(k1[[1]]$COMPOUND))

        if (length(path_comp_mat_temp) > 0 && ncol(path_comp_mat_temp) == 2) {
          return(path_comp_mat_temp)
        }
      }
      Sys.sleep(0.05)
    }, kegg_pathway_ids = kegg_pathway_ids)
    stop_workers(cl)
    path_comp_mat <- do.call(rbind, path_comp_mat)

    colnames(path_comp_mat) <- c("SetID", "KEGGID")

    path_comp_mat <- merge(path_name_id_mapping, path_comp_mat, by.x = "SetID", by.y = "SetID")

    # ---- Exact mass and formula of each compound ----

    cl <- start_workers(max(2, detectCores() * 0.1))
    unique_keggIDs <- unique(path_comp_mat$KEGGID)
    kegg_comp_mat <- workers_lapply(cl, 1:length(unique_keggIDs), function(p, unique_keggIDs) {
      Sys.sleep(0.5)
      k1 <- KEGGREST::keggGet(dbentries = as.character(unique_keggIDs[p]))

      # NA if the entry has no mass or formula
      value_or_na <- function(x) if (length(x) > 0) x[1] else NA
      res <- c(as.character(unique_keggIDs[p]), value_or_na(k1[[1]]$EXACT_MASS), value_or_na(k1[[1]]$FORMULA))
      Sys.sleep(0.5)
      return(res)
    }, unique_keggIDs = unique_keggIDs)
    stop_workers(cl)

    kegg_comp_mat <- do.call(rbind, kegg_comp_mat)

    kegg_comp_mat <- as.data.frame(kegg_comp_mat)
    colnames(kegg_comp_mat) <- c("XID", "ExactMass", "Formula")
    path_comp_mat <- merge(path_comp_mat, kegg_comp_mat, by.x = "KEGGID", by.y = "XID")

    colnames(path_comp_mat) <- c("XID", "SetID", "Name", "ExactMass", "Formula")

    return(path_comp_mat)
  }

# BRITE classes of a compound: one row per class, with the exact mass and formula of the compound.
# Returns NULL if the compound is not in any class.
get_kegg_compounds_brite <-
  function(keggid) {
    check_installed("KEGGREST")
    Sys.sleep(0.5)
    b1 <- KEGGREST::keggGet(keggid)

    if (length(b1[[1]]$BRITE) > 0) {
      # the names of the classes are in lines such as "Lipids [BR:br08002]"
      brite_inf <- b1[[1]]$BRITE
      brite_inf <- brite_inf[grep(brite_inf, pattern = "BR:br")]
      brite_ids <- sub(".*(BR:br[0-9]*).*", "\\1", brite_inf)
      brite_name <- gsub(brite_inf, pattern = " [BR:br[0-9]*]", replacement = "")

      exact_mass <- b1[[1]]$EXACT_MASS
      cformula <- b1[[1]]$FORMULA

      r1 <- cbind(
        as.character(keggid), as.character(brite_ids), as.character(brite_name),
        exact_mass, cformula
      )
      colnames(r1) <- c("XID", "SetID", "Name", "ExactMass", "Formula")

      return(r1)
    }
  }

# Draws the KEGG pathway maps of the targets as PNG files in the folder KEGGmaps, colored by fold change.
# targeted_table needs the columns KEGGID, foldchange, mz, time, ref_mz and ref_time. The colors show
# log(fold change) with base foldchange.thresh. Maps with less than minhit compounds are not drawn.
draw_keggmap <-
  function(targeted_table, outloc, foldchange.thresh = 2, minhit = 3,
           highcolor = "red", lowcolor = "blue", percent_node = 0.2) {
    # pathview looks up its own data sets on the search path, so it has to be attached
    check_installed("pathview")
    suppressPackageStartupMessages(library(pathview))

    if (length(grep("keggid", colnames(targeted_table), ignore.case = TRUE)) == 0) {
      stop(
        "No KEGG ID was detected in reference list. ",
        "To draw kegg map, please add one more column named 'KEGGID' to reference list for KEGG ID."
      )
    }

    # ---- Find the maps of each compound ----

    # IDs of the maps in the KEGG entry of the compound, separated by ","; NA if the download fails
    iddata <- targeted_table[, "KEGGID"]
    targeted_table[, "map"] <- unlist(mclapply(1:length(iddata), function(j) {
      API <- paste0("https://rest.kegg.jp/get/", as.character(iddata[j]))
      content <- try(readLines(API), silent = TRUE)
      if (inherits(content, "try-error")) {
        return(NA)
      } else {
        map_ids <- gsub("^.*(map[0-9]*).*$", "\\1", content[grep("map[0-9]", content)], perl = TRUE)
        return(paste(map_ids, collapse = ","))
      }
    }, mc.cores = worker_count(detectCores())))

    # ---- Table with the compounds of each map ----

    map_lists <- targeted_table[, "map"][grep("map", targeted_table[, "map"])]
    totalmap <- unique(unlist(strsplit(paste(map_lists, collapse = ","), ",")))
    mapdata <- data.frame(mapID = totalmap)

    # one row per map; the values of its compounds are separated by "/"
    for (ii in 1:length(totalmap)) {
      in_map <- grep(totalmap[ii], targeted_table[, "map"])
      ref_mz <- round(targeted_table[in_map, "ref_mz"], 5)
      ref_time <- round(targeted_table[in_map, "ref_time"], 1)
      mz <- round(targeted_table[in_map, "mz"], 5)
      time <- round(targeted_table[in_map, "time"], 1)
      mapdata[ii, "ref_mz_time"] <- paste(paste(ref_mz, ref_time, sep = "_"), collapse = "/")
      mapdata[ii, "mz_time"] <- paste(paste(mz, time, sep = "_"), collapse = "/")
      mapdata[ii, "keggid"] <- paste(as.character(targeted_table[in_map, "KEGGID"]), collapse = "/")
      mapdata[ii, "foldchange"] <- paste(targeted_table[in_map, "foldchange"], collapse = "/")
    }

    write.table(mapdata, paste(outloc, "keggmapdata.txt", sep = "/"), sep = "\t", row.names = FALSE)

    # ---- Draw the maps ----

    suppressWarnings(dir.create(paste(outloc, "KEGGmaps", sep = "/"), showWarnings = FALSE))

    # draws the map in row i of mapdata
    print_png <- function(i, mapdata, foldchange.thresh, lowcolor, highcolor, minhit, outloc) {
      # load the required packages
      suppressPackageStartupMessages(library(pathview))

      # these maps are not drawn (most of them are overview maps of the whole metabolism)
      skipped_maps <- c("map01100", "map01110", "map01130", "map01120", "map00121", "map01060")
      if (!(as.character(mapdata[i, 1]) %in% skipped_maps)) {
        # fold changes with the KEGG IDs as names
        cpd.data <- as.numeric(unlist(strsplit(as.character(mapdata[i, "foldchange"]), "/")))
        names(cpd.data) <- unlist(strsplit(as.character(mapdata[i, "keggid"]), "/"))
        cpd.data <- cpd.data[!duplicated(names(cpd.data))]
        if (!(length(cpd.data) < minhit)) {
          log.cpd.data <- log(cpd.data, base = foldchange.thresh)
          pathwayid <- gsub("map", "", as.character(mapdata[i, "mapID"]))
          suffix <- paste0("highlighted", "_", length(log.cpd.data), "hits")
          setwd(paste(outloc, "KEGGmaps", sep = "/"))
          try(pathview(
            gene.data = NULL, cpd.data = log.cpd.data, pathway.id = pathwayid, cpd.idtype = "kegg",
            same.layer = TRUE, plot.col.key = TRUE, new.signature = FALSE,
            low = list(cpd = lowcolor), mid = list(cpd = "grey"), high = list(cpd = highcolor),
            out.suffix = suffix, species = "ko"
          ), silent = TRUE)
          # delete the files that were downloaded for the map
          unlink(paste(paste0("ko", pathwayid), "png", sep = "."), recursive = FALSE)
          unlink(paste(paste0("ko", pathwayid), "xml", sep = "."), recursive = FALSE)
          print(getwd())
        }
      }
    }

    nu_cores <- detectCores()
    cl <- start_workers(ceiling(nu_cores * as.numeric(percent_node)))
    workers_lapply(cl, 1:nrow(mapdata), print_png,
      mapdata = mapdata, foldchange.thresh = foldchange.thresh,
      lowcolor = lowcolor, highcolor = highcolor, minhit = minhit, outloc = outloc
    )
    stop_workers(cl)
  }

clean_taxon <- function(x, rank) {
  x <- trimws(as.character(x))
  x <- sub("_[0-9]+$", "", x)
  bad <- is.na(x) | x == "" |
    grepl("^(NA|unknown|unclassified|unidentified|uncultured|unassigned)$",
          x, ignore.case = TRUE) |
    grepl(paste0("^", rank, "_"), x, ignore.case = TRUE) |
    grepl("(_EXT|_X+)$", x, ignore.case = TRUE)
  x[bad] <- NA_character_
  if (rank == "Genus") {
    x[tolower(x) %in% c("pseudo_nitzschia", "pseudonitzschia")] <-
      "Pseudo-nitzschia"
  }
  if (rank == "Species") x <- gsub("_", " ", x)
  x
}

animal_phyla <- tolower(c(
  "Arthropoda", "Chordata", "Cnidaria",
  "Mollusca", "Annelida", "Nematoda",
  "Porifera", "Ctenophora", "Echinodermata",
  "Bryozoa", "Rotifera", "Platyhelminthes",
  "Nemertea", "Tardigrada", "Gastrotricha",
  "Chaetognatha", "Brachiopoda",
  "Hemichordata", "Xenacoelomorpha"
))

protist_phyla <- tolower(c(
  "Ochrophyta", "Bacillariophyta",
  "Myzozoa", "Dinoflagellata", "Dinophyta",
  "Chlorophyta", "Haptophyta", "Picozoa",
  "Ciliophora", "Cercozoa", "Amoebozoa",
  "Euglenozoa", "Cryptophyta",
  "Oomycota", "Radiolaria", "Foraminifera",
  "Apicomplexa", "Bigyra",
  "Labyrinthulomycota", "Perkinsozoa",
  "Heterokontophyta"
))

get_group <- function(phylum) {
  p <- tolower(phylum)

  if (is.na(p)) return(NA_character_)
  if (p %in% animal_phyla) return("Metazoan")
  if (p %in% protist_phyla) return("Protist")
  return("Other")
}

integrate_coi <- function(tx) {
  ids <- rownames(tx$MIDORI2)
  ranks <- colnames(tx$MIDORI2)
  stopifnot(identical(names(tx),c("eKOI","MZG","MIDORI2")),
            all(vapply(tx,function(z) identical(dimnames(z),dimnames(tx$MIDORI2)),logical(1))))
  priority <- list(
    Protist  = c("eKOI", "MIDORI2", "MZG"),
    Metazoan = c("MZG", "MIDORI2", "eKOI"),
    Other    = c("MIDORI2", "eKOI", "MZG")
  )
  result <- matrix(NA_character_, length(ids), length(ranks),
                   dimnames = list(ids, ranks))
  qc <- data.frame(OTU = ids, Group = NA_character_,
                   Selected_database = NA_character_, Deepest_rank = NA_character_,
                   Selection_reason = NA_character_, Broad_group_conflict = FALSE, Exception = FALSE, stringsAsFactors = FALSE)

  for (i in seq_along(ids)) {
    groups <- vapply(tx, function(x) get_group(x[i, "Phylum"]), character(1))
    groups <- groups[!is.na(groups)]
    votes <- table(groups)
    group <- if (!length(groups)) "Other" else if (max(votes) > 1) {
      names(votes)[which.max(votes)]
    } else unname(groups[1])
    order_db <- priority[[group]]
    stopifnot(length(order_db) == 3L)
    qc$Group[i] <- group
    qc$Broad_group_conflict[i] <- length(unique(groups)) > 1L

    exception <- isTRUE(tolower(tx$eKOI[i, "Genus"]) == "skeletonema" &
                        tolower(tx$MIDORI2[i, "Genus"]) == "minidiscus")
    qc$Exception[i] <- exception
    if (exception) order_db <- c("MIDORI2", setdiff(order_db, "MIDORI2"))

    # Preserve the original selection rule (non-NA assignments).
    genus_db <- order_db[vapply(tx[order_db], function(x) {
      !is.na(x[i, "Genus"])
    }, logical(1))]
    if (length(genus_db)) {
      selected <- genus_db[1]
    } else {
      depth <- vapply(tx[order_db], function(x) {
        max(c(0L, which(!is.na(x[i, ranks]))))
      }, integer(1))
      if (max(depth) == 0L) next
      selected <- order_db[which.max(depth)]
    }
    result[i, ] <- tx[[selected]][i, ranks]
    qc$Selected_database[i] <- selected
    qc$Deepest_rank[i] <- ranks[max(which(!is.na(result[i, ])))]
    qc$Selection_reason[i] <- if (exception) "Minidiscus exception" else
      if (selected == order_db[1]) "Preferred database" else "Fallback database"
  }
  list(tax=result,qc=qc)
}

clean_coi <- function(z) {
  ranks <- colnames(z)
  for (r in ranks) z[,r] <- clean_taxon(z[,r],r)
  z
}
valid_taxon <- function(x, rank) !is.na(x) & trimws(x) != ""

export_coi <- function(tx, platform) {
  res <- integrate_coi(tx)
  folder <- file.path("data",platform)
  dir.create(folder, recursive=TRUE, showWarnings=FALSE)
  names(res$qc)[1] <- if (platform=="illumina") "Sequence" else "OTU"
  write.table(res$qc,file.path(folder,"COI_selection.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  path <- switch(platform, illumina="data/Illumina/COI_taxa.rds", nanopore="data/nanopore/COI/taxa_COI_final.rds", stop("Unknown platform"))
  saveRDS(res$tax,path)
  res$tax
}

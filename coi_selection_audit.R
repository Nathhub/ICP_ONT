# Run from the Quarto root after coi-taxonomy-setup. No writes or package loads.
# Reproduce the supplied ONT selection code and Illumina clean_taxon() rules.
coi_audit <- local({
  ranks <- c("Phylum","Class","Order","Family","Genus","Species")
  stopifnot(identical(names(tx), c("eKOI","MZG","MIDORI2")))
  ids <- rownames(tx$MIDORI2)
  stopifnot(length(ids)>0, !anyDuplicated(ids))
  tx <- lapply(tx, function(z) {
    stopifnot(is.matrix(z), is.character(z), identical(rownames(z), ids),
              all(ranks %in% colnames(z)))
    z[ids, ranks, drop=FALSE]
  })
  # Match to environmental reads only. Never substitute the all-library reads vector.
  if (exists("audit_details") && all(c("Marker","Platform","Feature","EnvReads") %in% names(audit_details))) {
    d <- subset(audit_details, Marker=="COI" & Platform=="Nanopore")
    stopifnot(!anyDuplicated(d$Feature), all(d$Feature %in% ids))
    w <- d$EnvReads[match(ids,d$Feature)]
    w[!ids %in% d$Feature] <- 0
  } else {
    otu <- as.matrix(readRDS("data/nanopore/COI/otu.rds"))
    if (!all(ids %in% rownames(otu))) otu <- t(otu)
    env <- grep("sample[0-9]+", colnames(otu), value=TRUE)
    labels <- regmatches(env, regexpr("sample[0-9]+",env))
    stopifnot(!anyDuplicated(rownames(otu)), all(ids %in% rownames(otu)),
              length(env)==33, setequal(labels,sprintf("sample%02d",1:33)))
    w <- rowSums(otu[ids,env,drop=FALSE])
  }
  stopifnot(all(is.finite(w)), all(w>=0),sum(w)>0)
  e <- w>0
  if (sum(w)!=8806722 || sum(e)!=2711)
    warning("Environmental totals differ from the December audit. Check object versions.")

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
  
  integrate <- function(tx) {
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

  clean <- function(z) {
    for (r in ranks) z[,r] <- clean_taxon(z[,r],r)
    z
  }
  raw <- integrate(tx)
  pre <- integrate(lapply(tx,clean))
  post <- clean(raw$tax)
  different <- function(x,y) xor(is.na(x),is.na(y)) | (!is.na(x) & !is.na(y) & x!=y)
  # Post and pre have identical label cleaning. Differences reflect selection alone.
  old <- raw$qc
  new <- pre$qc
  flags <- data.frame(
    Group_changed=different(old$Group,new$Group),
    Exception_trigger_changed=old$Exception!=new$Exception,
    Database_switched=!is.na(old$Selected_database) & !is.na(new$Selected_database) &
      different(old$Selected_database,new$Selected_database),
    Database_gained=is.na(old$Selected_database) & !is.na(new$Selected_database),
    Database_lost=!is.na(old$Selected_database) & is.na(new$Selected_database),
    Lineage_changed=rowSums(different(post,pre$tax))>0)
  # Verify the original reconstruction against the saved matrix if available.
  saved <- "data/nanopore/COI/taxa_COI_final.rds"
  if (file.exists(saved)) {
    z <- as.matrix(readRDS(saved))
    if (!anyDuplicated(rownames(z)) && all(ids %in% rownames(z)) && all(ranks %in% colnames(z))) {
      flags$Saved_differs <- rowSums(different(raw$tax,z[ids,ranks,drop=FALSE]))>0
    } else warning("Saved COI matrix could not be aligned by OTU ID.")
  } else message("Saved COI matrix unavailable for baseline verification.")
  changes <- data.frame(Check=names(flags), OTUs=colSums(flags[e,,drop=FALSE]),
    Reads=vapply(flags,function(f) sum(w[f]),numeric(1)),row.names=NULL)
  changes$Read_pct <- round(100*changes$Reads/sum(w),3)

  # Separate named-taxon summaries from database choice. Mask ambiguous species
  # identically on both sides only AFTER both integrations have finished.
  named <- function(z) {
    z[] <- trimws(gsub("[[:space:]_]+"," ",z))
    z[grepl("incertae sedis",z,ignore.case=TRUE)] <- NA_character_
    bad <- grepl("(^| )(sp|spp|cf|aff)[.]?( |$)|uncultured|unidentified|unclassified|unknown",
                 z[,"Species"],ignore.case=TRUE)
    z[bad,"Species"] <- NA_character_
    z
  }
  a <- named(post)
  b <- named(pre$tax)
  by_rank <- do.call(rbind,lapply(ranks,function(r) {
    x <- a[,r]; y <- b[,r]
    gain <- is.na(x) & !is.na(y)
    loss <- !is.na(x) & is.na(y)
    swap <- !is.na(x) & !is.na(y) & x!=y
    data.frame(Rank=r, Gained=sum(e & gain), Lost=sum(e & loss), Replaced=sum(e & swap),
      Changed_reads=sum(w[gain|loss|swap]), Richness_post=length(unique(x[e & !is.na(x)])),
      Richness_pre=length(unique(y[e & !is.na(y)])))
  }))
  details <- data.frame(OTU=ids, EnvReads=w, flags, Old_group=old$Group, New_group=new$Group,
     Old_db=old$Selected_database, New_db=new$Selected_database,
     Old_genus=a[,"Genus"], New_genus=b[,"Genus"],
     Old_species=a[,"Species"], New_species=b[,"Species"],row.names=NULL)
  list(changes=changes, by_rank=by_rank,details=details[order(-w),],
       original=raw, cleaned_after=post, cleaned_before=pre)
})
print(coi_audit$changes,row.names=FALSE)
print(coi_audit$by_rank,row.names=FALSE)

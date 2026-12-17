is_unassigned <- function(x) {
  is.na(x) | tolower(trimws(as.character(x))) %in%
    c("", "na", "n/a", "nan", "null", "none", "unknown", "unclassified",
      "unassigned", "unidentified", "uncultured")
}

# Only use names reviewed for this project. Keep the input matrix in the audit.
normalise_taxonomy <- function(tax, marker, exclude_incertae = TRUE) {
  stopifnot(is.matrix(tax), is.character(tax), !is.null(rownames(tax)),
            !anyDuplicated(rownames(tax)), all(c("Genus","Species") %in% colnames(tax)))
  tax[] <- trimws(tax)
  tax[is_unassigned(tax)] <- NA_character_
  if (marker == "18S") {
    tax[] <- sub(":(nucl|plas|mito|apic|chrom)$", "", tax)
    fix <- tax[, "Genus"] %in% "Phalachroma" &
      gsub("_", " ", tax[, "Species"]) %in% c("Phalacroma oxytoxoides", "Phalacroma rotundatum")
    tax[fix, "Genus"] <- "Phalacroma"
  }
  if (marker %in% c("18S","COI")) tax[grepl("(^|_)X+$", tax)] <- NA_character_
  if (marker == "COI") {
    fix <- tax[, "Phylum"] %in% "BlastocladiomycotaX_" &
      tax[, "Class"] %in% "Blastocladiomycetes" & tax[, "Order"] %in% "Blastocladiales"
    tax[fix, "Phylum"] <- "Blastocladiomycota"
    tax[tax[, "Genus"] %in% c("Pseudo_nitzschia","Pseudonitzschia"), "Genus"] <- "Pseudo-nitzschia"
  }
  if (marker == "rbcL") {
    classes <- c("Bacillariophyceae", "Biddulphiophyceae", "Coscinodiscophyceae",
      "Fragilariophyceae", "Leptocylindrophyceae", "Melosirophyceae",
      "Plagiogrammaphyceae", "Striatellaphyceae", "Thalassiosirophyceae")
    families <- c("Lauderiaceae", "Heliopeltaceae", "Skeletonemataceae",
      "Asterolampraceae", "Triceratiaceae", "Stephanodiscaceae", "Entomoneidaceae")
    fill <- is.na(tax[, "Phylum"]) &
      (tax[, "Class"] %in% classes | tax[, "Family"] %in% families)
    tax[fill, "Phylum"] <- "Bacillariophyta"
    fix <- tax[, "Genus"] %in% "Biddulphia" &
      gsub("_"," ",tax[, "Species"]) %in% "Neobrightwellia alternans"
    tax[fix, "Genus"] <- "Neobrightwellia"
  }
  if (exclude_incertae)
    tax[grepl("incertae[ _]+sedis",tax,ignore.case=TRUE)] <- NA_character_
  g <- tax[, "Genus"]
  s <- trimws(gsub("[ _]+", " ", tax[, "Species"]))
  unknown <- grepl("(^| )(sp|spp|aff|cf)[.]?($| )|(^| )(unknown|unclassified|uncultured|unidentified)($| )",
                   s, ignore.case=TRUE)
  s[unknown] <- NA_character_
  if (marker %in% c("16S","ITS")) {
    bare <- !is.na(s) & grepl("^[a-z][a-z-]*$", s)
    ok <- bare & !is.na(g) & !grepl("(^|_)X+$|incertae[ _]+sedis",g,ignore.case=TRUE)
    if (any(ok)) s[ok] <- paste(g[ok],s[ok])
    s[bare & !ok] <- NA_character_
  }
  if (marker == "18S") {
    s <- sub("^(Micromonas (commoda|bravo)) [AB][0-9]+$", "\\1", s)
    s <- sub("^(Chaetoceros [a-z]+)-[0-9]+$", "\\1", s)
    s[grepl("/| clade |^Gigartacon-C1 ",s,ignore.case=TRUE)] <- NA_character_
  }
  if (marker == "COI") {
    lookup <- c("Acartia Acartiura clausi"="Acartia clausii",
      "Acartia Acartiura clausii"="Acartia clausii", "Acartia clausi"="Acartia clausii",
      "Tomopteris Johnstonella helgolandica"="Tomopteris helgolandica",
      "Schizomavella Schizomavella linearis"="Schizomavella linearis",
      "Nephasoma Nephasoma rimicola"="Nephasoma rimicola",
      "Pseudo nitzschia multistriata"="Pseudo-nitzschia multistriata",
      "Processa nouveli holthuisi"="Processa nouveli", "Tricolia pullus picta"="Tricolia picta")
    idx <- match(s,names(lookup))
    s[!is.na(idx)] <- unname(lookup[idx[!is.na(idx)]])
  }
  if (marker == "rbcL") s <- sub("^([^ ]+ [^ ]+) var[.] .+$","\\1",s)
  tax[, "Species"] <- s
  tax
}

# Save the source label, including organelle tags, separately from the analysis.
prepare_taxonomy <- function(tax, marker, platform) {
  out <- normalise_taxonomy(tax, marker)
  stopifnot(identical(dimnames(tax),dimnames(out)),
            identical(out,normalise_taxonomy(out,marker)))
  folder <- file.path("data",platform)
  dir.create(folder, recursive=TRUE, showWarnings=FALSE)
  saveRDS(list(original=tax, analytical=out),
          file.path(folder,paste0(marker,"_labels.rds")))
  out
}

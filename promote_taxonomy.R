# Run once from the root of the reviewed ICP taxonomy revision.
# Only the listed harmonised outputs are promoted. No recursive deletion.
local({
# Stage all replacements before altering any destination.
commit_files <- function(from, to) {
  stopifnot(length(from)==length(to), all(file.exists(from)), !anyDuplicated(to))
  for (d in unique(dirname(to))) if (!dir.exists(d)) dir.create(d,recursive=TRUE)
  temp_paths <- function(tag) vapply(dirname(to), function(d) tempfile(tag,tmpdir=d), character(1))
  staged <- temp_paths(".new-")
  previous <- temp_paths(".previous-")
  moved <- installed <- rep(FALSE,length(to))
  done <- FALSE
  on.exit({
    if (!done) {
      for(i in rev(seq_along(to))) {
        if(installed[i]) file.remove(to[i])
        if(moved[i] && !file.rename(previous[i],to[i]))
          warning("Restore manually from ", previous[i])
      }
    } else if(any(moved)) {
      if(!all(file.remove(previous[moved]))) warning("Some temporary files could not be removed.")
    }
    unlink(staged)
  })
  hashes <- unname(tools::md5sum(from))
  stopifnot(!anyNA(hashes), all(file.copy(from,staged)),
            identical(hashes,unname(tools::md5sum(staged))))
  for(i in seq_along(to)) {
    if(file.exists(to[i])) {
      if(dir.exists(to[i]) || !file.rename(to[i],previous[i])) stop("Cannot move ",to[i])
      moved[i] <- TRUE
    }
    if(!file.rename(staged[i],to[i])) stop("Cannot install ",to[i])
    installed[i] <- TRUE
  }
  stopifnot(identical(hashes,unname(tools::md5sum(to))))
  done <- TRUE
}
root <- "data/harmonised"
platforms <- c("illumina","nanopore")
markers <- c("16S","18S","COI","ITS","rbcL")
coi <- c(illumina="data/Illumina/COI_taxa.rds",
         nanopore="data/nanopore/COI/taxa_COI_final.rds")
scripts <- c("illumina_short.qmd","ont_short.qmd","illumina_vs_ont_short.qmd",
             "R/taxonomy_helpers.R","R/coi_taxonomy_helpers.R","rebuild_taxonomy.R")
if(file.exists("TAXONOMY_NOTES.md")) scripts <- c(scripts,"TAXONOMY_NOTES.md")
if (!file.exists("_quarto.yml") || !all(file.exists(scripts)))
  stop("Run from the Quarto project root with the reviewed taxonomy revision installed.")
if (!dir.exists(root)) stop("No data/harmonised folder. Nothing changed.")
if (!requireNamespace("phyloseq", quietly=TRUE)) stop("Install phyloseq in the project environment.")
counts <- function(ps) {
  z <- as(phyloseq::otu_table(ps),"matrix")
  if (!phyloseq::taxa_are_rows(ps)) z <- t(z)
  z
}
plan <- character()
for (p in platforms) {
  folder <- file.path(root,p)
  target <- file.path("data",p)
  ms <- if(p=="illumina") c(markers,"MiFish") else markers
  files <- c("phyloseq_objects.rds","COI_selection.tsv",paste0(ms,"_labels.rds"))
  if(p=="nanopore") files <- c(files,file.path("phyloseq",paste0("ps_",markers,".rds")))
  plan <- c(plan,setNames(file.path(target,files),file.path(folder,files)),
            setNames(unname(coi[p]),file.path(folder,"COI_selected.rds")))
}
if (file.exists(file.path(root,"checks.csv")))
  plan <- c(plan,setNames("data/taxonomy_checks.csv",file.path(root,"checks.csv")))
missing <- names(plan)[!file.exists(names(plan))]
if(length(missing)) stop("Missing reviewed files. No changes made. ",paste(missing,collapse=", "))
if(any(file.info(names(plan))$size==0)) stop("Empty source file. No changes made.")
if (any(dir.exists(plan))) stop("Unexpected directory at a target path.")
check_platform <- function(p) {
  d <- file.path(root,p)
  f <- "phyloseq_objects.rds"
  ps <- readRDS(file.path(d,f))
  base <- file.path("data",p,f)
  old <- if (file.exists(base)) readRDS(base) else NULL
  mm <- if(p=="illumina") c(markers,"MiFish") else markers
  for(m in mm) {
    x <- counts(ps[[m]])
    stopifnot(ncol(x)==35,all(is.finite(x)),all(x>=0))
    tx <- as(phyloseq::tax_table(ps[[m]]),"matrix")
    labels <- readRDS(file.path(d,paste0(m,"_labels.rds")))
    stopifnot(identical(tx,labels$analytical[rownames(tx),,drop=FALSE]))
    if(!is.null(old)) {
      prev <- counts(old[[m]])
      if(!setequal(rownames(x),rownames(prev)) || !setequal(colnames(x),colnames(prev)) ||
         !all(x==prev[rownames(x),colnames(x),drop=FALSE]))
        stop("Count mismatch for ",p," ",m,". No files changed.")
    }
    if(p=="nanopore") {
      single <- readRDS(file.path(d,"phyloseq",paste0("ps_",m,".rds")))
      stopifnot(identical(counts(single),x),identical(as(phyloseq::tax_table(single),"matrix"),tx))
    }
  }
  selected <- readRDS(file.path(d,"COI_selected.rds"))
  stopifnot(is.matrix(selected),!anyDuplicated(rownames(selected)),ncol(selected)==6L)
  if (file.exists(coi[p])) {
    before <- readRDS(coi[p])
    if(!setequal(rownames(before),rownames(selected)))
      stop("COI identifiers differ at ",coi[p],". No changes made.")
  }
}
invisible(lapply(platforms,check_platform))
# Retain local edits. Replace only known path fragments in the reviewed sources.
patch <- function(file) {
  x <- readLines(file,warn=FALSE,encoding="UTF-8")
  replace_text <- function(a,b) {
    if(!any(grepl(a,x,fixed=TRUE))) stop("Unexpected revision in ",file,". Missing ",a)
    x <<- gsub(a,b,x,fixed=TRUE)
  }
  if(file=="TAXONOMY_NOTES.md") {
    x <- c("# ICP – ONT | Active taxonomy exports","",
       "The reviewed objects now use the original platform paths. Run source(\"rebuild_taxonomy.R\") to refresh the five pages. The rebuild compares counts with the exports read before rendering. See data/taxonomy_checks.csv.",
       "Selected COI matrices use data/Illumina/COI_taxa.rds and data/nanopore/COI/taxa_COI_final.rds. Per-marker label records and COI_selection.tsv live beside the platform phyloseq exports. The raw reference matrices remain unchanged.","",
       x[seq.int(match("## Decisions affecting interpretation",x),length(x))])
  } else if(file=="rebuild_taxonomy.R") {
    replace_text('file.path("data","harmonised",platform)','file.path("data",platform)')
    replace_text('data/harmonised/checks.csv','data/taxonomy_checks.csv')
    replace_text('  for (p in c("illumina_coi_taxonomy"',paste0(
      '  previous <- lapply(c(illumina="illumina",nanopore="nanopore"),function(p) {\n',
      '    f <- file.path("data",p,"phyloseq_objects.rds")\n',
      '    if(file.exists(f)) readRDS(f) else NULL\n  })\n',
      '  for (p in c("illumina_coi_taxonomy"'))
    x <- x[!grepl('    original <- file.path("data",platform,"phyloseq_objects.rds")',x,fixed=TRUE)]
    replace_text('old <- if(file.exists(original)) readRDS(original) else NULL','old <- previous[[platform]]')
  } else if(file=="R/coi_taxonomy_helpers.R") {
    replace_text('file.path("data","harmonised",platform)','file.path("data",platform)')
    replace_text('saveRDS(res$tax,file.path(folder,"COI_selected.rds"))',
      paste0('path <- switch(platform, illumina="',coi[1],'", nanopore="',coi[2],'", stop("Unknown platform"))\n  saveRDS(res$tax,path)'))
  } else if(file=="R/taxonomy_helpers.R") {
    replace_text('file.path("data","harmonised",platform)','file.path("data",platform)')
  } else {
    if(file=="illumina_vs_ont_short.qmd") {
      replace_text('file.path("data", "harmonised", tolower(platform)', 'file.path("data", tolower(platform)')
    } else {
      p <- if(file=="illumina_short.qmd") "illumina" else "nanopore"
      replace_text(paste0("data/harmonised/",p,"/COI_selected.rds"),coi[p])
      replace_text("The revised exports are under `data/harmonised/`.","The current exports use the standard platform paths.")
    }
    replace_text("data/harmonised/","data/")
  }
  if(any(grepl('data/harmonised|"harmonised"|COI_selected[.]rds',x)))
    stop("Unresolved path in ",file)
  if(endsWith(file,".R")) parse(text=x)
  x
}
temp <- vapply(scripts,function(s) tempfile("icp-"),character(1))
for(i in seq_along(scripts)) writeLines(enc2utf8(patch(scripts[i])),temp[i],useBytes=TRUE)
commit_files(c(names(plan),unname(temp)),c(unname(plan),scripts))
unlink(temp)
# Only delete verified source files. Leave any unrelated files and non-empty directories.
stopifnot(identical(unname(tools::md5sum(names(plan))), unname(tools::md5sum(plan))))
if(!all(file.remove(names(plan)))) warning("Some redundant files could not be removed.")
dirs <- unique(c(dirname(names(plan)),root))
for(d in dirs[order(nchar(d),decreasing=TRUE)]) {
  if(dir.exists(d) && !length(list.files(d,all.files=TRUE,no..=TRUE)))
    unlink(d,recursive=TRUE)
}
message("Promoted ",length(plan)," outputs and updated ",length(scripts)," source files. No render needed.")
if(dir.exists(root)) message("Unrecognised files were left in place: ",paste(list.files(root,recursive=TRUE,all.files=TRUE),collapse=", "))
})

# Run from the existing project root. Stop if any dependency fails.
local({
  stopifnot(file.exists("_quarto.yml"), nzchar(Sys.which("quarto")))
  render <- function(page) {
    message("Rendering ",page)
    status <- system2("quarto", c("render",page,"--cache-refresh"))
    if (status != 0L) stop("Render failed for ", page)
  }
  previous <- lapply(c(illumina="illumina",nanopore="nanopore"),function(p) {
    f <- file.path("data",p,"phyloseq_objects.rds")
    if(file.exists(f)) readRDS(f) else NULL
  })
  for (p in c("illumina_coi_taxonomy","nanopore_coi_taxonomy","illumina_short","ont_short"))
    render(paste0(p,".qmd"))

  if (!requireNamespace("phyloseq", quietly=TRUE)) stop("phyloseq is required.")
  checks <- lapply(c("illumina","nanopore"),function(platform) {
    folder <- file.path("data",platform)
    ps <- readRDS(file.path(folder,"phyloseq_objects.rds"))
    old <- previous[[platform]]
    counts <- function(x) {
      z <- as(phyloseq::otu_table(x),"matrix")
      if (!phyloseq::taxa_are_rows(x)) z <- t(z)
      z
    }
    do.call(rbind,lapply(c("16S","18S","COI","ITS","rbcL"),function(m) {
      mat <- counts(ps[[m]])
      tax <- as(phyloseq::tax_table(ps[[m]]),"matrix")
      source_labels <- readRDS(file.path(folder,paste0(m,"_labels.rds")))
      same <- NA
      if (!is.null(old)) {
        base <- counts(old[[m]])
        same <- setequal(rownames(mat),rownames(base)) && setequal(colnames(mat),colnames(base)) &&
          all(mat==base[rownames(mat),colnames(mat),drop=FALSE])
        if (!same) stop("Counts differ from earlier export for ",platform," ",m,". Review input versions.")
      }
      tax <- tax[rownames(mat),,drop=FALSE]
      stopifnot(identical(tax,source_labels$analytical[rownames(mat),,drop=FALSE]))
      env <- grepl("sample[0-9]+",colnames(mat))
      stopifnot(sum(env)==33,ncol(mat)==35)
      w <- rowSums(mat[,env,drop=FALSE])
      raw <- source_labels$original[rownames(mat),,drop=FALSE]
      tagged <- apply(raw,1,function(v) any(grepl(":(nucl|plas|apic|mito|chrom)$",v)))
      data.frame(Platform=platform,Marker=m,Same_counts=same,Env_reads=sum(w),
        Tagged_reads=sum(w[tagged]),Environmental_features=sum(w>0),
        Genera=length(unique(na.omit(tax[w>0,"Genus"]))),
        Species=length(unique(na.omit(tax[w>0,"Species"]))))
    }))
  })
  checks <- do.call(rbind,checks)
  print(checks,row.names=FALSE)
  write.csv(checks,"data/taxonomy_checks.csv",row.names=FALSE)
  render("illumina_vs_ont_short.qmd")
})

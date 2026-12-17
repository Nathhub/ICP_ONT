# ICP – ONT | Active taxonomy exports

The reviewed objects now use the original platform paths. Run source("rebuild_taxonomy.R") to refresh the five pages. The rebuild compares counts with the exports read before rendering. See data/taxonomy_checks.csv.
Selected COI matrices use data/Illumina/COI_taxa.rds and data/nanopore/COI/taxa_COI_final.rds. Per-marker label records and COI_selection.tsv live beside the platform phyloseq exports. The raw reference matrices remain unchanged.

## Decisions affecting interpretation

Genus-qualified labels distinguish 16S and ITS epithets. PR2 genus groups are retained, so counts describe reference labels. Terminal unresolved placeholders and ambiguous species become missing at that rank. Incertae sedis is excluded by default. The comparison sensitivity option restores these labels from the saved inputs. Raw tags remain in original matrices. The main analysis includes nucleomorph and plastid-labelled reads under their organism names. Review tagged reads separately before interpreting nuclear 18S. A tag alone does not validate organism identity.

Species-level aggregation combines Micromonas and Chaetoceros numbered lineages, named varieties and Processa subspecies under the corresponding species. The Heterocapsa alternatives, clade-only assignments and provisional Gigartacon-C1 label remain unresolved at species rank. The reference species field is preserved separately. Subgenera are omitted in the reviewed COI keys. Check Acartia clausii and Tricolia picta against the project database version. The BlastocladiomycotaX_ spelling correction requires concordant class and order. These are analytical choices, not new sequence identifications.

## Reference links

- [PR2 organelle tags](https://pr2database.github.io/pr2database/news/)
- [PR2 rank conventions](https://pr2-database.org/eukref/pipeline_guidelines/)
- [WoRMS Acartia](https://www.marinespecies.org/aphia.php?p=taxlist&tName=Acartia+clausi)
- [WoRMS Tricolia](https://www.marinespecies.org/aphia.php?p=taxlist&tName=Tricolia+pullus)
- [WoRMS Tomopteris](https://www.marinespecies.org/aphia.php?p=taxlist&tName=Tomopteris)
- [WoRMS Nephasoma](https://www.marinespecies.org/aphia.php?p=taxlist&tName=Nephasoma)
- [Neobrightwellia revision](https://www.sciencedirect.com/science/article/abs/pii/S0377839822001025)

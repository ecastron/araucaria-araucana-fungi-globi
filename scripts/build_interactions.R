# Build interactions.tsv: fungal endophytes (ITS1 ASVs) recorded on Araucaria araucana trees.
#
# One row = one fungal ASV detected on one tree in one compartment (needle, branch, root).
# Inputs are the released files of the population genomics archive (tag v1.2.4,
# concept DOI 10.5281/zenodo.24357836), downloaded on first run.
#
# Filters (see README for the reasoning):
#   1. Per library, against index cross-talk: an ASV counts only with >= 2 reads
#      and >= 0.1% of the library's reads.
#   2. Libraries of the same tree and compartment are merged; the tree is the unit.
#   3. Repeatability: needle and branch records need the ASV in >= 2 trees of the same
#      stand and compartment; root records need it in >= 2 root trees range-wide,
#      because stands hold only 1 to 4 root trees.
# The evidence behind every row is kept in extra columns so users can re-filter.
#
# Run from the repository root:  Rscript scripts/build_interactions.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
})

min_reads      <- 2
min_rel        <- 0.001
min_trees      <- 2
source_tag     <- "v1.2.4"
source_repo    <- "https://raw.githubusercontent.com/ecastron/araucaria-araucana-popgen"

# ---- inputs -----------------------------------------------------------------
dir.create("inputs", showWarnings = FALSE)
inputs <- c(counts   = "data/its1_asv_counts.csv.gz",
            taxonomy = "data/its1_asv_taxonomy.csv.gz",
            runs     = "metadata/sra_runs_amplicon.csv")
local_paths <- file.path("inputs", basename(inputs))
names(local_paths) <- names(inputs)
walk2(inputs, local_paths, \(remote, local) {
  if (!file.exists(local)) {
    download.file(paste(source_repo, source_tag, remote, sep = "/"), local, mode = "wb", quiet = TRUE)
  }
})

runs <- read_csv(local_paths[["runs"]], show_col_types = FALSE) |>
  filter(amplicon == "ITS")
counts <- read_csv(local_paths[["counts"]], show_col_types = FALSE)
taxonomy <- read_csv(local_paths[["taxonomy"]], show_col_types = FALSE)

stopifnot(
  # tree_id must identify one tree with one location, or merging libraries is wrong
  runs |> distinct(tree_id, site_code, latitude, longitude) |> count(tree_id) |> pull(n) |> max() == 1,
  all(counts$run_accession %in% runs$run_accession)
)

# ---- taxonomy: strip rank prefixes and take the lowest assigned rank as the name ----
ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
taxonomy <- taxonomy |>
  mutate(across(all_of(ranks), \(x) na_if(sub("^[a-z]__", "", x), ""))) |>
  # UNITE placeholders such as "Fungi_gen_Incertae_sedis" are not names
  mutate(across(all_of(ranks), \(x) if_else(grepl("Incertae_sedis|_unidentified|^unidentified", x), NA_character_, x))) |>
  mutate(
    taxonName = case_when(
      !is.na(Species) & !is.na(Genus) ~ paste(Genus, Species),
      !is.na(Genus)  ~ Genus,
      !is.na(Family) ~ Family,
      !is.na(Order)  ~ Order,
      !is.na(Class)  ~ Class,
      !is.na(Phylum) ~ Phylum,
      TRUE ~ NA_character_
    ),
    taxonRank = case_when(
      !is.na(Species) & !is.na(Genus) ~ "species",
      !is.na(Genus)  ~ "genus",
      !is.na(Family) ~ "family",
      !is.na(Order)  ~ "order",
      !is.na(Class)  ~ "class",
      !is.na(Phylum) ~ "phylum",
      TRUE ~ NA_character_
    )
  )

# ---- filter 1: per library ----------------------------------------------------
long <- counts |>
  pivot_longer(-run_accession, names_to = "asv", values_to = "reads") |>
  group_by(run_accession) |>
  mutate(library_reads = sum(reads)) |>
  ungroup() |>
  filter(reads > 0)

lib_pass <- long |>
  filter(reads >= min_reads, reads / library_reads >= min_rel)

# ---- filter 2: merge libraries to tree x compartment ---------------------------
tree_meta <- runs |>
  filter(run_accession %in% counts$run_accession) |>
  group_by(tree_id, compartment) |>
  summarize(
    site_code = first(site_code), site_name = first(site_name), cordillera = first(cordillera),
    latitude = first(latitude), longitude = first(longitude), altitude_m = first(altitude_m),
    collection_date = first(collection_date),
    runs = paste(sort(run_accession), collapse = "|"),
    biosamples = paste(sort(unique(biosample)), collapse = "|"),
    n_libraries = n(),
    .groups = "drop"
  )
tree_reads <- long |>
  distinct(run_accession, library_reads) |>
  inner_join(runs |> select(run_accession, tree_id, compartment), by = "run_accession") |>
  group_by(tree_id, compartment) |>
  summarize(tree_reads = sum(library_reads), .groups = "drop")

detections <- lib_pass |>
  inner_join(runs |> select(run_accession, tree_id, compartment), by = "run_accession") |>
  group_by(tree_id, compartment, asv) |>
  summarize(reads = sum(reads), .groups = "drop") |>
  inner_join(tree_meta, by = c("tree_id", "compartment")) |>
  inner_join(tree_reads, by = c("tree_id", "compartment"))

# ---- filter 3: repeatability across trees --------------------------------------
detections <- detections |>
  group_by(site_code, compartment, asv) |>
  mutate(treesWithAsvInStand = n_distinct(tree_id)) |>
  group_by(compartment, asv) |>
  mutate(treesWithAsvRangewide = n_distinct(tree_id),
         standsWithAsvRangewide = n_distinct(site_code)) |>
  ungroup() |>
  left_join(tree_meta |> count(site_code, compartment, name = "treesSampledInStand"),
            by = c("site_code", "compartment")) |>
  mutate(passes = if_else(compartment == "root",
                          treesWithAsvRangewide >= min_trees,
                          treesWithAsvInStand >= min_trees))

# Sensitivity of the record count to the repeatability threshold, for the README and slide
sensitivity <- map_dfr(1:3, \(k) {
  detections |>
    filter(if_else(compartment == "root", treesWithAsvRangewide >= k, treesWithAsvInStand >= k)) |>
    inner_join(taxonomy |> filter(!is.na(taxonName)), by = "asv") |>
    summarize(min_trees = k, records = n(), asvs = n_distinct(asv),
              families = n_distinct(Family, na.rm = TRUE), genera = n_distinct(Genus, na.rm = TRUE),
              trees = n_distinct(tree_id))
})

kept <- detections |>
  filter(passes) |>
  inner_join(taxonomy, by = "asv") |>
  # ASVs named only to kingdom carry no information about who the fungus is
  filter(!is.na(taxonName))

# ---- GloBI table ---------------------------------------------------------------
citation <- paste(
  "Alarcón, J., Márquez, S., Teunisse, G., Mendoza, C., Meneses, C., Baldini, A., Parra, P.,",
  "Zamora, P., Boehmwald, F., & Castro-Nallar, E. (2020). Sequences of endophytic fungal and",
  "bacterial communities from Araucaria araucana in the Coastal and Andes mountain ranges, Chile.",
  "Microbiology Resource Announcements, 9, e00544-20. https://doi.org/10.1128/MRA.00544-20"
)
body_part <- c(needle = "needle", branch = "branch", root = "root")

interactions <- kept |>
  arrange(site_code, tree_id, compartment, desc(reads)) |>
  transmute(
    sourceOccurrenceId = paste("araucaria-its1", tree_id, compartment, asv, sep = ":"),
    sourceTaxonId = "",
    sourceTaxonName = taxonName,
    sourceTaxonRank = taxonRank,
    sourceTaxonKingdomName = Kingdom,
    sourceTaxonPhylumName = Phylum,
    sourceTaxonClassName = Class,
    sourceTaxonOrderName = Order,
    sourceTaxonFamilyName = Family,
    sourceTaxonGenusName = Genus,
    sourceTaxonSpecificEpithetName = if_else(taxonRank == "species", Species, NA_character_),
    interactionTypeId = "http://purl.obolibrary.org/obo/RO_0002454",
    interactionTypeName = "hasHost",
    targetOccurrenceId = paste("araucaria-its1", tree_id, sep = ":"),
    targetTaxonId = "",
    targetTaxonName = "Araucaria araucana",
    targetTaxonFamilyName = "Araucariaceae",
    targetTaxonGenusName = "Araucaria",
    targetTaxonSpecificEpithetName = "araucana",
    targetBodyPartName = body_part[compartment],
    habitatName = paste("Araucaria araucana forest,", if_else(cordillera == "Costa", "Coastal", cordillera), "Range"),
    localityId = paste("araucaria-stand", site_code, sep = ":"),
    localityName = paste0(site_name, ", Chile"),
    decimalLatitude = latitude,
    decimalLongitude = longitude,
    altitude = altitude_m,
    observationDateTime = collection_date,
    basisOfRecord = "MaterialSample",
    referenceDoi = "10.1128/MRA.00544-20",
    referenceUrl = "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA517193",
    referenceCitation = citation,
    # evidence columns, kept so others can apply stricter or looser rules
    asvId = asv,
    sraRunAccessions = runs,
    biosampleAccessions = biosamples,
    librariesMerged = n_libraries,
    asvReadsInTree = reads,
    readsInTree = tree_reads,
    asvShareOfTreeReads = signif(reads / tree_reads, 4),
    treesWithAsvInStand,
    treesSampledInStand,
    treesWithAsvRangewide,
    standsWithAsvRangewide,
    evidenceRule = if_else(compartment == "root",
                           "ITS1 ASV in surface-sterilized root; >=2 reads and >=0.1% of library; >=2 root trees range-wide",
                           paste0("ITS1 ASV in surface-sterilized ", compartment,
                                  "; >=2 reads and >=0.1% of library; >=2 trees in the same stand and compartment"))
  )

# ---- checks ---------------------------------------------------------------------
stopifnot(
  !anyDuplicated(interactions$sourceOccurrenceId),
  all(interactions$asvShareOfTreeReads > 0 & interactions$asvShareOfTreeReads <= 1),
  all(!is.na(interactions$decimalLatitude) & !is.na(interactions$decimalLongitude)),
  all(interactions$decimalLatitude < -36 & interactions$decimalLatitude > -40),
  all(interactions$sourceTaxonKingdomName == "Fungi")
)

write_tsv(interactions, "interactions.tsv", na = "")

dir.create("summary", showWarnings = FALSE)

# How many detections each step removes, for the README and the meeting slide
step <- function(label, n_detections, n_asvs, unit) tibble(step = label, unit = unit, detections = n_detections, asvs = n_asvs)
funnel <- bind_rows(
  step("ASV reads in a library", nrow(long), n_distinct(long$asv), "library"),
  step("Cross-talk filter (>=2 reads, >=0.1% of library)", nrow(lib_pass), n_distinct(lib_pass$asv), "library"),
  step("Libraries merged to tree and compartment", nrow(detections), n_distinct(detections$asv), "tree x compartment"),
  step("Repeatable (>=2 trees)", sum(detections$passes), n_distinct(detections$asv[detections$passes]), "tree x compartment"),
  step("Named below kingdom: GloBI records", nrow(interactions), n_distinct(interactions$asvId), "tree x compartment")
)
write_tsv(funnel, "summary/filter_funnel.tsv")
write_tsv(sensitivity, "summary/threshold_sensitivity.tsv")
interactions |>
  count(targetBodyPartName, name = "records") |>
  left_join(interactions |> group_by(targetBodyPartName) |>
              summarize(asvs = n_distinct(asvId), families = n_distinct(sourceTaxonFamilyName, na.rm = TRUE),
                        trees = n_distinct(targetOccurrenceId)), by = "targetBodyPartName") |>
  write_tsv("summary/records_by_compartment.tsv")
interactions |>
  group_by(sourceTaxonFamilyName) |>
  summarize(records = n(), trees = n_distinct(targetOccurrenceId), stands = n_distinct(localityId), .groups = "drop") |>
  arrange(desc(trees)) |>
  write_tsv("summary/records_by_family.tsv")

message(sprintf("%d records, %d ASVs, %d families, %d trees, %d stands",
                nrow(interactions), n_distinct(interactions$asvId),
                n_distinct(interactions$sourceTaxonFamilyName, na.rm = TRUE),
                n_distinct(interactions$targetOccurrenceId), n_distinct(interactions$localityId)))

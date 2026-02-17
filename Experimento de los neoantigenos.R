# -------------------- 0) Configuración --------------------------
work_dir <- "C:/Users/Karina/Desktop/Doc Salud Pública/Tesis/Tesis"
setwd(work_dir)
ensure_pkg <- function(pkg, bioc = FALSE){
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, dependencies = TRUE)
    }
  }
  suppressPackageStartupMessages(
    library(pkg, character.only = TRUE)
  )
}
ensure_pkg("readr")
ensure_pkg("dplyr")
ensure_pkg("stringr")
ensure_pkg("biomaRt", bioc = TRUE)
maf_path <- "mel_mskimpact_2020_extracted/mel_mskimpact_2020/data_mutations.txt"
stopifnot(file.exists(maf_path))

mut <- readr::read_tsv(
  maf_path,
  comment = "#",
  guess_max = 200000,
  show_col_types = FALSE
)

dim(mut)
head(mut[, c("Hugo_Symbol","Variant_Classification","HGVSp_Short")])

keep_classes <- c(
  "Missense_Mutation",
  "Frame_Shift_Ins",
  "Frame_Shift_Del",
  "Nonsense_Mutation",
  "In_Frame_Del",
  "In_Frame_Ins"
)

mut_ns <- mut %>%
  dplyr::filter(Variant_Classification %in% keep_classes) %>%
  dplyr::filter(!is.na(HGVSp_Short))

# Verificación rápida
dim(mut_ns)
table(mut_ns$Variant_Classification)
head(mut_ns$HGVSp_Short, 10)

pattern_snv <- "^p\\.[A-Z][0-9]+[A-Z]$"

tmp <- mut_ns %>%
  dplyr::filter(stringr::str_detect(HGVSp_Short, pattern_snv)) %>%
  dplyr::mutate(
    pos = as.integer(stringr::str_replace(HGVSp_Short, "^p\\.[A-Z]([0-9]+)[A-Z]$", "\\1")),
    ref = stringr::str_replace(HGVSp_Short, "^p\\.([A-Z])[0-9]+[A-Z]$", "\\1"),
    alt = stringr::str_replace(HGVSp_Short, "^p\\.[A-Z][0-9]+([A-Z])$", "\\1")
  )

# Verificación del paso
dim(tmp)
head(tmp %>% dplyr::select(Hugo_Symbol, HGVSp_Short, ref, pos, alt), 10)
summary(tmp$pos)


ensembl <- biomaRt::useEnsembl(
  biomart = "genes",
  dataset = "hsapiens_gene_ensembl"
)

genes_all <- unique(tmp$Hugo_Symbol)
length(genes_all)
head(genes_all, 10)


seqs_all <- biomaRt::getSequence(
  id = genes_all,
  type = "hgnc_symbol",
  seqType = "peptide",
  mart = ensembl
)

dim(seqs_all)
head(seqs_all, 10)


# 3.4.1 Ver cuántas filas trajo biomaRt (opcional pero útil)
dim(seqs_all)

# 3.4.2 Limpiar: quitar "Sequence unavailable" y vacíos
seqs_tbl <- seqs_all %>%
  dplyr::rename(Hugo_Symbol = hgnc_symbol, peptide = peptide) %>%
  dplyr::filter(!is.na(peptide), peptide != "", peptide != "Sequence unavailable") %>%
  dplyr::mutate(len = nchar(peptide)) %>%
  dplyr::group_by(Hugo_Symbol) %>%
  dplyr::slice_max(order_by = len, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(Hugo_Symbol, peptide)

# 3.4.3 Verificación: debe quedar 1 fila por gen (idealmente cercano a 473)
dim(seqs_tbl)
head(seqs_tbl, 5)

tmp2 <- tmp %>%
  dplyr::left_join(seqs_tbl, by = "Hugo_Symbol")

# Verificación del paso
dim(tmp2)

# ¿Cuántas mutaciones quedaron sin proteína?
sum(is.na(tmp2$peptide))

# Ver 10 ejemplos con proteína y 10 sin proteína
head(tmp2 %>% dplyr::filter(!is.na(peptide)) %>% dplyr::select(Hugo_Symbol, HGVSp_Short, pos, peptide), 3)
head(tmp2 %>% dplyr::filter(is.na(peptide)) %>% dplyr::select(Hugo_Symbol, HGVSp_Short, pos), 10)


get_windows <- function(protein_seq, pos, flank = 5) {
  if (is.na(protein_seq) || protein_seq == "" || is.na(pos)) return(character(0))
  n <- nchar(protein_seq)
  if (pos < 1 || pos > n) return(character(0))
  
  start <- max(1, pos - flank)
  end   <- min(n, pos + flank)
  
  center <- substr(protein_seq, start, end)
  
  # Generar 8–11 aa tomando desde el inicio del fragmento
  unique(c(
    if (nchar(center) >= 8)  substr(center, 1, 8),
    if (nchar(center) >= 9)  substr(center, 1, 9),
    if (nchar(center) >= 10) substr(center, 1, 10),
    if (nchar(center) >= 11) substr(center, 1, 11)
  ))
}

# Solo mutaciones con proteína disponible
tmp2_ok <- tmp2 %>% dplyr::filter(!is.na(peptide))

pep_list <- lapply(seq_len(nrow(tmp2_ok)), function(i) {
  ws <- get_windows(tmp2_ok$peptide[i], tmp2_ok$pos[i], flank = 5)
  if (length(ws) == 0) return(NULL)
  
  data.frame(
    Hugo_Symbol = tmp2_ok$Hugo_Symbol[i],
    Tumor_Sample_Barcode = tmp2_ok$Tumor_Sample_Barcode[i],
    HGVSp_Short = tmp2_ok$HGVSp_Short[i],
    pos = tmp2_ok$pos[i],
    peptide = ws,
    stringsAsFactors = FALSE
  )
})

peptides_df <- dplyr::bind_rows(pep_list) %>%
  dplyr::filter(nchar(peptide) >= 8, nchar(peptide) <= 11)

# Verificación del paso
dim(peptides_df)
head(peptides_df, 10)
length(unique(peptides_df$peptide))

write.table(
  unique(peptides_df$peptide),
  file = "peptides.txt",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

file.exists("peptides.txt")
length(readLines("peptides.txt"))

write.table(
  unique(peptides_df$peptide),
  file = "peptides.txt",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

file.exists("peptides.txt")
length(readLines("peptides.txt"))
alleles <- c(
  "HLA-A*02:01","HLA-A*24:02",
  "HLA-B*35:01","HLA-B*39:05",
  "HLA-C*04:01","HLA-C*07:02"
)

length(alleles)
alleles


peps <- readLines("peptides.txt")
length(peps)

# Validar solo 20 aa estándar (sin X, sin *, sin caracteres raros)
peps_clean <- peps[grepl("^[ACDEFGHIKLMNPQRSTVWY]{8,11}$", peps)]
length(peps_clean)

# ¿Cuántos se descartaron?
length(peps) - length(peps_clean)


# 1) Define alelos (si no lo hiciste ya)
alleles <- c(
  "HLA-A*02:01","HLA-A*24:02",
  "HLA-B*35:01","HLA-B*39:05",
  "HLA-C*04:01","HLA-C*07:02"
)

# 2) Crear combinaciones
input_pred <- expand.grid(
  allele = alleles,
  peptide = peps_clean,
  stringsAsFactors = FALSE
)

dim(input_pred)

# 3) Guardar
write.csv(input_pred, "input_mhcflurry.csv", row.names = FALSE)

file.exists("input_mhcflurry.csv")

system("mhcflurry-predict --help")


system('mhcflurry-predict input_mhcflurry.csv --out predicciones_completas.csv --no-flanking --affinity-only')
file.exists("predicciones_completas.csv")


pred_all <- readr::read_csv("predicciones_completas.csv", show_col_types = FALSE)
dim(pred_all)
head(pred_all, 5)


neo <- pred_all %>%
  dplyr::inner_join(peptides_df, by = "peptide") %>%
  dplyr::arrange(mhcflurry_affinity_percentile, mhcflurry_affinity)

# Verificación
dim(neo)
head(neo %>% dplyr::select(allele, peptide, mhcflurry_affinity_percentile, mhcflurry_affinity,
                           Hugo_Symbol, Tumor_Sample_Barcode, HGVSp_Short, pos), 10)

neo_top <- neo %>%
  dplyr::filter(mhcflurry_affinity_percentile <= 2)

# Verificación
dim(neo_top)

# Conteo por alelo (candidatos)
by_allele <- neo_top %>% dplyr::count(allele, name = "candidatos") %>%
  dplyr::arrange(dplyr::desc(candidatos))
by_allele

# ¿Cuántos genes únicos tienen al menos un candidato?
genes_with_candidate <- neo_top %>% dplyr::distinct(Hugo_Symbol) %>% nrow()
genes_total <- peptides_df %>% dplyr::distinct(Hugo_Symbol) %>% nrow()
coverage <- genes_with_candidate / genes_total

genes_with_candidate
genes_total
coverage


neo_unique <- neo_top %>%
  dplyr::arrange(mhcflurry_affinity_percentile, mhcflurry_affinity) %>%
  dplyr::distinct(allele, peptide, .keep_all = TRUE)

dim(neo_unique)


neo_shortlist <- neo_unique %>%
  dplyr::arrange(mhcflurry_affinity_percentile, mhcflurry_affinity) %>%
  dplyr::slice_head(n = 10)

neo_shortlist %>%
  dplyr::select(
    allele, peptide,
    mhcflurry_affinity_percentile, mhcflurry_affinity,
    Hugo_Symbol, Tumor_Sample_Barcode, HGVSp_Short, pos
  )

readr::write_csv(neo_shortlist, "neoantigenos_top10_MSK_melanoma.csv")
file.exists("neoantigenos_top10_MSK_melanoma.csv")

readr::write_csv(by_allele, "neo_candidatos_por_allelo.csv")
file.exists("neo_candidatos_por_allelo.csv")


library(ggplot2)

p_by_allele <- ggplot(by_allele, aes(x = reorder(allele, -candidatos), y = candidatos)) +
  geom_col() +
  geom_text(aes(label = candidatos), vjust = -0.2, size = 3) +
  labs(title = "Candidatos neoantígeno (HLA-I) por alelo (%rank ≤ 2)",
       x = "Alelo HLA-I", y = "Número de candidatos") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("fig_candidatos_por_allelo.png", p_by_allele, width = 8, height = 5, dpi = 300)
file.exists("fig_candidatos_por_allelo.png")


top1_por_gen <- neo_unique %>%
  arrange(mhcflurry_affinity_percentile, mhcflurry_affinity) %>%
  group_by(Hugo_Symbol) %>%
  slice(1) %>%
  ungroup()

readr::write_csv(top1_por_gen, "neo_top1_por_gen.csv")
file.exists("neo_top1_por_gen.csv")


top1_por_gen <- neo_unique %>%
  arrange(mhcflurry_affinity_percentile, mhcflurry_affinity) %>%
  group_by(Hugo_Symbol) %>%
  slice(1) %>%
  ungroup()

readr::write_csv(top1_por_gen, "neo_top1_por_gen.csv")
file.exists("neo_top1_por_gen.csv")


# tmp2 ya tiene: Hugo_Symbol, pos, ref, alt, peptide (proteína)
tmp2_ok <- tmp2 %>% dplyr::filter(!is.na(peptide))

# aa observado en la proteína en esa posición
tmp2_ok <- tmp2_ok %>%
  dplyr::mutate(aa_obs = substr(peptide, pos, pos))

# conservar solo donde aa_obs == ref (match)
tmp2_match <- tmp2_ok %>%
  dplyr::filter(!is.na(aa_obs), aa_obs == ref)

# chequeos
dim(tmp2_ok)
dim(tmp2_match)
table(tmp2_ok$aa_obs == tmp2_ok$ref, useNA = "ifany")


make_mut_windows <- function(protein_seq, pos, ref, alt, lengths = 8:11) {
  if (is.na(protein_seq) || protein_seq == "" || any(is.na(c(pos, ref, alt)))) return(NULL)
  n <- nchar(protein_seq)
  if (pos < 1 || pos > n) return(NULL)
  
  # validar aa ref
  if (substr(protein_seq, pos, pos) != ref) return(NULL)
  
  # construir proteína mutada (cambio puntual)
  mut_seq <- paste0(substr(protein_seq, 1, pos - 1), alt, substr(protein_seq, pos + 1, n))
  
  out <- list()
  
  for (L in lengths) {
    # ventanas que contengan pos: start ∈ [pos-L+1, pos]
    starts <- (pos - L + 1):pos
    starts <- starts[starts >= 1 & (starts + L - 1) <= n]
    if (length(starts) == 0) next
    
    for (s in starts) {
      e <- s + L - 1
      wt_pep  <- substr(protein_seq, s, e)
      mut_pep <- substr(mut_seq,    s, e)
      
      out[[length(out) + 1]] <- data.frame(
        kmer = L,
        start = s,
        end = e,
        wt_peptide = wt_pep,
        mut_peptide = mut_pep,
        stringsAsFactors = FALSE
      )
    }
  }
  dplyr::bind_rows(out)
}

# aplicar a todas las mutaciones (match)
mutpep_list <- lapply(seq_len(nrow(tmp2_match)), function(i){
  df <- make_mut_windows(
    protein_seq = tmp2_match$peptide[i],
    pos = tmp2_match$pos[i],
    ref = tmp2_match$ref[i],
    alt = tmp2_match$alt[i],
    lengths = 8:11
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)
  
  df %>%
    dplyr::mutate(
      Hugo_Symbol = tmp2_match$Hugo_Symbol[i],
      Tumor_Sample_Barcode = tmp2_match$Tumor_Sample_Barcode[i],
      HGVSp_Short = tmp2_match$HGVSp_Short[i],
      pos = tmp2_match$pos[i],
      ref = tmp2_match$ref[i],
      alt = tmp2_match$alt[i]
    )
})

peptides_wtmut <- dplyr::bind_rows(mutpep_list)

# verificación
dim(peptides_wtmut)
head(peptides_wtmut, 10)

# asegurar que WT != MUT (si no cambia, algo anda mal)
mean(peptides_wtmut$wt_peptide == peptides_wtmut$mut_peptide)


rm(list = c("mutpep_list", "peptides_wtmut"), inherits = TRUE)
gc()


for (nm in c("mutpep_list", "peptides_wtmut")) {
  if (exists(nm, envir = .GlobalEnv, inherits = FALSE)) {
    rm(list = nm, envir = .GlobalEnv)
  }
}
gc()


make_one_mut_kmer <- function(protein_seq, pos, ref, alt, L = 9) {
  if (is.na(protein_seq) || protein_seq == "" || any(is.na(c(pos, ref, alt)))) return(NULL)
  n <- nchar(protein_seq)
  if (pos < 1 || pos > n) return(NULL)
  if (substr(protein_seq, pos, pos) != ref) return(NULL)
  
  start <- pos - floor(L/2)
  start <- max(1, min(start, n - L + 1))
  end <- start + L - 1
  if (end > n) return(NULL)
  
  mut_seq <- paste0(substr(protein_seq, 1, pos - 1), alt, substr(protein_seq, pos + 1, n))
  
  data.frame(
    kmer = L,
    start = start,
    end = end,
    wt_peptide  = substr(protein_seq, start, end),
    mut_peptide = substr(mut_seq,    start, end),
    stringsAsFactors = FALSE
  )
}

library(dplyr)

n <- nrow(tmp2_match)
mutpep_list <- vector("list", n)

for (i in seq_len(n)) {
  
  if (i %% 500 == 0) message("Procesadas: ", i, " / ", n)
  
  mutpep_list[[i]] <- tryCatch({
    df <- make_one_mut_kmer(
      protein_seq = tmp2_match$peptide[i],
      pos         = tmp2_match$pos[i],
      ref         = tmp2_match$ref[i],
      alt         = tmp2_match$alt[i],
      L           = 9
    )
    
    if (is.null(df) || nrow(df) == 0) return(NULL)
    
    df %>%
      mutate(
        Hugo_Symbol = tmp2_match$Hugo_Symbol[i],
        Tumor_Sample_Barcode = tmp2_match$Tumor_Sample_Barcode[i],
        HGVSp_Short = tmp2_match$HGVSp_Short[i],
        pos = tmp2_match$pos[i],
        ref = tmp2_match$ref[i],
        alt = tmp2_match$alt[i]
      )
  }, error = function(e) NULL)
}

peptides_wtmut <- bind_rows(mutpep_list)

dim(peptides_wtmut)
head(peptides_wtmut, 5)
mean(peptides_wtmut$wt_peptide == peptides_wtmut$mut_peptide)



valid_aa9 <- "^[ACDEFGHIKLMNPQRSTVWY]{9}$"

mut_unique <- peptides_wtmut %>%
  dplyr::distinct(mut_peptide) %>%
  dplyr::filter(grepl(valid_aa9, mut_peptide)) %>%
  dplyr::pull(mut_peptide)

wt_unique <- peptides_wtmut %>%
  dplyr::distinct(wt_peptide) %>%
  dplyr::filter(grepl(valid_aa9, wt_peptide)) %>%
  dplyr::pull(wt_peptide)

length(mut_unique)
length(wt_unique)

input_mut <- expand.grid(allele = alleles, peptide = mut_unique, stringsAsFactors = FALSE)
input_wt  <- expand.grid(allele = alleles, peptide = wt_unique,  stringsAsFactors = FALSE)

dim(input_mut)
dim(input_wt)

write.csv(input_mut, "input_mhcflurry_MUT_9mer.csv", row.names = FALSE)
write.csv(input_wt,  "input_mhcflurry_WT_9mer.csv",  row.names = FALSE)

file.exists("input_mhcflurry_MUT_9mer.csv")
file.exists("input_mhcflurry_WT_9mer.csv")




system('mhcflurry-predict input_mhcflurry_MUT_9mer.csv --out pred_MUT_9mer.csv --no-flanking --affinity-only')
system('mhcflurry-predict input_mhcflurry_WT_9mer.csv  --out pred_WT_9mer.csv  --no-flanking --affinity-only')

file.exists("pred_MUT_9mer.csv")
file.exists("pred_WT_9mer.csv")





pred_mut <- readr::read_csv("pred_MUT_9mer.csv", show_col_types = FALSE) %>%
  dplyr::rename(
    mut_peptide = peptide,
    rank_mut = mhcflurry_affinity_percentile,
    aff_mut  = mhcflurry_affinity
  )

pred_wt <- readr::read_csv("pred_WT_9mer.csv", show_col_types = FALSE) %>%
  dplyr::rename(
    wt_peptide = peptide,
    rank_wt = mhcflurry_affinity_percentile,
    aff_wt  = mhcflurry_affinity
  )

neo_real <- peptides_wtmut %>%
  dplyr::inner_join(pred_mut, by = c("mut_peptide")) %>%     # une por péptido MUT
  dplyr::left_join(pred_wt,  by = c("wt_peptide","allele")) %>%  # WT por mismo alelo
  dplyr::mutate(delta_rank = rank_wt - rank_mut) %>%
  dplyr::filter(rank_mut <= 2) %>%
  dplyr::filter(is.na(rank_wt) | rank_wt > 5) %>%
  dplyr::arrange(rank_mut, aff_mut, dplyr::desc(delta_rank)) %>%
  dplyr::distinct(allele, mut_peptide, .keep_all = TRUE)

dim(neo_real)

neo_top10_real <- neo_real %>% dplyr::slice_head(n = 10)

neo_top10_real %>%
  dplyr::select(
    allele, mut_peptide, wt_peptide,
    rank_mut, aff_mut, rank_wt, aff_wt, delta_rank,
    Hugo_Symbol, Tumor_Sample_Barcode, HGVSp_Short, pos, ref, alt
  )

readr::write_csv(neo_real, "neoantigenos_reales_9mer.csv")
readr::write_csv(neo_top10_real, "neoantigenos_top10_reales_9mer.csv")

file.exists("neoantigenos_top10_reales_9mer.csv")


pred_mut <- readr::read_csv("pred_MUT_9mer.csv", show_col_types = FALSE) %>%
  dplyr::rename(
    mut_peptide = peptide,
    rank_mut = mhcflurry_affinity_percentile,
    aff_mut  = mhcflurry_affinity
  )

pred_wt <- readr::read_csv("pred_WT_9mer.csv", show_col_types = FALSE) %>%
  dplyr::rename(
    wt_peptide = peptide,
    rank_wt = mhcflurry_affinity_percentile,
    aff_wt  = mhcflurry_affinity
  )

# Chequeo rápido de columnas
names(pred_mut)
names(pred_wt)



neo_real <- peptides_wtmut %>%
  # MUT: une por alelo + mut_peptide (CLAVE)
  dplyr::inner_join(pred_mut, by = c("allele", "mut_peptide")) %>%
  # WT: une por alelo + wt_peptide
  dplyr::left_join(pred_wt,  by = c("allele", "wt_peptide")) %>%
  dplyr::mutate(
    delta_rank = rank_wt - rank_mut,
    delta_aff  = aff_wt - aff_mut
  ) %>%
  # Criterio MUT fuerte
  dplyr::filter(rank_mut <= 2) %>%
  # Criterio WT no fuerte (relajado)
  dplyr::filter(is.na(rank_wt) | rank_wt > 10) %>%
  dplyr::arrange(rank_mut, aff_mut, dplyr::desc(delta_rank)) %>%
  dplyr::distinct(allele, mut_peptide, .keep_all = TRUE)

dim(neo_real)

# ver 10 si ya hay
head(neo_real %>% dplyr::select(allele, mut_peptide, wt_peptide, rank_mut, rank_wt, delta_rank,
                                Hugo_Symbol, HGVSp_Short, pos, ref, alt), 10)




peptides_wtmut_a <- tidyr::crossing(
  peptides_wtmut,
  allele = alleles
)

dim(peptides_wtmut_a)
head(peptides_wtmut_a, 3)



neo_mut_all <- peptides_wtmut_a %>%
  dplyr::inner_join(pred_mut, by = c("allele", "mut_peptide"))

dim(neo_mut_all)
summary(neo_mut_all$rank_mut)
sum(neo_mut_all$rank_mut <= 2, na.rm = TRUE)




neo_mut_strong <- neo_mut_all %>%
  dplyr::filter(rank_mut <= 2) %>%
  dplyr::arrange(rank_mut, aff_mut)

dim(neo_mut_strong)
head(neo_mut_strong %>% dplyr::select(allele, mut_peptide, rank_mut, aff_mut, Hugo_Symbol, HGVSp_Short), 10)


neo_with_wt <- neo_mut_strong %>%
  dplyr::left_join(pred_wt, by = c("allele", "wt_peptide")) %>%
  dplyr::mutate(delta_rank = rank_wt - rank_mut)

dim(neo_with_wt)
summary(neo_with_wt$rank_wt)

neo_real2 <- neo_with_wt %>%
  dplyr::filter(is.na(rank_wt) | rank_wt > rank_mut) %>%  # WT es peor binder que MUT
  dplyr::arrange(rank_mut, aff_mut, dplyr::desc(delta_rank)) %>%
  dplyr::distinct(allele, mut_peptide, .keep_all = TRUE)

dim(neo_real2)




neo_top10_real <- neo_real2 %>% dplyr::slice_head(n = 10)

neo_top10_real %>%
  dplyr::select(
    allele, mut_peptide, wt_peptide,
    rank_mut, aff_mut, rank_wt, aff_wt, delta_rank,
    Hugo_Symbol, Tumor_Sample_Barcode, HGVSp_Short, pos, ref, alt
  )

readr::write_csv(neo_real2, "neoantigenos_reales_9mer.csv")
readr::write_csv(neo_top10_real, "neoantigenos_top10_reales_9mer.csv")
file.exists("neoantigenos_top10_reales_9mer.csv")



prev <- readr::read_csv("neoantigenos_top10_MSK_melanoma.csv", show_col_types = FALSE) %>%
  dplyr::mutate(peptide_prev = peptide) %>%
  dplyr::select(allele, peptide_prev, Hugo_Symbol, HGVSp_Short, Tumor_Sample_Barcode)

new <- readr::read_csv("neoantigenos_top10_reales_9mer.csv", show_col_types = FALSE) %>%
  dplyr::mutate(peptide_new = mut_peptide) %>%
  dplyr::select(allele, peptide_new, Hugo_Symbol, HGVSp_Short, Tumor_Sample_Barcode, rank_mut, rank_wt)

# Solapamiento exacto por alelo + secuencia
overlap <- dplyr::inner_join(prev, new, by = "allele") %>%
  dplyr::filter(peptide_prev == peptide_new)

nrow(overlap)
overlap

neo_real_strict <- neo_with_wt %>%
  dplyr::filter(rank_mut <= 2) %>%
  dplyr::filter(is.na(rank_wt) | rank_wt >= 10) %>%
  dplyr::mutate(delta_rank = rank_wt - rank_mut) %>%
  dplyr::arrange(rank_mut, aff_mut, dplyr::desc(delta_rank)) %>%
  dplyr::distinct(allele, mut_peptide, .keep_all = TRUE)

dim(neo_real_strict)
head(neo_real_strict %>% dplyr::select(allele, mut_peptide, wt_peptide, rank_mut, rank_wt, delta_rank, Hugo_Symbol, HGVSp_Short), 10)


library(dplyr)
library(readr)

# 1) leer predicciones (si no lo has hecho)
pred_all <- readr::read_csv("predicciones_completas.csv", show_col_types = FALSE)

# 2) unir predicciones con metadata de mutación (peptides_df)
#    NOTA: es MANY-TO-MANY porque un mismo peptide puede venir de varias mutaciones/muestras.
neo <- pred_all %>%
  inner_join(peptides_df, by = "peptide", relationship = "many-to-many") %>%
  arrange(mhcflurry_affinity_percentile, mhcflurry_affinity)

# 3) filtrar candidatos rank <= 2%
neo_top <- neo %>%
  filter(mhcflurry_affinity_percentile <= 2)

dim(neo_top)


neo_unique <- neo_top %>%
  arrange(mhcflurry_affinity_percentile, mhcflurry_affinity) %>%
  distinct(allele, peptide, .keep_all = TRUE)

neo_top10 <- neo_unique %>%
  slice_head(n = 10)

neo_top10 %>%
  select(
    allele, peptide,
    mhcflurry_affinity, mhcflurry_affinity_percentile,
    Hugo_Symbol, HGVSp_Short, Tumor_Sample_Barcode
  )

write_csv(neo_top10, "neoantigenos_top10_predichos.csv")
file.exists("neoantigenos_top10_predichos.csv")




if (!requireNamespace("gt", quietly = TRUE)) install.packages("gt")
if (!requireNamespace("gtsave", quietly = TRUE)) install.packages("webshot2")  # necesario para PNG
library(gt)

tabla_top10 <- neo_top10 %>%
  transmute(
    `Alelo` = allele,
    `Péptido` = peptide,
    `Afinidad (nM)` = round(mhcflurry_affinity, 3),
    `Percentil (%)` = round(mhcflurry_affinity_percentile, 3),
    `Gen` = Hugo_Symbol,
    `Cambio AA` = HGVSp_Short,
    `Muestra` = Tumor_Sample_Barcode
  ) %>%
  gt() %>%
  tab_header(
    title = "Top 10 Neoantígenos Predichos",
    subtitle = "Ordenados por menor afinidad y percentil ≤ 2%"
  ) %>%
  fmt_number(columns = c(`Afinidad (nM)`, `Percentil (%)`), decimals = 3) %>%
  tab_options(
    table.font.size = px(14),
    heading.title.font.size = px(18),
    heading.subtitle.font.size = px(13)
  )

tabla_top10

# Exportar a imagen (PNG)
gtsave(tabla_top10, "tabla_top10_neoantigenos_predichos.png")
file.exists("tabla_top10_neoantigenos_predichos.png")




# Recomendado: reinicia sesión (Session > Restart R) y luego corre esto.

library(dplyr)
library(readr)

# MUY IMPORTANTE para evitar conflictos de funciones
conflicted::conflict_prefer("select", "dplyr", quiet = TRUE)  # si tienes conflicted


pred_all <- readr::read_csv("predicciones_completas.csv", show_col_types = FALSE)

neo <- pred_all %>%
  dplyr::inner_join(peptides_df, by = "peptide", relationship = "many-to-many") %>%
  dplyr::arrange(mhcflurry_affinity_percentile, mhcflurry_affinity)

neo_top <- neo %>%
  dplyr::filter(mhcflurry_affinity_percentile <= 2)

neo_unique <- neo_top %>%
  dplyr::arrange(mhcflurry_affinity_percentile, mhcflurry_affinity) %>%
  dplyr::distinct(allele, peptide, .keep_all = TRUE)

neo_top10 <- neo_unique %>% dplyr::slice_head(n = 10)

neo_top10 %>%
  dplyr::select(
    allele, peptide,
    mhcflurry_affinity, mhcflurry_affinity_percentile,
    Hugo_Symbol, HGVSp_Short, Tumor_Sample_Barcode
  )

readr::write_csv(neo_top10, "neoantigenos_top10_predichos.csv")
file.exists("neoantigenos_top10_predichos.csv")


if (!requireNamespace("gt", quietly = TRUE)) install.packages("gt")
library(gt)

tabla_top10 <- neo_top10 %>%
  dplyr::transmute(
    `Alelo` = allele,
    `Péptido` = peptide,
    `Afinidad (nM)` = round(mhcflurry_affinity, 3),
    `Percentil (%)` = round(mhcflurry_affinity_percentile, 3),
    `Gen` = Hugo_Symbol,
    `Cambio AA` = HGVSp_Short,
    `Muestra` = Tumor_Sample_Barcode
  ) %>%
  gt::gt() %>%
  gt::tab_header(
    title = "Top 10 Neoantígenos Predichos",
    subtitle = "Ordenados por menor afinidad y percentil ≤ 2%"
  ) %>%
  gt::fmt_number(columns = c(`Afinidad (nM)`, `Percentil (%)`), decimals = 3) %>%
  gt::tab_options(
    table.font.size = gt::px(14),
    heading.title.font.size = gt::px(18),
    heading.subtitle.font.size = gt::px(13)
  )

tabla_top10

if (!requireNamespace("webshot2", quietly = TRUE)) install.packages("webshot2")

gt::gtsave(tabla_top10, "tabla_top10_neoantigenos_predichos.png")
file.exists("tabla_top10_neoantigenos_predichos.png")

file.exists("neoantigenos_top10_predichos.csv")
file.exists("tabla_top10_neoantigenos_predichos.png")
file.exists("tabla_top10_neoantigenos_predichos.html")





if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) {
  BiocManager::install("TCGAbiolinks")
}
library(TCGAbiolinks)

query <- GDCquery(
  project = "TCGA-SKCM",
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  workflow.type = "MuTect2 Variant Aggregation and Masking"
)

GDCdownload(query)
tcga_maf <- GDCprepare(query)

library(TCGAbiolinks)
library(dplyr)
library(TCGAbiolinks)
library(dplyr)
query <- GDCquery(
  project = "TCGA-SKCM",
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)
query




GDCdownload(query)

tcga_maf <- GDCprepare(query)


keep_classes <- c("Missense_Mutation","Frame_Shift_Ins","Frame_Shift_Del",
                  "Nonsense_Mutation","In_Frame_Del","In_Frame_Ins")

tcga_ns <- tcga_maf %>%
  dplyr::filter(Variant_Classification %in% keep_classes)

tcga_genes <- tcga_ns %>%
  dplyr::count(Hugo_Symbol, sort = TRUE)

head(tcga_genes, 10)
# genes típicamente "largos / passengers" que dominan el conteo
long_passengers <- c("TTN","MUC16","DNAH5","PCLO","LRP1B","ANK3","ADGRV1","CSMD1","DNAH7")

tcga_genes_nolong <- tcga_genes %>%
  dplyr::filter(!Hugo_Symbol %in% long_passengers)

head(tcga_genes_nolong, 20)
drivers <- c("TERT","BRAF","NRAS","NF1","TP53")

tcga_drivers <- tcga_ns %>%
  dplyr::filter(Hugo_Symbol %in% drivers) %>%
  dplyr::count(Hugo_Symbol, sort = TRUE)

tcga_drivers
msk_drivers <- mut_ns %>%
  dplyr::filter(Hugo_Symbol %in% drivers) %>%
  dplyr::count(Hugo_Symbol, sort = TRUE)

msk_drivers

comparacion_drivers <- dplyr::full_join(
  msk_drivers %>% dplyr::rename(n_MSK = n),
  tcga_drivers %>% dplyr::rename(n_TCGA = n),
  by = "Hugo_Symbol"
) %>%
  tidyr::replace_na(list(n_MSK = 0, n_TCGA = 0)) %>%
  dplyr::arrange(dplyr::desc(n_MSK + n_TCGA))

comparacion_drivers

readr::write_csv(comparacion_drivers, "tabla_drivers_MSK_vs_TCGA.csv")
file.exists("tabla_drivers_MSK_vs_TCGA.csv")



library(ggplot2)
library(tidyr)
library(dplyr)

plot_drivers <- comparacion_drivers %>%
  pivot_longer(cols = c(n_MSK, n_TCGA), names_to = "Cohorte", values_to = "Mutaciones") %>%
  mutate(Cohorte = recode(Cohorte, n_MSK = "MSK-IMPACT", n_TCGA = "TCGA-SKCM"))

p <- ggplot(plot_drivers, aes(x = Hugo_Symbol, y = Mutaciones, fill = Cohorte)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = Mutaciones), position = position_dodge(width = 0.9), vjust = -0.3, size = 3) +
  labs(title = "Genes driver recurrentes en melanoma: MSK-IMPACT vs TCGA-SKCM",
       x = "Gen", y = "Número de mutaciones") +
  theme_minimal()

ggsave("fig_drivers_MSK_vs_TCGA.png", p, width = 7, height = 4.5, dpi = 300)
file.exists("fig_drivers_MSK_vs_TCGA.png")



library(gt)
tabla_drivers <- comparacion_drivers %>%
  dplyr::rename(
    `Gen` = Hugo_Symbol,
    `MSK-IMPACT (n)` = n_MSK,
    `TCGA-SKCM (n)` = n_TCGA
  ) %>%
  gt() %>%
  tab_header(
    title = "Comparación de genes driver recurrentes en melanoma",
    subtitle = "MSK-IMPACT vs TCGA-SKCM"
  )
tabla_drivers

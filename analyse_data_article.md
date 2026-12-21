mon article ADM
================
Solange Gailhard
2026-10-07

\#executer le script ena files dans 1 nouveau fichier (elles sont dans
le fichier ‘data article’) \#aller dans ‘data article’ et faire ‘source
ena…’ et vérifier de bien être dans le bon working directory \#verifié
si bon nombre de fichier: ‘ls’ pour montrer les fichier. Pour les
compter faire ‘ls \| wc -l’

\#télécharger données brut et introduire métadonnées (tuto dada2) \#pour
nos données, récupérer métadonnées dans sra run selector (mettre numero
d’accession,) acceder à la table des métadonnées par échantillons
(télécharger en cliquant sur metadata sous download) a telecharge une
table excel et apres mettre la table dans le working directory. Le
mettre direct dans l’environment (pas dans data article mais dans dada2)
\#trouver 1 fonction de r pour importer un csv en table (dataframe) dans
R \#sur tuto DADA2: creer liste fnfs (R1) et fnrs (R2): faire attention
car pattern par les meme pour nos echantillons donc ne pas coller et
adapter pour nos echantillons c’est \_1.fastq.gz pour nous \#pour
samplename = meme numero d’échantillons, normalement le coller c’est bon
\#si bug sur vm: rénitialiser R (utiliser de saver workspace de
l’environment souvent en lui donna t 1 nom) \#errorF = objet, prend
beaucoup de temps a charger, va se trouver dans l’environment, ne pas le
perdre donc save environment de travailler donc pas besoin de les
regarder sur R plante

\#si vm plante, et perdu environment de travail. Pour recuperer, faire
‘charger un environment de travail’ pour pouvoir direct les recuperer
donc pas besoin de tout recharger (eg: package, variables, ect)
\#commentaires = ce qu’on fait et pourquoi on fait ca (rapport
d’analyse): mélange de texte + code + figure. Commentaire pas avec \#
car en dehors des chunks de code R \#mettre le chemin complet pour les
path, pas le tild \#echo = commande qui montre la valeur d’1 variable
\#la commande path doit finir par ‘data article’ pour aller chercher les
échantillions

``` r
library(dada2); packageVersion("dada2")
```

After downloading the SraRun Table.csv and mu raw data, I downladed
dada2 on Rstudio. The second step is to define the path variable, which
is the path to the extracted directory.

``` r
path <- "/home/rstudio/Dada2/Dada2/data article"
list.files(path)
metadata<-("SraRunTable.csv")
head(metadata)
```

Now, that the raw data is loaded, we can start the analyse. Firstly, we
need to rad the names of the fastq files. Then, we manipulate them so
they match the lists of the forward and reverse fastq files. The 3rd
line is to extract the sample names.

``` r
fnFs_article <- sort(list.files(path, pattern="_1.fastq.gz", full.names = TRUE))
fnRs_article <- sort(list.files(path, pattern="_2.fastq.gz", full.names = TRUE))
sample.names <- sapply(strsplit(basename(fnFs_article), "_"), `[`, 1)
```

This next line of code is to visualise the quality profile of the
forward and reverse reads using a quality plot.

``` r
plotQualityProfile(fnFs_article[1:2])
plotQualityProfile(fnRs_article[1:2])
```

This shows us that the forward and the reverse reads don’t have the same
quality. The forward reads maintain a very high quality throughout most
of the sequencing run, with the quality score remaining around 30 to 40
across almost 300 cycles. We only see a small decrease in quality at the
end of the reads. This means that we can expect a low sequencing error
rate. The reverse reads have a noticeable decline in quality toward the
end of the sequencing. The quality score remain relatively high during
the first 200-220 cycles (but lower than for the forward reads). Then,
we see a significant decrease in quality score after avour 230
cycles.This means that we can expect a higher probability to have a high
sequencing error rate.

Next, we have to filter and trim our data. We need to trunc our reads so
we can merge them later. In the paper, they use the V3-V4 region and use
“truncLen = c(270,210). However, when I run it, it can’t create a file
so I tried to increase the number of bp to increase the overlapping
between forward and reverse.

``` r
filtFs_article <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs_article <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs_article) <- sample.names
names(filtRs_article) <- sample.names
out <- filterAndTrim(fnFs_article, filtFs_article, fnRs_article, filtRs_article,
                    truncLen = c(270, 220), 
                    minLen = 50,            
                    maxN = 0, maxEE = c(2, 5), truncQ = 2,
                    rm.phix = TRUE, compress = TRUE, multithread = FALSE)
head(out)
```

Now, we need to learn the error rates of our data. To do this, we need
to use ‘learnErrors (filtFs, multithread=TRUE)’. It generates the error
model for forward and backward sequences using DADA2. It helps evaluate
sequencing error rates using the quality score.

``` r
errF_article <- learnErrors(filtFs_article, multithread = TRUE)
errR_article <- learnErrors(filtRs_article, multithread = TRUE)
```

Now, we need to visualise the estimated errors. To do this, we need to
use ‘plotErrors(errF, nominalQ=TRUE)’. It generates plots that compare
the observed error rates against the fitted model, using its theoretical
expected curve.

``` r
plotErrors(errF_article, nominalQ=TRUE)
plotErrors(errR_article, nominalQ=TRUE)
```

Now, we’re going to start doing sample inference

``` r
garder <- out[, "reads.out"] > 0
filtFs_article <- filtFs_article[garder]
filtRs_article <- filtRs_article[garder]
# 3. Exécuter dada() sur les brins Forward et Reverse
dadaFs_article <- dada(filtFs_article, err = errF_article, multithread = TRUE)
```

``` r
dadaRs_article <- dada(filtRs_article, err = errR_article, multithread = TRUE)
```

Now, we inspect the returned dada-class object:

``` r
dadaFs_article[[1]]
dadaRs_article[[1]]
```

``` r
mergers <- mergePairs(dadaFs_article, filtFs_article, dadaRs_article, filtRs_article, verbose=TRUE)
# Inspect the merger data.frame from the first sample
head(mergers[[1]])
```

Next, we need to construct an amplicon sequence variant table. It gives
us a high-resolution version of the OTU table.

``` r
seqtab_article <- makeSequenceTable(mergers)
dim(seqtab_article)
```

Once we have it, we can inspect the distribution of sequence lengths.

``` r
table(nchar(getSequences(seqtab_article)))
```

Noow, we need to remove chimeras.

``` r
seqtab.nochim_article <- removeBimeraDenovo(seqtab_article, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim_article)
```

``` r
sum(seqtab.nochim_article)/sum(seqtab_article)
```

Now, we are going to track reads through the pipeline

``` r
getN_article <- function(x) sum(getUniques(x))
track_article <- cbind(out, sapply(dadaFs_article, getN_article), sapply(dadaRs_article, getN_article), sapply(mergers, getN_article), rowSums(seqtab.nochim_article))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track_article) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track_article) <- sample.names
head(track_article)
```

Then, we will asign taxonomy

``` r
taxa_article <- assignTaxonomy(seqtab.nochim_article, "silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread=TRUE)

taxa2_article <- addSpecies(taxa_article, "silva_v138.2_assignSpecies.fa.gz")
head(taxa)

taxa.print <- taxa_article # Removing sequence rownames for display only
rownames(taxa.print) <- NULL
head(taxa.print)
```

``` r
library(DECIPHER); packageVersion("DECIPHER")
library(phyloseq); packageVersion("phyloseq")
library(Biostrings); packageVersion("Biostrings")
library(ggplot2); packageVersion("ggplot2")
theme_set(theme_bw())
```

``` r
# 2. Tableau de correspondance exact des 59 échantillons de l'article (Tables 1 & 2)
meta_article <- data.frame(
  Run = c(
    # Archées (22 échantillons)
    "ERR13294545", "ERR13294546", "ERR13294547", # ARA07C ST07
    "ERR13294542", "ERR13294543", "ERR13294544", # ARA07C ST05
    "ERR13294540", "ERR13294541",                # ARA07C ST04
    "ERR13294537", "ERR13294538", "ERR13294539", # ARA07C ST03
    "ERR13294534", "ERR13294535", "ERR13294536", # ARA07C ST02
    "ERR13294531", "ERR13294532", "ERR13294533", # ARA10C ST08
    "ERR13294529", "ERR13294530",                # ARA10C ST15
    "ERR13294526", "ERR13294527", "ERR13294528", # ARA10C ST14
    # Bactéries (37 échantillons)
    "ERR13294596", "ERR13294597", "ERR13294598", # ARA07C ST07
    "ERR13294593", "ERR13294594", "ERR13294595", # ARA07C ST05
    "ERR13294590", "ERR13294591", "ERR13294592", # ARA07C ST04
    "ERR13294565", "ERR13294566", "ERR13294589", # ARA07C ST03
    "ERR13294562", "ERR13294563", "ERR13294564", # ARA07C ST02
    "ERR13294586", "ERR13294587", "ERR13294588", # ARA10C ST08
    "ERR13294583", "ERR13294584", "ERR13294585", # ARA10C ST24
    "ERR13294567", "ERR13294568", "ERR13294569", # ARA10C ST10
    "ERR13294580", "ERR13294581", "ERR13294582", # ARA10C ST20
    "ERR13294570", "ERR13294571", "ERR13294572", # ARA10C ST12
    "ERR13294579",                               # ARA10C ST16
    "ERR13294576", "ERR13294577", "ERR13294578", # ARA10C ST15
    "ERR13294573", "ERR13294574", "ERR13294575"  # ARA10C ST14
  ),
  Domain = c(rep("Archaea", 22), rep("Bacteria", 37)),
  Cruise = c(
    rep("ARA07C", 14), rep("ARA10C", 8),
    rep("ARA07C", 15), rep("ARA10C", 22)
  ),
  Station = c(
    rep("ST07", 3), rep("ST05", 3), rep("ST04", 2), rep("ST03", 3), rep("ST02", 3),
    rep("ST08", 3), rep("ST15", 2), rep("ST14", 3),
    rep("ST07", 3), rep("ST05", 3), rep("ST04", 3), rep("ST03", 3), rep("ST02", 3),
    rep("ST08", 3), rep("ST24", 3), rep("ST10", 3), rep("ST20", 3), rep("ST12", 3),
    "ST16", rep("ST15", 3), rep("ST14", 3)
  ),
  Depth = factor(c(
    1,2,3, 1,2,3, 2,3, 1,2,3, 1,2,3, 1,2,3, 2,3, 1,2,3,
    1,2,3, 1,2,3, 1,2,3, 1,2,3, 1,2,3, 1,2,3, 1,2,3, 1,2,3, 1,2,3, 1,2,3, 2, 1,2,3, 1,2,3
  )),
  stringsAsFactors = FALSE
)

# Catégorie de profondeur d'eau (< 100 m vs >= 100 m, comme dans l'article)
stations_profondes <- c("ST04", "ST03", "ST02", "ST16", "ST15", "ST14")
meta_article$Water_depth <- ifelse(
  meta_article$Station %in% stations_profondes, ">= 100 m", "< 100 m"
)

# Fusionner avec votre SraRunTable.csv et aligner sur seqtab.nochim_article
samdf_article <- merge(meta_article, metadata, by = "Run", all.x = TRUE)
samples.out_article <- rownames(seqtab.nochim_article)
samdf_article <- samdf_article[match(samples.out_article, samdf_article$Run), ]
rownames(samdf_article) <- samples.out_article
```

Now, we construct the phyloseq object

``` r
ps_article <- phyloseq(otu_table(seqtab.nochim_article, taxa_are_rows=FALSE),
                       sample_data(samdf_article),
                       tax_table(taxa_article))
ps_article <- prune_samples(sample_names(ps_article) != "Mock", ps_article)

dna_article <- Biostrings::DNAStringSet(taxa_names(ps_article))
names(dna_article) <- taxa_names(ps_article)
ps_article <- merge_phyloseq(ps_article, dna_article)
taxa_names(ps_article) <- paste0("ASV", seq(ntaxa(ps_article)))
ps_article
```

``` r
# Séparer les bactéries (37 échantillons) des archées (22 échantillons)
ps_bact <- subset_samples(ps_article, Domain == "Bacteria")

# Afficher 1 seul graphique : indice de Shannon par Station, coloré par profondeur d'eau
plot_richness(ps_bact, x = "Station", measures = "Shannon", color = "Water_depth")
```

``` r
# Séparer les bactéries (37 échantillons) des archées (22 échantillons)
ps_bact <- subset_samples(ps_article, Domain == "Archaea")

# Afficher 1 seul graphique : indice de Shannon par Station, coloré par profondeur d'eau
plot_richness(ps_bact, x = "Station", measures = "Shannon", color = "Water_depth")
```

``` r
# 1. Extraire uniquement les bactéries (37 échantillons) et retirer les ASV vides
ps_bact <- subset_samples(ps_article, Domain == "Bacteria")
ps_bact <- prune_taxa(taxa_sums(ps_bact) > 0, ps_bact)

# 2. Transformer les comptages en proportions (abondances relatives)
ps_bact.prop <- transform_sample_counts(ps_bact, function(otu) otu/sum(otu))

# 3. Calculer l'ordination NMDS (distance de Bray-Curtis)
ord.nmds.bray_bact <- ordinate(ps_bact.prop, method = "NMDS", distance = "bray")

# 4. Afficher le graphique NMDS (comme la Fig. 2c de l'article)
plot_ordination(ps_bact.prop, ord.nmds.bray_bact, color = "Water_depth", title = "Bray NMDS - Bacteria")
```

``` r
ps_article <- readRDS("ps_article.rds")
```

``` r
# 1. Extraire uniquement les archées (22 échantillons)
ps_arch <- subset_samples(ps_article, Domain == "Archaea")
ps_arch <- prune_taxa(taxa_sums(ps_arch) > 0, ps_arch)

# 2. Transformer en proportions et calculer le NMDS
ps_arch.prop <- transform_sample_counts(ps_arch, function(otu) otu/sum(otu))
ord.nmds.bray_arch <- ordinate(ps_arch.prop, method = "NMDS", distance = "bray")

# 3. Afficher le graphique NMDS (comme la Fig. 2d de l'article)
plot_ordination(ps_arch.prop, ord.nmds.bray_arch, color = "Water_depth", title = "Bray NMDS - Archaea")
```

``` r
ps_arch <- subset_samples(ps_article, Domain == "Archaea")
ps_arch <- prune_taxa(taxa_sums(ps_arch) > 0, ps_arch)
tax_table(ps_arch)[is.na(tax_table(ps_arch))] <- "Unclassified"

ps_phy_arch <- tax_glom(ps_arch, taxrank = "Phylum")
ps_phy_arch <- transform_sample_counts(ps_phy_arch, function(x) x / sum(x))
top10_arch <- head(names(sort(taxa_sums(ps_phy_arch), decreasing = TRUE)), 10)
ps.arch10 <- prune_taxa(top10_arch, ps_phy_arch)

plot_bar(ps.arch10, x = "Station", fill = "Phylum") +
  facet_wrap(~Water_depth, scales = "free_x")
```

``` r
ps_arch <- subset_samples(ps_article, Domain == "Archaea")
ps_arch <- subset_taxa(ps_arch, Kingdom == "Archaea" & !is.na(Phylum) & Phylum != "Unclassified")
ps_arch <- prune_taxa(taxa_sums(ps_arch) > 0, ps_arch)

ps_phy_arch <- tax_glom(ps_arch, taxrank = "Phylum")
ps_phy_arch <- transform_sample_counts(ps_phy_arch, function(x) x / sum(x))
top10_arch <- head(names(sort(taxa_sums(ps_phy_arch), decreasing = TRUE)), 10)
ps.arch10 <- prune_taxa(top10_arch, ps_phy_arch)

plot_bar(ps.arch10, x = "Station", fill = "Phylum") +
  facet_wrap(~Water_depth, scales = "free_x")
```

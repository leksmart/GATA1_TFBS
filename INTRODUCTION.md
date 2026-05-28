# Project Description — GATA1 Binding Genetics

## Introduction

GATA1 is a master transcription factor of the erythroid lineage: it binds specific
DNA motifs in regulatory regions and controls the program that produces red blood
cells. Genetic variants that fall within GATA1 binding sites can strengthen, weaken,
or abolish that binding, and may in turn shift erythroid traits such as red blood
cell count (RBC), mean corpuscular volume (MCV), haemoglobin (Hb), and fetal
haemoglobin percentage (HbF%). HbF in particular is of clinical interest because it
modifies the severity of sickle cell disease.

The central question of this project is:

> **Does an individual's genetically determined GATA1 binding influence their
> erythroid phenotype?**

Answering this requires (1) a principled way to predict, for any human genetic
variant, how it changes GATA1 binding, and (2) a way to aggregate those predictions
into a per-person score that can be tested for association with blood traits. This
repository delivers the first of those two components.

## Rationale and strategy

Experimental assays (ChIP-seq) tell us *where* GATA1 binds across the genome in
relevant cell types (e.g. CD34+ haematopoietic cells), but not which individual base
pairs are functionally critical, nor what happens when a base changes. Binding-motif
models such as those in the **JASPAR** database provide exactly that: a
position-weight model that scores any short sequence for how well it matches the
GATA1 binding preference. By scoring the reference and the variant-carrying versions
of a sequence and taking the difference, we obtain a quantitative, directional
prediction of each variant's effect on binding.

The overall project strategy is:

1. Take experimentally defined GATA1 binding regions.
2. Find human genetic variants (SNPs) located inside those regions.
3. Use motif prediction (JASPAR) to score reference vs. alternate alleles and
   identify variants that change the binding score.
4. Record the **magnitude and direction** of each effect (ALT − REF score).
5. Combine these into a weighted, genome-wide GATA1-binding summary score per
   individual.
6. Test that summary score for association with erythroid traits by regression.

## Scope of this repository

This codebase implements **steps 1–4** — the prototype bioinformatics pipeline that
converts binding regions and variants into a ranked list of *effective variants*
(those that change the predicted GATA1 binding score) together with the size of
their effects.

Steps 5–6 — retrieving individual genotypes for the effective variants, building the
per-subject weighted summary score, and running the regression against phenotypes
(initially RBC, then MCV/MCH/Hb/PCV, then HbF%/reticulocytes/RDW/MCHC) in cohorts
such as the Nigerian/KCL sickle cell datasets, twin cohorts, and UK Biobank — are
the downstream genetic-analysis stage and are not part of this repository.

## Inputs and outputs at a glance

**Inputs:** a GATA1 ChIP-seq peak file (BED, e.g. an ENCODE CD34+ track), a SNP
source (dbSNP155 or a provided Excel list), the hg38 reference genome, and JASPAR
GATA1 motifs.

**Output:** a table of variants predicted to alter GATA1 binding, each annotated
with its reference and alternate motif scores and the resulting delta, plus a
distribution plot of those effects. This table is the hand-off point to the genetic
association analysis.

## Future directions

Planned extensions (in view of publication) include adding further erythroid
transcription factors and biological datasets, fully automating the path from BED
intervals to SNP list, retrieving richer variant annotation, running JASPAR scanning
on flexible/arbitrary sites, improving binding-site prediction with machine learning,
and packaging the pipeline for distribution and hosting.

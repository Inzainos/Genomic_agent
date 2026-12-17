---
title: "A broad signal, not a diagnosis: counting deviating gene pairs separates many tumours but does not demonstrate the regulatory mechanism"
subtitle: "Evaluation of a genomic application of Shadow Node Theory in {{TOTAL}} human tissue samples"
author: "Elán Zainos Corona · Fractal Core Research, Tlaxcala, Mexico · ORCID 0009-0009-9125-253X"
date: "Draft for author review, 15 December 2026"
lang: en
---

## Abstract

**Background.** Several methods read disease in the relationship between genes and attribute the result to the network that links them. That attribution should be tested against the same network wrongly connected. Here we do so with a genomic application of Shadow Node Theory (SNT), which proposes that disease appears when a regulator gene (hub) loses control of its target genes (satellites). The score is simple: how many hub–satellite pairs, out of 50, have an expression ratio outside the normal range.

**Methods.** We analysed {{TOTAL}} public tissue samples from five sources, covering 12 TCGA cancers, 9 external cancer groups, prostate and pancreas studies, and 18 non-cancer disease groups. Each sample was compared with controls from its own study, with cross-validation. We tested a curated list (SNT) and one selected with TCGA data, each against 1,000 shuffled networks. We then added three tests of the mechanism: splitting tumours by TP53 mutation status, measuring the hub through the set of its satellites, and training the reference on several laboratories at once. The main criteria were written before each result was computed.

**Results.** The SNT list separated tumour from non-tumour tissue in TCGA (mean AUC {{tcga_snt}}) and outside TCGA ({{cptac_snt}}). It was weak in prostate ({{prost_snt}}) and pancreas ({{panc_snt}}), and partial in bowel disease ({{ibd_snt}}) and in nine other groups ({{dis_snt}}; {{piel}} in skin and {{resto_snt}} in the rest). With a cut-off that leaves at most 5% of controls above it, it detected on average {{det_tcga}} of tumours in TCGA and {{det_cptac}} outside, but only {{det_ibd}} of cases in bowel, {{det_prost}} in prostate and {{det_panc}} in pancreas. Shuffling the connections gave almost the same result in four of five sources; the exception, bowel (p = {{ibd_p}}), was not replicated in nine new groups (p = {{dis_p}}). The data-selected list outperformed the curated one in every source, by {{ganancia_min}} to {{ganancia_max}} of AUC. A reference from other laboratories did not work. Three further tests did not rescue the mechanism either: splitting tumours by TP53 mutation status (D = {{mut_d}} against {{mut_azar}} by chance; p = {{mut_p}}), measuring the hub through the set of its satellites ({{act_intestino_dentro}} to {{act_intestino}} on moving to another laboratory), and training on several laboratories at once, which improved transfer to {{lab_nuevos}} without meeting the criterion.

**Conclusions.** Counting deviating pairs gives a broad signal of tissue disturbance: strong in many cancers and partial in other diseases. It does not demonstrate loss of regulatory control, neither when tumours are split by mutation nor when the hub is read through its satellites; it requires controls from the same laboratory, and it is not yet usable as a diagnostic. Good detection is not enough to prove the mechanism that inspired the method.

**Keywords:** gene expression; regulatory networks; cancer; inflammatory bowel disease; negative controls; reproducibility.

## Introduction

Many methods look for disease in the relationship between genes rather than in each gene separately. Comparing two genes within the same sample has a practical advantage: part of the technical variation cancels out. Pair-based classifiers [1] and rank analyses within a network [2] use this idea.

Shadow Node Theory (SNT) is a general model, proposed by the author of this article, of how a node with greater accumulated advantage subordinates another [3]. It was formulated for countries, platforms and other systems, not for genes. Here we evaluate a genomic application of that idea, which adds a biological hypothesis: each hub keeps its satellites at a stable proportion, and disease shows when that proportion breaks. We do not test the general theory or its mathematical law. The genomic hypothesis has two parts that should be kept apart:

1. **Detection:** deviating pairs distinguish diseased tissue from control tissue.
2. **Mechanism:** they do so *because* hub and satellite are connected.

The first can hold without the second. Venet and colleagues showed that most randomly chosen gene signatures are also associated with breast cancer outcome [4]. A tumour alters thousands of genes, so almost any list may look informative. The relevant test is therefore not only whether the score separates, but whether it separates better than the same genes wrongly connected.

Here we evaluate both parts in five data sources, with criteria written in advance. We contribute three things:

- **A map of scope:** where the score separates and where it does not, in cancer and in other diseases, with mean, minimum and maximum.
- **A test of the mechanism:** the same network with shuffled connections, and replication in other diseases of the only result that favoured it.
- **A test of use:** what happens with a strict cut-off and with a reference from another laboratory.

The result fits in one sentence: it is a broad signal of tissue disturbance, not a diagnosis nor proof that the hub lost control.

## Methods

### Data

We used only public data without personal identifiers (Table 1). From TCGA [5], through the Genomic Data Commons (GDC) [6], we took the 12 projects with more than 30 non-tumour tissue samples: {{controles_tcga}} of those samples, 1,200 tumours to select pairs and another 1,200, from different patients, to test them. External validation in cancer used CPTAC-3 [7] and REBC-THYR [8]. From GEO [9] we took three prostate studies [10, 11; GSE201284], seven of inflammatory bowel disease [12–16; GSE165512], five of skin, lung, heart and joint [17–21] and three of pancreas [22–24].

{{TABLA1}}

Each person contributed a single sample per group. We excluded studies that repeated patients from one already included and, for the new diseases, those with fewer than 20 controls. For this reason GSE16515, with 16, is reported separately. Two samples without reads were discarded.

Counts were converted to transcripts per million (TPM). Where needed, the length of each gene was the union of its exons in GENCODE v25 [25]. For microarrays we used the probe with the highest mean intensity per gene, chosen without looking at the label. A gene absent from a matrix was treated as missing data, never as zero, and its pair was not counted.

### Score

For each pair we computed L = log~2~[(satellite + 0.01) / (hub + 0.01)] and standardised it with the mean and standard deviation of the controls. A pair is deviating if |Z| > 2.5. The score is the number of deviating pairs, from 0 to 50. The formula, the threshold and the constant were fixed before the protocols and were not changed. The logarithmic formula, however, was adopted after exploring TCGA breast samples, where it reduced false positives compared with the untransformed ratio; for this reason breast does not count as confirmation. In that tissue, using 0.1 or 1 instead of 0.01 barely changed the AUC (0.990 to 0.992).

Controls were split into five groups, and each was scored with a reference that did not include it. The AUC is the mean of the five. In prostate, where tumour and non-tumour tissue come from the same person, both were kept in the same group. In pancreas, where some patients also have both samples, the groups did not respect that pairing.

### Pair lists

The **SNT** list has 50 pairs curated before this study. The **selected** list comes from TRRUST v2 [26], a database of regulator–target connections drawn from the literature, with {{pares_trrust}} usable pairs. We took the 50 pairs with the largest difference between tumours and controls in TCGA, with at most four satellites per hub. When testing it within TCGA, pairs were always selected without seeing the tissue under evaluation or its closest relative. For the other sources a single list was frozen. Both are in Table S1.

### Disease signatures

The original panel includes three-pair signatures for several cancers. A signature is positive if at least one of its pairs deviates in the expected direction. Before writing the protocols we tested them in 280 TCGA tumours: 100 breast and 30 of each of six other cancers. All were compared with 40 non-tumour breast samples, because that was the only reference at the time. Separately, in the first 1,200 tumours of the 12 cancers, we tested whether the Z values of the 50 pairs allow the type to be recognised, with the nearest centroid and cross-validation. Both analyses are exploratory. The samples of the first are not added to the total in Table 1.

### Does the connection matter?

For the SNT list we shuffled the satellites among the hubs 1,000 times: the same genes, with the connections changed. For the selected list we shuffled the whole of TRRUST and repeated the entire selection in each of the 1,000 networks. The one-sided p value is the proportion of networks with a mean AUC equal to or higher than the real one, counting the real network itself. In TCGA we added two other comparisons fixed in advance: networks of the same shape with random genes of similar expression, and the TRRUST hubs with random targets.

### Reference from other laboratories

We tested whether a bank of control tissue from several laboratories can replace local controls. In each tissue we left one laboratory out and built the reference from one, two or more of the rest, with equal weight for each. The variance added the within-laboratory and between-laboratory components. The cut-off left at most 5% of the bank's controls above it. We evaluated one version without adjustment and another in which 10 local controls correct the mean. In bowel we repeated this with the counts that NCBI reprocessed with a single method.

### Three further tests of the mechanism

In the light of the results above we added three analyses. Each has its protocol written before computing, but with everything else already known.

**TP53 mutation.** If disease appears because the hub loses control, a broken hub should release its satellites more than an intact one. We took the {{mut_pares}} TP53 pairs of the SNT list and {{mut_tumores}} tumours with open mutation status in the GDC, and in each cancer measured the Spearman correlation between hub and satellite separately in tumours with and without mutation. D is the mean fall of that correlation with mutation, compared with 1,000 lists of {{mut_pares}} random genes. Cancers with at least 15 tumours in each group were included: {{mut_canceres}} from TCGA for discovery and {{mut_canceres_conf}} from CPTAC-3 for confirmation.

**Hub activity measured through its satellites.** The mRNA of a transcription factor says little about how much active protein there is. VIPER [27] addresses this by reading the regulator through the set of its targets. We built a simple version: each gene is turned into ranks within a patient, and the hub's activity is the signed sum of its satellites divided by the square root of their number. From TRRUST we took the {{act_hubs}} hubs with 25 or more measurable satellites, the minimum VIPER suggests, and classified with a linear discriminant. The two questions fixed in advance differ from those in the rest of the article: they do not separate case from control but **two diseases of the same tissue**, in lung (adenocarcinoma or squamous) and in rectum or colon (Crohn's or ulcerative colitis). Learning takes place in one laboratory and testing in others. As a prior control, TP53 activity had to detect its own mutation with a mean AUC of 0.65 or more and better than TP53 mRNA; if it did not, any negative result would stand as inconclusive.

**Training on several laboratories.** To attack the change of laboratory we tested four ways of building the reference, leaving out one of the four known studies: a single laboratory, several at once with equal weight, several with centring by study, and the same with a diagonal covariance. The winner was applied once to two bowel studies never touched before, GSE83687 [28] and GSE166925 [29], downloaded after the protocol was fixed. To state that it works, an AUC of 0.70 with the interval above 0.50 was required.

### Statistics and order of the work

The 95% intervals come from 2,000 patient resamples. We corrected for multiple comparisons with the Holm method, separately within each study; there is no correction for the whole article. The protocol of each study, with its questions and reading criteria, was saved in the repository before its scores were computed, and changes were recorded as deviations. This is not an external registration: the protocols were written one after another, knowing the results of the previous studies, the first six on the same day and the three tests of the mechanism over the two days that followed. Breast cancer had been seen before the first one, so it does not count as confirmation. Analyses added after seeing a result are marked as *post hoc*.

## Results

### The score separates tumour from non-tumour tissue in most cancers

In the 1,200 TCGA test tumours, the mean AUC was {{tcga_snt}} with the SNT list and {{tcga_new}} with the selected list (Figure 1, Table 2). Outside TCGA, the score separated in all 9 cancers, with means of {{cptac_snt}} and {{cptac_new}}. In 11 TCGA cancers, the SNT list also outperformed a single proliferation gene (PLK1, TOP2A or MKI67), by {{un_gen_min}} to {{un_gen_max}}.

![**Figure 1.** Separation between cases and controls in each group. The dotted line is chance (0.5). In TCGA, the selected pairs never saw the tissue under evaluation. CPTAC includes REBC-THYR (thyroid).](figura1_en.png)

{{TABLA2}}

The reference must come from the same tissue: with breast controls, between {{mama_min}}% and {{mama_max}}% of the non-tumour tissue from other organs had at least one deviating pair.

### Prostate and pancreas are weak points

In {{pacientes_prostata}} prostate patients, the SNT list gave a mean AUC of {{prost_snt}} (95% CI {{prost_ic}}). In GSE183019 the interval included chance ({{gse183019_ic}}), and without its degraded samples the AUC fell to {{sin_degradadas}}. The data did contain signal: a single well-known gene, AMACR [30], gave {{amacr_min}} to {{amacr_max}} in those same studies (*post hoc*). In pancreas, the SNT list gave {{panc_snt}} ({{panc_ic}}) in two microarray studies, and in one of them, GSE15471, the interval included chance ({{gse15471_ic}}). In CPTAC, with RNA-seq, it gave {{cptac_pancreas}}.

### Outside cancer the signal is partial

In inflammatory bowel disease, the mean AUC was {{ibd_snt}} ({{ibd_ic}}), and {{ibd_sig}} of 9 groups exceeded chance. Non-inflamed tissue from the same diagnoses gave only {{quieto_recto}} in rectum and {{quieto_ileon}} in ileum, which suggests that the score mostly captures inflammation. A single inflammatory gene, S100A8 [31], averaged {{s100a8}} and outperformed the SNT list in {{s100a8_gana}} of 9 groups.

In skin, lung, heart and joint, the mean AUC was {{dis_snt}} ({{dis_ic}}), and {{dis_sig}} of 9 groups exceeded chance. The mean is misleading: psoriasis and atopic dermatitis averaged {{piel}} and the other six groups, {{resto_snt}} (*post hoc*). A single known gene for each disease, fixed in advance, outperformed the SNT list in {{gen_gana}} of the 9. With the SNT list, neither bowel nor these diseases reached the 0.80 we had set for stating that the score detects the disease. The selected list reached {{dis_new}} in the latter, also thanks to skin: the other six groups averaged {{resto_new}}.

### A strict cut-off detects less

The AUC summarises all possible cut-offs. With one that leaves at most 5% of controls above it, detection falls sharply outside the clearest cancers (Table 3). A few controls with many deviating pairs are enough to raise the cut-off: in TCGA thyroid, with an AUC of {{thca_auc}}, it was set at {{thca_corte}} pairs and only {{thca_detectados}}% of tumours were detected. Because the cut-off was set on the same controls, these figures are optimistic. Table S2 gives the detail by group.

{{TABLA3}}

### The disease signatures do not identify the cancer

The disease signatures were confused with one another (Table S3). The lung signature was positive in {{firma_pulmon}}% of lung tumours, but also in {{firma_pulmon_otros}}% of the other cancers. Across the six signatures, positives in other cancers ranged from {{firma_otros_min}}% to {{firma_otros_max}}%. In addition, {{firma_sanos}}% of 73 non-tumour breast samples, not used in the reference, were positive for at least one. Part of the confusion may come from using the breast reference in other organs.

The 50 pairs as a whole do hold information about the type: they were right in {{tipo_acierto}}% of cases among 12 cancers, when chance gives {{tipo_azar}}%. But each tumour was compared with controls from its own organ, which may give the tissue away. We do not take this as proof that it distinguishes cancers.

### The hub–satellite connection does not explain detection

With the SNT list, the real connections did not outperform the shuffled ones in TCGA, CPTAC, prostate or the new diseases (Figure 2, Table 4). In bowel they did: {{ibd_snt}} against {{ibd_nula}} (p = {{ibd_p}}; Holm p = {{ibd_holm}}). The advantage did not depend on a single study, but it fell from {{vhl_antes}} to {{vhl_despues}} when the VHL→HIF1A pair was removed (p = {{vhl_p}}, *post hoc*).

Because that result had appeared only once, we tested it in the nine new groups, with the criterion written before computing. It was not replicated: {{dis_snt}} against {{dis_nula}} (p = {{dis_p}}), nor without that pair ({{d5_real}} against {{d5_nula}}; p = {{d5_p}}). With the selected list, the connection showed only a small advantage in CPTAC ({{cptac_ventaja}} of AUC; p = {{cptac_p}}; Holm p = {{cptac_holm}}), which was no longer distinguishable from chance when pancreas was removed (p = {{cptac_sin_pancreas_p}}, *post hoc*).

The other comparisons in TCGA point the same way. In the first 1,200 tumours, not counting breast, the mean AUC with random genes of similar expression was {{azar_media}}, against {{azar_real}} for the SNT list (p = {{azar_p}}). Replacing the TRRUST targets with random genes and repeating the selection gave {{blancos_media}}, against {{tcga_new}} (p = {{blancos_p}}).

![**Figure 2.** Advantage of the real connections over the shuffled ones. The dot is the real AUC minus the mean of 1,000 shuffled networks. The grey bar reaches the 95th percentile of the shuffled networks: only a dot beyond the bar exceeds chance (p < 0.05, uncorrected).](figura2_en.png)

{{TABLA4}}

A secondary analysis of correlation did not support the mechanism either. The hypothesis predicts that hubs and satellites decouple more in tumours than shuffled pairs do. The opposite occurred: the SNT correlation fell by {{perdida_tcga}} against {{perdida_tcga_nula}} in TCGA, {{perdida_cptac}} against {{perdida_cptac_nula}} in CPTAC and {{perdida_prost}} against {{perdida_prost_nula}} in prostate. It was not measured in bowel or in the other diseases.

### Neither splitting by mutation nor measuring the hub through its satellites rescues the mechanism

If the mechanism were real, a broken hub should release its satellites. It did not. With TP53 mutation status, the mean fall of the correlation was D = {{mut_d}}, within the range given by lists of random genes (mean {{mut_azar}}; p = {{mut_p}}) in the discovery group, and D = {{mut_d_conf}} against {{mut_azar_conf}} (p = {{mut_p_conf}}) in the confirmation group. No individual pair met the criterion in both groups; the closest, TP53→MDM2, passed in discovery (q = {{mut_mdm2_q}}) and fell short in confirmation (p = {{mut_mdm2_p}}), which has few cases. What did change with mutation was the amount of satellite: {{mut_m3}} of the {{mut_pares}} fell in both groups. In other words, mutation alters the satellites without the pair decoupling more than any other pair.

Measuring the hub through the set of its satellites, in the manner of VIPER [27], did not rescue it either, and here the result is weaker still because the prior control failed: TP53 activity detected its own mutation with a mean AUC of {{act_k1}}, just below the required 0.65, though above TP53 mRNA ({{act_k1_rna}}). By the rule fixed in advance, everything negative that follows stands as inconclusive. In lung, the activity of the {{act_hubs}} hubs separated adenocarcinoma from squamous carcinoma in another laboratory with an AUC of {{act_pulmon}} (95% CI {{act_pulmon_ic}}), but the shuffled networks reached {{act_pulmon_revuelta}} (p = {{act_pulmon_p}}) and a single gene, KRT5, {{act_pulmon_gen}}: those two cancers are so different that the test does not separate methods. In rectum and colon, separating Crohn's disease from ulcerative colitis fell from {{act_intestino_dentro}} in the study where it learns to {{act_intestino}} in three others (95% CI {{act_intestino_ic}}), below the shuffled networks ({{act_intestino_revuelta}}) and below a single inflammatory gene, S100A8 ({{act_intestino_gen}}).

That fall belongs to the laboratory, not to the question. With cross-validation within a single study, the same measure does separate two diseases of the same tissue in the {{act_dentro_grupos}} pairs tested, with AUCs of {{act_dentro}}: clear-cell against papillary kidney cancer at the top and dilated against hypertrophic cardiomyopathy at the bottom. On moving to another laboratory it is lost.

### Selecting pairs with data helps, though not because of the connection

The selected list outperformed the SNT list in every source: +{{ganancia_tcga}} in TCGA, +{{ganancia_cptac}} in CPTAC, +{{ganancia_prost}} in prostate, +{{ganancia_ibd}} in bowel, +{{ganancia_dis}} in the new diseases and +{{ganancia_panc}} in pancreas (p ≤ {{ganancia_holm}} with correction; in pancreas, p = {{ganancia_panc_p}} uncorrected, because that comparison was not fixed in advance). Since shuffled networks achieve almost the same after their own selection, the improvement seems to come from which genes are measured and not from how they are connected.

### A reference from other laboratories is not enough

With the TCGA reference and cut-off applied to CPTAC without adjustment, the SNT list flagged {{traslado_min}}% to {{traslado_max}}% of non-tumour tissue in the seven comparable cancers; in prostate, at least {{traslado_prost}}%. A bank of several laboratories did not solve this either (Figure 3). In rectum and colon, going from one to four reference laboratories reduced the controls flagged in error from {{banco_sanos_1}}% to {{banco_sanos_4}}%, but the cases detected also fell, from {{banco_enf_1}}% to {{banco_enf_4}}%. The bank became more tolerant, not more accurate. Correcting the mean with 10 local controls left errors at {{local_sanos}}% and detection at {{local_enf}}%, below the {{propia_enf}}% achieved with a laboratory's own controls.

![**Figure 3.** Bank of controls in rectum and colon, SNT list. If the bank worked, the line for cases would stay well above the line for controls as laboratories are added.](figura3_en.png)

Data reprocessed by NCBI with a single method did not help. In the same samples and without adjustment, controls flagged rose from {{authors_rectum_colon_sanos}}% to {{ncbi_rectum_colon_sanos}}% in rectum and colon, and detection from {{authors_rectum_colon_enf}}% to {{ncbi_rectum_colon_enf}}%; in ileum the controls flagged fell from {{authors_ileum_sanos}}% to {{ncbi_ileum_sanos}}%, but detection dropped from {{authors_ileum_enf}}% to {{ncbi_ileum_enf}}%. This suggests that the difference between laboratories arises before the computation: in sample collection, in the patients or in sequencing.

What does help is learning in several laboratories at once instead of correcting afterwards. Leaving one study out, separating Crohn's disease from colitis rose from {{lab_m0}} with a single laboratory to {{lab_m1}} with several; centring by study on top of that added less than 0.01 and was not chosen. In the two studies never touched before, that form gave {{lab_nuevos}} (95% CI {{lab_nuevos_ic}}) and for the first time outperformed the inflammatory gene on its own ({{lab_gen}}), which until then always won. It does not reach the 0.70 the criterion required and the interval touches chance, with {{lab_personas}} people in total, so we read it as a partial improvement. With the labels shuffled at training the result falls to {{lab_revueltas}}, and the similarity between each laboratory's controls ({{lab_rho}}) confirms that they resemble one another without being alike.

## Discussion

The score works as a broad signal that a tissue is disturbed, with clear limits (Table 5). It separates many tumours from non-tumour tissue, inside and outside TCGA. In other diseases the signal is partial, and in prostate and pancreas it is weak.

{{TABLA5}}

What does not hold is the explanation. The same genes with shuffled connections separate equally well in almost every test. The simplest reading is that the score measures a broad disturbance of expression, in line with what has been described for random signatures [4]. That could also explain why it performs worse in prostate, in pancreas and in several non-cancer diseases, although here we did not measure how much each tissue changes. It also helps to understand why the disease signatures are confused: if the change is broad, many pairs deviate in many cancers.

The bowel result shows why replication is worthwhile. In isolation, with p = {{ibd_p}} and correction for multiple comparisons, it seemed to support the hypothesis. The next test, with the criterion already written, did not confirm it.

The three added tests close the most obvious ways out from the inside. Splitting tumours by TP53 mutation status did not make the decoupling appear, although mutation does lower the satellites. Reading the hub through the set of its satellites, which is how VIPER [27] handles the fact that a regulator's mRNA says little about its protein, did not make it appear either, with the caveat that its prior control failed narrowly and the negative stays open. And learning in several laboratories at once improved transfer without meeting the criterion.

This does not rule out every form of the hypothesis, nor does it say anything about SNT outside genes. We measured RNA in whole tissue, which mixes cell types and does not measure the activity of the regulatory protein. Regulation also depends on the tissue, and TRRUST does not distinguish it; our version of the activity uses that same network for every tissue, which is exactly what VIPER avoids. Protein data, single-cell data or hub perturbation would be a more direct test. What can be said is that detection alone is not evidence of the mechanism.

In practice, the score requires controls from the same tissue and the same laboratory, which agrees with what is known about batch effects [32]. Moreover, in prostate, in bowel and in most of the other diseases, a single known gene worked better. The comparison is not even, because those genes are specific to each disease and the pairs are meant to be general, but it indicates how much signal was left uncaptured.

The useful next step is not to tune the list until it performs better, but to test it under conditions of use: new samples from a single laboratory, with the cut-off fixed beforehand and separate controls. Similar diseases should also be compared with one another, not only with control tissue; when we did so here, the limit turned out to be the change of laboratory rather than the question. For that, what pointed in the right direction was adding laboratories to the training set, not stacking normalisation corrections on top.

### Limitations

- Non-tumour tissue is usually adjacent to the tumour and is not equivalent to tissue from a healthy person [33]. In non-cancer diseases, controls sometimes come from donors or from different surgeries.
- We did not adjust for tumour purity, cell composition, age or batch. Detecting an inflamed biopsy may reflect which cells it contains.
- The protocols were not registered outside the repository, and each was written knowing the previous ones.
- The author of this article is the person who proposed SNT. No independent team repeated the analyses.
- The 5% cut-off was set on the same controls that are evaluated, and the intervals do not include the uncertainty of the reference.
- Some groups share controls or people, and in pancreas the pairing of samples was not respected, so some intervals may be too narrow.
- Several studies do not measure all the pairs: in fibrosis and pneumonitis, {{medidos_pulmon}} of 50 in both lists; in the largest pancreas study, {{medidos_panc_snt}} of the SNT pairs and {{medidos_panc_new}} of the selected ones; in GSE101794, {{medidos_ileon}} of the selected ones.
- The disease signatures were tested with few tumours per cancer and with a breast reference for all. This should be repeated with a reference for each organ.
- CPTAC and REBC share the GDC processing with TCGA.
- In the hub-activity test the prior control narrowly failed, so “the idea does not work” cannot be told apart from “this way of measuring it does not work”. In addition, mutation status is assigned per patient rather than per tumour piece, and only cancers with at least 15 tumours per group were included, which leaves out kidney and thyroid.
- The cross-laboratory test was closed with {{lab_personas}} people in two studies, so its interval is wide; GSE83687 publishes no patient identifier and the approximation by diagnosis, sex and age may leave two biopsies from the same person.
- This is a retrospective study. It does not measure early detection or clinical utility.

## Conclusions

Counting deviating gene pairs gives a broad signal of tissue disturbance: strong in many cancers, partial in other diseases and weak in prostate and pancreas. We found no consistent evidence that the hub–satellite connection explains it — not with shuffled networks, not by splitting tumours by mutation, and not by reading the hub through its satellites — and the signatures tested did not identify the disease. It is not yet a diagnostic.

The lesson goes beyond this score. A network-based method can detect well for reasons unrelated to its network. Before detection is attributed to a mechanism, the method should be compared with its own shuffled networks and replicated in another disease.

## Declarations

**Data and code.** All data are public: GDC (TCGA, CPTAC-3, REBC-THYR) and GEO, with the accessions in Table 1. The code, the protocols with their history and the results by study will be published in the project repository, https://github.com/Inzainos/Genomic_agent, when the article is submitted.

**Ethics.** Only public, de-identified, open-access data were used. There was no contact with patients.

**Use of artificial intelligence.** The analysis code, the search for studies and the draft of this text were produced with the help of an artificial intelligence assistant (Claude, by Anthropic). The author is responsible for the content.

**Competing interests.** The author proposed the theory whose application is evaluated here. The author declares no other competing interests.

**Funding.** This work received no external funding. It was carried out with the author's own resources.

## References

1. Geman D, d'Avignon C, Naiman DQ, et al. Classifying gene expression profiles from pairwise mRNA comparisons. *Stat Appl Genet Mol Biol*. 2004;3:Article19. doi:10.2202/1544-6115.1071
2. Eddy JA, Hood L, Price ND, et al. Identifying tightly regulated and variably expressed networks by Differential Rank Conservation (DIRAC). *PLoS Comput Biol*. 2010;6(5):e1000792. doi:10.1371/journal.pcbi.1000792
3. Zainos Corona E. Shadow Node Theory: Scale Invariance in the Node Satellization Algorithm [preprint]. SSRN; 2026. https://ssrn.com/abstract=6418778
4. Venet D, Dumont JE, Detours V. Most random gene expression signatures are significantly associated with breast cancer outcome. *PLoS Comput Biol*. 2011;7(10):e1002240. doi:10.1371/journal.pcbi.1002240
5. Cancer Genome Atlas Research Network, Weinstein JN, Collisson EA, et al. The Cancer Genome Atlas Pan-Cancer analysis project. *Nat Genet*. 2013;45(10):1113-1120. doi:10.1038/ng.2764
6. Grossman RL, Heath AP, Ferretti V, et al. Toward a shared vision for cancer genomic data. *N Engl J Med*. 2016;375(12):1109-1112. doi:10.1056/NEJMp1607591
7. Li Y, Dou Y, Da Veiga Leprevost F, et al. Proteogenomic data and resources for pan-cancer analysis. *Cancer Cell*. 2023;41(8):1397-1406. doi:10.1016/j.ccell.2023.06.009
8. Morton LM, Karyadi DM, Stewart C, et al. Radiation-related genomic profile of papillary thyroid carcinoma after the Chernobyl accident. *Science*. 2021;372(6543):eabg2538. doi:10.1126/science.abg2538
9. Barrett T, Wilhite SE, Ledoux P, et al. NCBI GEO: archive for functional genomics data sets—update. *Nucleic Acids Res*. 2013;41:D991-5. doi:10.1093/nar/gks1193
10. Dairo O, DePaula Oliveira L, Schaffer E, et al. FASN gene methylation is associated with fatty acid synthase expression and clinical-genomic features of prostate cancer. *Cancer Res Commun*. 2024;4(1):152-163. doi:10.1158/2767-9764.CRC-23-0248 [GSE183019]
11. Ramakrishnan S, Cortes-Gomez E, Athans SR, et al. Race-specific coregulatory and transcriptomic profiles associated with DNA methylation and androgen receptor in prostate cancer. *Genome Med*. 2024;16(1):52. doi:10.1186/s13073-024-01323-6 [GSE237995]
12. Argmann C, Hou R, Ungaro RC, et al. Biopsy and blood-based molecular biomarker of inflammation in IBD. *Gut*. 2023;72(7):1271-1287. doi:10.1136/gutjnl-2021-326451 [GSE193677]
13. Haberman Y, Karns R, Dexheimer PJ, et al. Ulcerative colitis mucosal transcriptomes reveal mitochondriopathy and personalized mechanisms underlying disease severity and treatment response. *Nat Commun*. 2019;10(1):38. doi:10.1038/s41467-018-07841-3 [GSE109142, GSE117993]
14. Lloyd-Price J, Arze C, Ananthakrishnan AN, et al. Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases. *Nature*. 2019;569(7758):655-662. doi:10.1038/s41586-019-1237-9 [GSE111889]
15. Haberman Y, Schirmer M, Dexheimer PJ, et al. Age-of-diagnosis dependent ileal immune intensification and reduced alpha-defensin in older versus younger pediatric Crohn disease patients despite already established dysbiosis. *Mucosal Immunol*. 2019;12(2):491-502. doi:10.1038/s41385-018-0114-4 [GSE101794]
16. Mo A, Krishnakumar C, Arafat D, et al. African ancestry proportion influences ileal gene expression in inflammatory bowel disease. *Cell Mol Gastroenterol Hepatol*. 2020;10(1):203-205. doi:10.1016/j.jcmgh.2020.02.001 [GSE137344]
17. Li B, Tsoi LC, Swindell WR, et al. Transcriptome analysis of psoriasis in a large case-control sample: RNA-seq provides insights into disease mechanisms. *J Invest Dermatol*. 2014;134(7):1828-1838. doi:10.1038/jid.2014.28 [GSE54456]
18. Tsoi LC, Rodriguez E, Degenhardt F, et al. Atopic dermatitis is an IL-13-dominant disease with greater molecular heterogeneity compared to psoriasis. *J Invest Dermatol*. 2019;139(7):1480-1489. doi:10.1016/j.jid.2018.12.018 [GSE121212]
19. Furusawa H, Cardwell JH, Okamoto T, et al. Chronic hypersensitivity pneumonitis, an interstitial lung disease with distinct molecular signatures. *Am J Respir Crit Care Med*. 2020;202(10):1430-1444. doi:10.1164/rccm.202001-0134OC [GSE150910]
20. Flam E, Jang C, Murashige D, et al. Integrated landscape of cardiac metabolism in end-stage human nonischemic dilated cardiomyopathy. *Nat Cardiovasc Res*. 2022;1(9):817-829. doi:10.1038/s44161-022-00117-6 [GSE141910]
21. Guo Y, Walsh AM, Fearon U, et al. CD40L-dependent pathway is active at various stages of rheumatoid arthritis disease progression. *J Immunol*. 2017;198(11):4490-4501. doi:10.4049/jimmunol.1601988 [GSE89408]
22. Yang S, Tang W, Azizian A, et al. Dysregulation of HNF1B/Clusterin axis enhances disease progression in a highly aggressive subset of pancreatic cancer patients. *Carcinogenesis*. 2022;43(12):1198-1210. doi:10.1093/carcin/bgac092 [GSE183795]
23. Badea L, Herlea V, Dima SO, et al. Combined gene expression analysis of whole-tissue and microdissected pancreatic ductal adenocarcinoma identifies genes specifically overexpressed in tumor epithelia. *Hepatogastroenterology*. 2008;55(88):2016-27. PMID 19260470 [GSE15471]
24. Pei H, Li L, Fridley BL, et al. FKBP51 affects cancer cell response to chemotherapy by negatively regulating Akt. *Cancer Cell*. 2009;16(3):259-66. doi:10.1016/j.ccr.2009.07.016 [GSE16515]
25. Frankish A, Carbonell-Sala S, Diekhans M, et al. GENCODE: reference annotation for the human and mouse genomes in 2023. *Nucleic Acids Res*. 2023;51(D1):D942-D949. doi:10.1093/nar/gkac1071
26. Han H, Cho JW, Lee S, et al. TRRUST v2: an expanded reference database of human and mouse transcriptional regulatory interactions. *Nucleic Acids Res*. 2018;46(D1):D380-D386. doi:10.1093/nar/gkx1013
27. Alvarez MJ, Shen Y, Giorgi FM, et al. Functional characterization of somatic mutations in cancer using network-based inference of protein activity. *Nat Genet*. 2016;48(8):838-847. doi:10.1038/ng.3593
28. Peters LA, Perrigoue J, Mortha A, et al. A functional genomics predictive network model identifies regulators of inflammatory bowel disease. *Nat Genet*. 2017;49(10):1437-1449. doi:10.1038/ng.3947 [GSE83687]
29. Friedrich M, Pohin M, Jackson MA, et al. IL-1-driven stromal-neutrophil interactions define a subset of patients with inflammatory bowel disease that does not respond to therapies. *Nat Med*. 2021;27(11):1970-1981. doi:10.1038/s41591-021-01520-5 [GSE166925]
30. Rubin MA, Zhou M, Dhanasekaran SM, et al. alpha-Methylacyl coenzyme A racemase as a tissue biomarker for prostate cancer. *JAMA*. 2002;287(13):1662-1670. doi:10.1001/jama.287.13.1662
31. Leach ST, Yang Z, Messina I, et al. Serum and mucosal S100 proteins, calprotectin (S100A8/S100A9) and S100A12, are elevated at diagnosis in children with inflammatory bowel disease. *Scand J Gastroenterol*. 2007;42(11):1321-1331. doi:10.1080/00365520701416709
32. Leek JT, Scharpf RB, Bravo HC, et al. Tackling the widespread and critical impact of batch effects in high-throughput data. *Nat Rev Genet*. 2010;11(10):733-9. doi:10.1038/nrg2825
33. Aran D, Camarda R, Odegaard J, et al. Comprehensive analysis of normal adjacent to tumor transcriptomes. *Nat Commun*. 2017;8(1):1077. doi:10.1038/s41467-017-01027-z

## Supplementary material

{{TABLAS1}}

{{TABLAS2}}

{{TABLAS3}}

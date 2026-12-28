# Benchmarks: R8, R52, MR, Ohsumed, 20NG

This article compares recorded results for hypergraph label spreading on
five text-classification datasets: R8, R52, MR, Ohsumed, and
20-Newsgroups. A tf-idf nearest-centroid classifier provides a baseline,
and published values from Ding et al. (2020) provide additional context.
Label spreading solves a regularized system of class scores rather than
training a neural network. It still requires choices about
preprocessing, the graph or hypergraph, the spreading coefficient, and
the decision rule.

The tables are read from the accompanying benchmark CSV files. Knitting
this article formats those recorded results; it does not rerun the
benchmark fits. Accuracy is reported as a proportion, with higher values
indicating more correct test predictions. Published results and local
experiments are identified separately because their protocols differ.

## Setup

The local experiments use the corpus files and train/test splits of Yao,
Mao, and Luo (2019), also used by Ding et al. (2020). Each corpus is
represented as a sparse document–word hypergraph. Document nodes include
both training and test documents; only training labels are provided to
the spreading calculation. This is a transductive protocol, in which
test-document features are available during construction. The sparse
implementation solves one regularized linear system per class using
conjugate gradients. The following calls illustrate the Zhou fit for a
connected corpus. The calls name `docs` by document ID and
`train_labels` by the IDs of labeled training documents. The full
harness in `benchmarks/harness.R` also handles disconnected components.

``` r

hg <- text_hypergraph(docs, weight = "tfidf", stop_words = character(),
                      sparse = TRUE)
fit <- hg_classify(hg, labels = train_labels, xi = 0.99, type = "zhou",
                   normalization = "class_mass")
```

The recorded train/test counts match the reference splits. Word
hyperedge counts are 7,688 for R8 and 8,892 for R52. For MR, Ohsumed,
and 20NG, the local vocabulary counts are 18,151, 13,349, and 36,970,
compared with the published counts of 18,764, 14,157, and 42,757.
Tokenization differs, including its treatment of digits. The recorded MR
construction also excludes one disconnected training document. These
differences limit exact comparability even when split identifiers are
shared.

## Full-split results

The table reports test accuracy, macro-averaged F1, construction time
(`build_s`), and classification time (`fit_s`). The accuracy interval
uses 1,000 bootstrap resamples of test predictions for a fixed fitted
solution. It describes resampling variation within that evaluation set,
not uncertainty from choosing another training split or model
specification.

``` r

knitr::kable(
  subset(results,
         select = c(dataset, method, accuracy, ci_low, ci_high, macro_f1,
                    build_s, fit_s)),
  digits = 4
)
```

| dataset | method | accuracy | ci_low | ci_high | macro_f1 | build_s | fit_s |
|:---|:---|---:|---:|---:|---:|---:|---:|
| 20ng | hypergraph_zhou_cmn | 0.8477 | 0.8399 | 0.8559 | 0.8406 | 41.416 | 1.223 |
| 20ng | hypergraph_random_walk_cmn | 0.7869 | 0.7780 | 0.7963 | 0.7893 | 41.283 | 2.734 |
| 20ng | hypergraph_zhou | 0.1020 | 0.0952 | 0.1091 | 0.0583 | 40.435 | 1.359 |
| 20ng | tfidf_centroid | 0.7796 | 0.7699 | 0.7890 | 0.7725 | 42.593 | 0.076 |
| R8 | hypergraph_zhou_cmn | 0.8451 | 0.8291 | 0.8593 | 0.6730 | 6.541 | 0.167 |
| R8 | hypergraph_random_walk_cmn | 0.8173 | 0.8017 | 0.8342 | 0.6470 | 6.444 | 0.265 |
| R8 | hypergraph_zhou | 0.4947 | 0.4737 | 0.5162 | 0.0827 | 5.921 | 0.104 |
| R8 | tfidf_centroid | 0.9246 | 0.9136 | 0.9361 | 0.8733 | 5.771 | 0.018 |
| R52 | hypergraph_zhou_cmn | 0.5284 | 0.5070 | 0.5471 | 0.3700 | 9.138 | 0.801 |
| R52 | hypergraph_random_walk_cmn | 0.5210 | 0.5004 | 0.5390 | 0.3771 | 5.227 | 1.126 |
| R52 | hypergraph_zhou | 0.4217 | 0.4019 | 0.4412 | 0.0114 | 6.680 | 0.851 |
| R52 | tfidf_centroid | 0.8797 | 0.8668 | 0.8917 | 0.7008 | 7.833 | 0.035 |
| ohsumed | hypergraph_zhou_cmn | 0.4702 | 0.4551 | 0.4860 | 0.4360 | 10.998 | 0.331 |
| ohsumed | hypergraph_random_walk_cmn | 0.5110 | 0.4964 | 0.5278 | 0.4616 | 9.715 | 0.630 |
| ohsumed | hypergraph_zhou | 0.1459 | 0.1348 | 0.1563 | 0.0111 | 9.218 | 0.349 |
| ohsumed | tfidf_centroid | 0.6347 | 0.6196 | 0.6500 | 0.5826 | 8.271 | 0.019 |
| mr | hypergraph_zhou_cmn | 0.7684 | 0.7538 | 0.7811 | 0.7683 | 6.402 | 0.055 |
| mr | hypergraph_random_walk_cmn | 0.7563 | 0.7423 | 0.7698 | 0.7560 | 5.987 | 0.135 |
| mr | hypergraph_zhou | 0.7414 | 0.7273 | 0.7561 | 0.7354 | 5.775 | 0.055 |
| mr | tfidf_centroid | 0.6851 | 0.6708 | 0.7006 | 0.6850 | 3.045 | 0.007 |

For these recorded splits, class-mass-normalized Zhou label spreading
has accuracy 0.8477 on 20NG and 0.7684 on MR, compared with 0.7796 and
0.6851 for the centroid baseline. On R8, R52, and Ohsumed, the centroid
baseline is more accurate in this comparison. On R52, for example, the
corresponding values are 0.5284 and 0.8797. The datasets differ in
vocabulary and class distribution as well as size, so these comparisons
do not isolate an effect of class imbalance.

Rows named `hypergraph_zhou` use the largest raw spreading score without
class-mass normalization. Their accuracies are 0.4947 on R8 and 0.1020
on 20NG. The `cmn` suffix identifies the alternative decision rule,
which normalizes each class-score column by its total mass before
choosing the largest score (Zhu et al. 2003). This changes the
predictions without changing the underlying linear solve.

`hypergraph_random_walk_cmn` instead uses the weighted random-walk
Laplacian (Chitra and Raphael 2019; Hayashi et al. 2020). On Ohsumed its
accuracy is 0.5110, compared with 0.4702 for the normalized Zhou
variant. This is a within-dataset comparison of two specified operators,
rather than a general ranking of Laplacian methods.

The largest recorded solve uses 18,846 documents, 36,970 word
hyperedges, and 20 classes. Its recorded classification time is 1.2
seconds on the benchmark machine. Runtime depends on hardware, matrix
sparsity, solver tolerances, and whether construction is included. These
times are not a controlled hardware comparison with the published neural
models.

## Comparison with published results

The published table quotes means over ten runs from Table 2 of Ding et
al. (2020). The local spreading scores are deterministic conditional on
the corpus representation, labeled split, and solver settings.
Comparisons with inductive models have different information conditions
because the local hypergraph uses the features of the test documents
during construction.

``` r

knitr::kable(published, digits = 4)
```

| dataset | model                  | accuracy |     sd | source                    |
|:--------|:-----------------------|---------:|-------:|:--------------------------|
| 20ng    | TextGCN (transductive) |   0.8643 | 0.0009 | Ding et al. 2020, Table 2 |
| R8      | TextGCN (transductive) |   0.9707 | 0.0010 | Ding et al. 2020, Table 2 |
| R52     | TextGCN (transductive) |   0.9356 | 0.0018 | Ding et al. 2020, Table 2 |
| ohsumed | TextGCN (transductive) |   0.6836 | 0.0056 | Ding et al. 2020, Table 2 |
| mr      | TextGCN (transductive) |   0.7674 | 0.0020 | Ding et al. 2020, Table 2 |
| 20ng    | HyperGAT               |   0.8662 | 0.0016 | Ding et al. 2020, Table 2 |
| R8      | HyperGAT               |   0.9797 | 0.0023 | Ding et al. 2020, Table 2 |
| R52     | HyperGAT               |   0.9498 | 0.0027 | Ding et al. 2020, Table 2 |
| ohsumed | HyperGAT               |   0.6990 | 0.0034 | Ding et al. 2020, Table 2 |
| mr      | HyperGAT               |   0.7832 | 0.0027 | Ding et al. 2020, Table 2 |
| 20ng    | fastText               |   0.7938 | 0.0030 | Ding et al. 2020, Table 2 |
| R8      | fastText               |   0.9613 | 0.0021 | Ding et al. 2020, Table 2 |
| R52     | fastText               |   0.9281 | 0.0009 | Ding et al. 2020, Table 2 |
| ohsumed | fastText               |   0.5770 | 0.0049 | Ding et al. 2020, Table 2 |
| mr      | fastText               |   0.7514 | 0.0020 | Ding et al. 2020, Table 2 |

On 20NG, class-mass-normalized Zhou label spreading has accuracy 0.8477,
compared with the quoted values 0.8643 for transductive TextGCN and
0.8662 for HyperGAT. On MR, the corresponding values are 0.7684, 0.7674,
and 0.7832. The table reports the remaining datasets. These results
provide numerical context for a simple baseline; their different
preprocessing, training, and evaluation protocols preclude attributing
the differences to architecture alone.

## Few labels

The low-label experiment subsamples the training labels within classes,
retaining at least one seed per class. Both local methods receive the
same selected labels. Five draws are used at each fraction, and `sd`
reports the standard deviation across those draws. The graph still
includes unlabeled test-document features, so the experiment remains
transductive.

``` r

knitr::kable(lowlabel, digits = 4)
```

| dataset | fraction | n_seeds | method              | accuracy |     sd | n_draws |
|:--------|---------:|--------:|:--------------------|---------:|-------:|--------:|
| R8      |     0.01 |      59 | hypergraph_zhou_cmn |   0.6965 | 0.0375 |       5 |
| R8      |     0.05 |     278 | hypergraph_zhou_cmn |   0.7523 | 0.0197 |       5 |
| R8      |     0.10 |     552 | hypergraph_zhou_cmn |   0.7869 | 0.0146 |       5 |
| R8      |     0.20 |    1101 | hypergraph_zhou_cmn |   0.8090 | 0.0055 |       5 |
| R8      |     0.01 |      59 | tfidf_centroid      |   0.8917 | 0.0080 |       5 |
| R8      |     0.05 |     278 | tfidf_centroid      |   0.9222 | 0.0093 |       5 |
| R8      |     0.10 |     552 | tfidf_centroid      |   0.9218 | 0.0073 |       5 |
| R8      |     0.20 |    1101 | tfidf_centroid      |   0.9246 | 0.0030 |       5 |
| mr      |     0.01 |      72 | hypergraph_zhou_cmn |   0.5675 | 0.0099 |       5 |
| mr      |     0.05 |     356 | hypergraph_zhou_cmn |   0.6280 | 0.0129 |       5 |
| mr      |     0.10 |     712 | hypergraph_zhou_cmn |   0.6671 | 0.0049 |       5 |
| mr      |     0.20 |    1422 | hypergraph_zhou_cmn |   0.6984 | 0.0069 |       5 |
| mr      |     0.01 |      72 | tfidf_centroid      |   0.5541 | 0.0072 |       5 |
| mr      |     0.05 |     356 | tfidf_centroid      |   0.6201 | 0.0046 |       5 |
| mr      |     0.10 |     712 | tfidf_centroid      |   0.6522 | 0.0115 |       5 |
| mr      |     0.20 |    1422 | tfidf_centroid      |   0.6677 | 0.0025 |       5 |
| ohsumed |     0.01 |      46 | hypergraph_zhou_cmn |   0.1345 | 0.0094 |       5 |
| ohsumed |     0.05 |     178 | hypergraph_zhou_cmn |   0.2120 | 0.0133 |       5 |
| ohsumed |     0.10 |     345 | hypergraph_zhou_cmn |   0.2567 | 0.0120 |       5 |
| ohsumed |     0.20 |     678 | hypergraph_zhou_cmn |   0.3248 | 0.0120 |       5 |
| ohsumed |     0.01 |      46 | tfidf_centroid      |   0.2422 | 0.0350 |       5 |
| ohsumed |     0.05 |     178 | tfidf_centroid      |   0.4094 | 0.0242 |       5 |
| ohsumed |     0.10 |     345 | tfidf_centroid      |   0.4876 | 0.0128 |       5 |
| ohsumed |     0.20 |     678 | tfidf_centroid      |   0.5463 | 0.0026 |       5 |

On MR, the recorded 1% condition uses 72 labels and gives accuracies
0.5675 for spreading and 0.5541 for the centroid. At 20%, the seed count
is 1,422 and the accuracies are 0.6984 and 0.6677. The table contains
the R8 and Ohsumed comparisons. Five draws provide only a limited
description of sensitivity to label selection. They do not establish
performance under other sampling mechanisms.

## Unsupervised clustering against UMAP and HDBSCAN

The clustering comparison fits R8 without using the document labels as
training inputs. Hypergraph spectral clustering requests eight clusters.
The alternatives use tf-idf features reduced by singular-value
decomposition and UMAP, followed by HDBSCAN or eight-cluster k-means.
The specified cluster count matches R8’s eight reference classes, which
is information used in the comparison design.

The resulting partitions are evaluated using adjusted Rand index (ARI),
adjusted mutual information (AMI), and normalized mutual information
(NMI). The first two include a chance adjustment. All three measure
agreement with the reference labels, rather than intrinsic semantic
quality. This experiment uses the stated clustering pipeline rather than
the BERTopic package.

``` r

knitr::kable(
  subset(unsupervised_effects,
         select = c(comparator, metric, hypergraphs_mean, baseline_mean,
                    mean_difference, difference_ci_low,
                    difference_ci_high, paired_dz)),
  digits = 4
)
```

| comparator | metric | hypergraphs_mean | baseline_mean | mean_difference | difference_ci_low | difference_ci_high | paired_dz |
|:---|:---|---:|---:|---:|---:|---:|---:|
| umap_hdbscan | ari | 0.4306 | 0.0366 | 0.3940 | 0.3855 | 0.4013 | 29.9417 |
| umap_hdbscan | ami | 0.5416 | 0.3320 | 0.2096 | 0.2024 | 0.2157 | 18.2523 |
| umap_hdbscan | nmi | 0.5425 | 0.3499 | 0.1926 | 0.1860 | 0.1983 | 18.2318 |
| umap_kmeans_k8 | ari | 0.4306 | 0.3934 | 0.0372 | 0.0270 | 0.0478 | 2.0459 |
| umap_kmeans_k8 | ami | 0.5416 | 0.5635 | -0.0219 | -0.0350 | -0.0088 | -0.9807 |
| umap_kmeans_k8 | nmi | 0.5425 | 0.5644 | -0.0219 | -0.0341 | -0.0087 | -0.9825 |

The recorded HDBSCAN pipeline produces more than eight groups and marks
some documents as outliers. Its lower agreement with the reference
labels therefore combines differences in resolution, outlier handling,
and assignment. Against eight-cluster k-means, the mean ARI difference
favoring the hypergraph solution is 0.0372, with paired bootstrap
interval 0.0270 to 0.0478. The AMI and NMI differences have the opposite
direction in the recorded results. Report all selected metrics rather
than treating one as a complete ranking of the methods.

## BERTopic

A separate R8 experiment uses BERTopic 0.17.4 (Grootendorst 2022) with
`all-MiniLM-L6-v2` document embeddings, UMAP, HDBSCAN, and class-based
tf-idf. Ten seeds are recorded. The comparison includes the default
clustering, a model reduced to eight topics, and a reduced model with
outliers reassigned by embedding similarity.

Two hypergraph variants request eight clusters: a document–word tf-idf
hypergraph and a document kNN hypergraph constructed from the same
MiniLM embeddings. The embedding comparison holds the encoder output
fixed while changing neighborhood construction and clustering. This does
not hold every downstream hyperparameter fixed.

``` r

knitr::kable(
  aggregate(cbind(ari, ami, nmi, n_clusters, outlier_fraction) ~ method,
            data = bertopic_seeds, FUN = mean),
  digits = 4, caption = "Means over ten seeds"
)
```

| method                 |    ari |    ami |    nmi | n_clusters | outlier_fraction |
|:-----------------------|-------:|-------:|-------:|-----------:|-----------------:|
| bertopic_default       | 0.0478 | 0.3326 | 0.3490 |      130.7 |           0.3328 |
| bertopic_k             | 0.2320 | 0.3578 | 0.3597 |        8.0 |           0.3328 |
| bertopic_k_assigned    | 0.4099 | 0.5328 | 0.5342 |        8.0 |           0.0000 |
| hypergraphs_hypergraph | 0.4306 | 0.5416 | 0.5425 |        8.0 |           0.0000 |
| hypergraphs_knn_sbert  | 0.5124 | 0.6107 | 0.6115 |        8.0 |           0.0000 |

Means over ten seeds {.table}

``` r

knitr::kable(
  subset(bertopic_effects, comparator == "bertopic_k_assigned",
         select = c(reference, metric, hypergraphs_mean, baseline_mean,
                    mean_difference, difference_ci_low,
                    difference_ci_high)),
  digits = 4, caption = "Paired effects against the fully assigned eight-topic BERTopic"
)
```

|  | reference | metric | hypergraphs_mean | baseline_mean | mean_difference | difference_ci_low | difference_ci_high |
|:---|:---|:---|---:|---:|---:|---:|---:|
| 5 | hypergraphs_hypergraph | ari | 0.4306 | 0.4099 | 0.0207 | 0.0176 | 0.0230 |
| 6 | hypergraphs_knn_sbert | ari | 0.5124 | 0.4099 | 0.1026 | 0.0992 | 0.1050 |
| 11 | hypergraphs_hypergraph | ami | 0.5416 | 0.5328 | 0.0087 | 0.0011 | 0.0153 |
| 12 | hypergraphs_knn_sbert | ami | 0.6107 | 0.5328 | 0.0778 | 0.0703 | 0.0845 |
| 17 | hypergraphs_hypergraph | nmi | 0.5425 | 0.5342 | 0.0082 | 0.0001 | 0.0148 |
| 18 | hypergraphs_knn_sbert | nmi | 0.6115 | 0.5342 | 0.0772 | 0.0694 | 0.0839 |

Paired effects against the fully assigned eight-topic BERTopic {.table}

Default BERTopic produces between 121 and 138 topics and leaves an
average of 33% of documents labeled as outliers. Differences from the
fully assigned eight-cluster solutions therefore include both resolution
and outlier treatment.

Against the eight-topic BERTopic variant with reassigned outliers, the
mean ARI differences are 0.0207 for the tf-idf hypergraph and 0.1026 for
the embedding kNN hypergraph. Their paired intervals are 0.0176 to
0.0230 and 0.0992 to 0.1050, respectively. The kNN AMI difference is
0.0778.

These intervals summarize seed variation in the recorded runs. They
exclude uncertainty from corpus selection, encoder choice, and
hyperparameter selection. Only document assignments are evaluated;
BERTopic’s topic representations are outside this comparison.

## Choice of method

Use these results to define comparisons for the intended application.
Include a transparent baseline, state whether the protocol is
transductive or inductive, and distinguish preprocessing from the
classification or clustering method. Compare decision rules on the same
split and report macro-F1 alongside accuracy when class balance matters.

The recorded results support dataset-specific comparisons under the
reported settings. They do not establish that one method is generally
preferable for balanced, imbalanced, or sparsely labeled corpora. For a
new study, evaluate on held-out data and assess sensitivity to label
selection and model specification.

## References

Campello, R. J. G. B., Moulavi, D., & Sander, J. (2013). Density-based
clustering based on hierarchical density estimates. *Advances in
Knowledge Discovery and Data Mining (PAKDD 2013)*, 160-172.
<https://doi.org/10.1007/978-3-642-37456-2_14>

Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
edge-dependent vertex weights. *Proceedings of the 36th International
Conference on Machine Learning*, PMLR 97, 1172-1181.

Ding, K., Wang, J., Li, J., Li, D., & Liu, H. (2020). Be more with less:
Hypergraph attention networks for inductive text classification.
*Proceedings of the 2020 Conference on Empirical Methods in Natural
Language Processing*, 4927-4936.

Grootendorst, M. (2022). BERTopic: Neural topic modeling with a
class-based TF-IDF procedure. arXiv:2203.05794.

Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
random walks, Laplacians, and clustering. *Proceedings of the 29th ACM
International Conference on Information and Knowledge Management*,
495-504. <https://doi.org/10.1145/3340531.3412034>

McInnes, L., Healy, J., & Melville, J. (2018). UMAP: Uniform manifold
approximation and projection for dimension reduction. arXiv:1802.03426.

Yao, L., Mao, C., & Luo, Y. (2019). Graph convolutional networks for
text classification. *Proceedings of the AAAI Conference on Artificial
Intelligence*, 33, 7370-7377.

Zhou, D., Huang, J., & Schölkopf, B. (2006). Learning with hypergraphs:
Clustering, classification, and embedding. *Advances in Neural
Information Processing Systems 19*.

Zhu, X., Ghahramani, Z., & Lafferty, J. (2003). Semi-supervised learning
using Gaussian fields and harmonic functions. *Proceedings of the 20th
International Conference on Machine Learning*, 912-919.

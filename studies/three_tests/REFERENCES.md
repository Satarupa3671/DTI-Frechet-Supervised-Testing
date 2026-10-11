# References for benchmark methods and geometry

The code implements or adapts the methods described below. Citations do not
imply that guarantees proved for one response representation or reference-law
construction transfer unchanged to every simulation geometry.

1. Strobl, E. V., Zhang, K. and Visweswaran, S. (2019). Approximate
   kernel-based conditional independence tests for fast non-parametric causal
   discovery. *Journal of Causal Inference*, **7**(1), 20180017.
   [DOI](https://doi.org/10.1515/jci-2018-0017),
   [preprint](https://arxiv.org/abs/1702.03877),
   [authors' code](https://github.com/ericstrobl/RCIT).
   The package implements published RCIT with the HBE approximation and checks
   the specification against commit
   `7a7fb2be17ca6d8c657c750d435032824d1111a9`.

2. Zhang, K., Peters, J., Janzing, D. and Schölkopf, B. (2011). Kernel-based
   conditional independence test and application in causal discovery.
   *Proceedings of UAI 2011*, 804--813.
   [Primary paper](https://webdav.tuebingen.mpg.de/causality/UAI11_KCItest.pdf).

3. McArdle, B. H. and Anderson, M. J. (2001). Fitting multivariate models to
   community data: a comment on distance-based redundancy analysis. *Ecology*,
   **82**, 290--297.
   [DOI](https://doi.org/10.1890/0012-9658(2001)082%5B0290:FMMTCD%5D2.0.CO;2).

4. Freedman, D. and Lane, D. (1983). A nonstochastic interpretation of reported
   significance levels. *Journal of Business & Economic Statistics*, **1**(4),
   292--298. [DOI](https://doi.org/10.1080/07350015.1983.10509354).

5. Dubey, P. and Müller, H.-G. (2019). Fréchet analysis of variance for random
   objects. *Biometrika*, **106**(4), 803--821.
   [DOI](https://doi.org/10.1093/biomet/asz052),
   [preprint](https://arxiv.org/abs/1710.02761).

6. Gretton, A., Borgwardt, K. M., Rasch, M. J., Schölkopf, B. and Smola, A.
   (2012). A kernel two-sample test. *Journal of Machine Learning Research*,
   **13**, 723--773. [Journal article](https://jmlr.org/papers/v13/gretton12a.html).

7. Rahimi, A. and Recht, B. (2007). Random features for large-scale kernel
   machines. *Advances in Neural Information Processing Systems*, **20**.
   [Conference paper](https://proceedings.neurips.cc/paper/2007/hash/013a006f03dbc5392effeb8f18fda755-Abstract.html).

8. Petersen, A., Liu, X. and Divani, A. A. (2021). Wasserstein F-tests and
   confidence bands for the Fréchet regression of density response curves.
   *Annals of Statistics*, **49**(1), 590--611.
   [DOI](https://doi.org/10.1214/20-AOS1971),
   [preprint](https://arxiv.org/abs/1910.13418).
   This geometry-specific method is documented but is not relabelled as the
   package's generic dbRDA comparison.

9. Song, W., Dubey, P., Müller, H.-G. and Petersen, A. (2026). Inference for
   Fréchet regression. [arXiv:2605.19519](https://arxiv.org/abs/2605.19519).
   Its random-multiplier construction is outside the retained simulation
   specification and is therefore cited but not executed here.

10. Székely, G. J. and Rizzo, M. L. (2013). Energy statistics: a class of
    statistics based on distances. *Journal of Statistical Planning and
    Inference*, **143**(8), 1249--1272.
    [DOI](https://doi.org/10.1016/j.jspi.2013.03.018).

11. Lin, Z. (2019). Riemannian geometry of symmetric positive definite matrices
    via Cholesky decomposition. *SIAM Journal on Matrix Analysis and
    Applications*, **40**(4), 1353--1370.
    [DOI](https://doi.org/10.1137/18M1221084),
    [preprint](https://arxiv.org/abs/1908.09326).

12. Wynne, G. and Duncan, A. B. (2022). A kernel two-sample test for functional
    data. *Journal of Machine Learning Research*, **23**(73), 1--51.
    [Journal article](https://jmlr.org/papers/v23/20-1180.html).

13. Feragen, A., Lauze, F. and Hauberg, S. (2015). Geodesic exponential
    kernels: when curvature and linearity conflict. *Proceedings of CVPR 2015*.
    [Primary paper](https://www.cv-foundation.org/openaccess/content_cvpr_2015/papers/Feragen_Geodesic_Exponential_Kernels_2015_CVPR_paper.pdf).

14. Wilson, E. B. (1927). Probable inference, the law of succession, and
    statistical inference. *Journal of the American Statistical Association*,
    **22**(158), 209--212.
    [DOI](https://doi.org/10.1080/01621459.1927.10502953).
    The package reports Wilson binomial intervals rather than truncated Wald
    intervals.

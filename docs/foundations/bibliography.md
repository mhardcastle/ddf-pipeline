# Bibliography

*Reference · [Foundations](README.md) · [ddf-pipeline](../README.md)*

This page lists the papers, books and technical notes cited by the pages of
this documentation, together with the main publications of ddf-pipeline,
DDFacet and killMS. Entries are grouped by subject and sorted by author and
year. Each gives the authors, year, title, publication and a link to the DOI or
arXiv preprint where one exists; the last sentence says what the work is cited
for.

## The tools and surveys

- Hardcastle, M. J., Gürkan, G., van Weeren, R. J., Williams, W. L., et al.
  (2016). LOFAR/H-ATLAS: a deep low-frequency survey of the Herschel-ATLAS
  North Galactic Pole field. *MNRAS* 462, 1910–1936.
  <https://doi.org/10.1093/mnras/stw1763>. The bootstrap and correction of the
  flux density scale.
- Shimwell, T. W., Röttgering, H. J. A., Best, P. N., Williams, W. L., et
  al. (2017). The LOFAR Two-metre Sky Survey. I. Survey description and
  preliminary data release. *A&A* 598, A104.
  <https://doi.org/10.1051/0004-6361/201629313>. The survey.
- Shimwell, T. W., Tasse, C., Hardcastle, M. J., Mechev, A. P., et al.
  (2019). The LOFAR Two-metre Sky Survey. II. First data release. *A&A* 622,
  A1. <https://doi.org/10.1051/0004-6361/201833559>. The first version of
  ddf-pipeline, its steps and data volumes.
- Shimwell, T. W., Hardcastle, M. J., Tasse, C., Best, P. N., et al. (2022).
  The LOFAR Two-metre Sky Survey. V. Second data release. *A&A* 659, A1.
  <https://doi.org/10.1051/0004-6361/202142484>. The sensitivity and sky
  coverage of the second release.
- Tasse, C., Hugo, B., Mirmont, M., Smirnov, O., et al. (2018). Faceting for
  direction-dependent spectral deconvolution. *A&A* 611, A87.
  <https://doi.org/10.1051/0004-6361/201731474>. The DDFacet paper: facets,
  the wideband point spread function, and the HMP and SSD algorithms.
- Tasse, C., Shimwell, T., Hardcastle, M. J., O'Sullivan, S. P., et al.
  (2021). The LOFAR Two-meter Sky Survey: Deep Fields Data Release 1. I.
  Direction-dependent calibration and imaging. *A&A* 648, A1.
  <https://doi.org/10.1051/0004-6361/202038804>. The second version of
  ddf-pipeline, and the absorption of unmodelled emission.
- van Weeren, R. J., Shimwell, T. W., Botteon, A., Brunetti, G., et al.
  (2021). LOFAR observations of galaxy clusters in HETDEX. *A&A* 651, A115.
  <https://doi.org/10.1051/0004-6361/202039826>. Extraction of a target and
  its further calibration.

## Calibration

- Cornwell, T. J., and Wilkinson, P. N. (1981). A new method for making maps
  with unstable radio interferometers. *MNRAS* 196, 1067–1086.
  <https://doi.org/10.1093/mnras/196.4.1067>. Self-calibration.
- de Gasperin, F., Dijkema, T. J., Drabent, A., Mevius, M., et al. (2019).
  Systematic effects in LOFAR data: A unified calibration strategy. *A&A*
  622, A5. <https://doi.org/10.1051/0004-6361/201833867>. The list of effects,
  their matrices and frequency laws.
- Intema, H. T., van der Tol, S., Cotton, W. D., Cohen, A. S., et al. (2009).
  Ionospheric calibration of low frequency radio interferometric observations
  using the peeling scheme. *A&A* 501, 1185–1205.
  <https://doi.org/10.1051/0004-6361/200811094>. Peeling, isoplanatic
  conditions, and how difficulty scales with frequency.
- Noordam, J. E. (2004). LOFAR calibration challenges. *Proceedings of SPIE*
  5489, 817. <https://doi.org/10.1117/12.544262>. Peeling.
- Pearson, T. J., and Readhead, A. C. S. (1984). Image formation by
  self-calibration in radio astronomy. *ARA&A* 22, 97–130.
  <https://doi.org/10.1146/annurev.aa.22.090184.000525>. A review of
  self-calibration.
- Smirnov, O. M. (2011a). Revisiting the radio interferometer measurement
  equation. I. A full-sky Jones formalism. *A&A* 527, A106.
  <https://doi.org/10.1051/0004-6361/201016082>. The whole-sky equation and
  the factors of 2.
- Smirnov, O. M. (2011b). Revisiting the radio interferometer measurement
  equation. II. Calibration and direction-dependent effects. *A&A* 527, A107.
  <https://doi.org/10.1051/0004-6361/201116434>. Calibration in the same
  formalism and its ambiguities.
- Smirnov, O. M., and Tasse, C. (2015). Radio interferometric gain
  calibration as a complex optimization problem. *MNRAS* 449, 2668–2684.
  <https://doi.org/10.1093/mnras/stv418>. Calibration as an optimisation over
  complex numbers, with Wirtinger derivatives.
- Tasse, C. (2014a). Applying Wirtinger derivatives to the radio
  interferometry calibration problem. arXiv:1410.8706.
  <https://arxiv.org/abs/1410.8706>. The sparse Jacobian used by CohJones.
- Tasse, C. (2014b). Nonlinear Kalman filters for calibration in radio
  interferometry. *A&A* 566, A127.
  <https://doi.org/10.1051/0004-6361/201423503>. The filtering approach behind
  KAFCA, and the discussion of ill-conditioning.
- Bell, B. M., and Cathey, F. W. (1993). The iterated Kalman filter update as
  a Gauss-Newton method. *IEEE Transactions on Automatic Control* 38 (2),
  294–297. <https://doi.org/10.1109/9.250476>. Why repeating a Kalman update
  on the same data is an optimisation.
- Goffin, S., Barrau, A., Bonnabel, S., Brüls, O., and Sacré, P. (2024).
  Iterated invariant extended Kalman filter (IterIEKF). arXiv preprint.
  <https://arxiv.org/abs/2404.10665>. The cost that the iterated update
  minimises, after Bell and Cathey.
- Kreutz-Delgado, K. (2009). The complex gradient operator and the
  CR-calculus. arXiv:0906.4835. <https://arxiv.org/abs/0906.4835>.
  Differentiating functions of complex numbers, the basis of Wirtinger
  derivatives.

## The measurement equation

- Hamaker, J. P., Bregman, J. D., and Sault, R. J. (1996). Understanding
  radio polarimetry. I. Mathematical foundations. *A&AS* 117, 137–147.
  <https://doi.org/10.1051/aas:1996146>. The first statement of the equation,
  with 4-by-4 matrices.
- Hamaker, J. P., and Bregman, J. D. (1996). Understanding radio polarimetry.
  III. Interpreting the IAU/IEEE definitions of the Stokes parameters. *A&AS*
  117, 161–165. <https://doi.org/10.1051/aas:1996147>. The brightness matrix in
  terms of the Stokes parameters.
- Hamaker, J. P. (2000). Understanding radio polarimetry. IV. The
  full-coherency analogue of scalar self-calibration. *A&AS* 143, 515–534.
  <https://doi.org/10.1051/aas:2000337>. The 2-by-2 form of the equation.
- van Cittert, P. H. (1934). Die wahrscheinliche Schwingungsverteilung in
  einer von einer Lichtquelle direkt oder mittels einer Linse beleuchteten
  Ebene. *Physica* 1, 201–210.
  <https://doi.org/10.1016/S0031-8914(34)90026-4>. One half of the van
  Cittert-Zernike theorem.
- Zernike, F. (1938). The concept of degree of coherence and its application to
  optical problems. *Physica* 5, 785–795.
  <https://doi.org/10.1016/S0031-8914(38)80203-2>. The other half.

## Imaging and deconvolution

- Bhatnagar, S., Cornwell, T. J., Golap, K., and Uson, J. M. (2008).
  Correcting direction-dependent gains in the deconvolution of radio
  interferometric images. *A&A* 487, 419–429.
  <https://doi.org/10.1051/0004-6361:20079284>. A-projection.
- Briggs, D. S. (1995). *High fidelity deconvolution of moderately resolved
  sources*. PhD thesis, New Mexico Institute of Mining and Technology.
  <https://www.aoc.nrao.edu/dissertations/dbriggs/>. Robust weighting.
- Clark, B. G. (1980). An efficient implementation of the algorithm 'CLEAN'.
  *A&A* 89, 377. <https://openalex.org/W3026858350>. Major and minor cycles.
- Cornwell, T. J. (2008). Multiscale CLEAN deconvolution of radio synthesis
  images. *IEEE JSTSP* 2, 793–801.
  <https://doi.org/10.1109/JSTSP.2008.2006388>. Deconvolution at several
  scales.
- Cornwell, T. J., Golap, K., and Bhatnagar, S. (2008). The noncoplanar
  baselines effect in radio interferometry: The W-projection algorithm.
  *IEEE JSTSP* 2, 647–657.
  <https://doi.org/10.1109/JSTSP.2008.2005290>. W-projection.
- Cornwell, T. J., and Perley, R. A. (1992). Radio-interferometric imaging of
  very large fields: the problem of non-coplanar arrays. *A&A* 261, 353.
  <https://openalex.org/W1632833305>. Faceting for wide fields.
- Dabbech, A., Ferrari, C., Mary, D., Slezak, E., et al. (2015). MORESANE:
  MOdel REconstruction by Synthesis-ANalysis Estimators. *A&A* 576, A7.
  <https://doi.org/10.1051/0004-6361/201424602>. An optional initial model of
  DDFacet's SSD.
- Högbom, J. A. (1974). Aperture synthesis with a non-regular distribution of
  interferometer baselines. *A&AS* 15, 417.
  <https://openalex.org/W1613559169>. CLEAN.
- Offringa, A. R., McKinley, B., Hurley-Walker, N., Briggs, F. H., et al.
  (2014). wsclean: an implementation of a fast, generic wide-field imager for
  radio astronomy. *MNRAS* 444, 606–619.
  <https://doi.org/10.1093/mnras/stu1368>. W-stacking.
- Offringa, A. R., and Smirnov, O. (2017). An optimized algorithm for
  multiscale wideband deconvolution of radio astronomical images. *MNRAS* 471,
  301–316. <https://doi.org/10.1093/mnras/stx1547>. The multi-scale algorithm
  of WSClean.
- Rau, U., and Cornwell, T. J. (2011). A multi-scale multi-frequency
  deconvolution algorithm for synthesis imaging in radio interferometry. *A&A*
  532, A71. <https://doi.org/10.1051/0004-6361/201117104>. Wideband
  deconvolution.
- Schwab, F. R. (1984). Relaxing the isoplanatism assumption in
  self-calibration; applications to low-frequency radio interferometry. *AJ*
  89, 1076. <https://doi.org/10.1086/113605>. The major cycle that subtracts in
  the visibilities.

## The ionosphere and LOFAR

- Intema, H. T., Jagannathan, P., Mooley, K. P., and Frail, D. A. (2017). The
  GMRT 150 MHz all-sky radio survey: first alternative data release TGSS ADR1.
  *A&A* 598, A78. <https://doi.org/10.1051/0004-6361/201628536>. The TGSS
  catalogue that seeds the first masks of ddf-pipeline.
- Mevius, M., van der Tol, S., Pandey, V. N., Vedantham, H. K., et al.
  (2016). Probing ionospheric structures using the LOFAR radio telescope.
  *Radio Science* 51, 927–941. <https://doi.org/10.1002/2016RS006028>.
  Measured differences of electron content on LOFAR.
- van Haarlem, M. P., Wise, M. W., Gunst, A. W., Heald, G., et al. (2013).
  LOFAR: The LOw-Frequency ARray. *A&A* 556, A2.
  <https://doi.org/10.1051/0004-6361/201220873>. The telescope, its stations
  and beams.
- International Telecommunication Union (2001). Recommendation ITU-R P.531-6:
  ionospheric propagation data and prediction methods required for the design
  of satellite services and systems.
  <https://www.itu.int/rec/R-REC-P.531-6-200102-S/en>. Ionospheric propagation
  and Faraday rotation.
- Smith, D. J. B., Dunne, L., Maddox, S. J., Eales, S., et al. (2011).
  Herschel-ATLAS: counterparts from the ultraviolet-near-infrared in the
  science demonstration phase catalogue. *MNRAS* 416, 857–872.
  <https://doi.org/10.1111/j.1365-2966.2011.18827.x>. Matching radio sources
  with an optical catalogue, the method behind ddf-pipeline's astrometric
  offsets.

## Books and data formats

- Kemball, A. J., and Wieringa, M. H., editors (2000). MeasurementSet
  definition version 2.0. Casacore note 229.
  <https://casa.nrao.edu/Memos/229.html>. The definition of the Measurement
  Set.
- Thompson, A. R., Moran, J. M., and Swenson, G. W. (2017). *Interferometry
  and Synthesis in Radio Astronomy*, third edition. Springer, open access.
  <https://doi.org/10.1007/978-3-319-44431-4>. The reference textbook, from
  visibilities to calibration.
- van Diepen, G. (2022). Table Query Language. Casacore note 199.
  <https://github.com/casacore/casacore-notes>. The definition of TaQL.

## Courses and open textbooks

- Smirnov, O., Foster, G., Bester, L., Deane, R., Tasse, C., et al.
  *Fundamentals of Radio Interferometry*: a community notebook-based book and
  course used for the NASSP 2016 Masters course. Repository:
  <https://github.com/o-smirnov/fundamentals_of_interferometry>; course pages:
  <https://griffinfoster.github.io/fundamentals_of_interferometry/>. The
  chapter map to these foundations pages is in
  [Fundamentals of Radio Interferometry](fundamentals-of-interferometry.md).

## See also

- [Radio interferometry](radio-interferometry.md),
  [The measurement equation](measurement-equation.md),
  [Imaging and deconvolution](imaging-and-deconvolution.md) and
  [Calibration](calibration.md) cite these works where they use them.
- The [glossary](../glossary.md) explains the terms.

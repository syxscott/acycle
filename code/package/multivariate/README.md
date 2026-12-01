# Acycle Multivariate Analysis

The Multivariate menu contains distance-based PCoA ordination, ANOSIM and
one-factor PERMANOVA. The numerical functions use base MATLAB. The
implementation was originally ported from [PaleoAST](https://github.com/syxscott/PaleoAST).

## Data and workflow

Select a numeric table in the Acycle file list. The first column contains
depth or time and each remaining column is one variable. You can also
select several files on the same coordinate grid. Files are sorted by
coordinate before comparison, and missing measurement rows are excluded
jointly after alignment. The importer accepts comma-, semicolon-, tab- and
space-delimited text with an optional column-name row. Blank lines and
comment lines are ignored. Use a decimal point for numeric values and an
empty field, NaN, NA, or N/A for a missing measurement. A missing or infinite
coordinate or a malformed record is reported with its source line number.
Multiple files with different coordinates, or ambiguous duplicate
coordinates, require alignment or interpolation first.

- **PCoA Ordination** runs on opening with standardized Euclidean distance.
  Change the distance or correction and select **Run** to recompute.
  Optional depth/time boundaries color the ordination.
- **ANOSIM** and **PERMANOVA** open with a boundary field. Enter ascending
  coordinates such as 25 40, then select **Run**. A sample on a boundary
  enters the higher interval. Empty intervals keep their original group
  numbers and are shown with zero samples. The tests require two nonempty
  groups and replication.
- **Save results** creates a short, uniquely named folder beside the source
  data. **Save as** lets you choose another folder. The bundle contains group
  assignments, ordination coordinates and eigenvalues, a text report, a CSV
  parameter table, a MATLAB figure, and a vector PDF. An Excel workbook is
  added when the spreadsheet writer can create it. Permutation results are
  included when computed. The distance matrix is included for runs of up
  to 2,000 samples. The parameter table records this choice. A failed save
  leaves existing result bundles intact.

## Distances and scientific interpretation

Euclidean and Manhattan support column z-scores. Bray–Curtis requires
raw nonnegative abundances and a pair of all-zero samples makes it
undefined. Binary Jaccard uses raw presence or absence. Z-scores are
disabled for Bray–Curtis and Jaccard. For PCoA, Lingoes correction can
remove negative eigenvalues. Axis percentages use the sum of the positive
spectrum, and the original negative-eigenvalue sum and correction are
recorded.

The depth/time boundary workflow defaults to descriptive group statistics.
Free label shuffles assume exchangeable samples. In an ordered, potentially
autocorrelated series, the optional **Exploratory permutation p-value**
should be interpreted accordingly. PERMANOVA can also reflect differences
in within-group dispersion. Its reported pseudo-F and R-squared use the
original distances. The PCoA correction applies to the companion plot only.

The window limits runs to 3,000 samples and also checks the product of
the number of sample pairs and the requested permutations. This keeps the
dense distance and ordination computation bounded. Longer data can be
explicitly subset or resampled with Acycle before analysis. During distance
construction and permutations, the progress dialog can cancel the analysis
between batches. The eigensolver returns before a pending cancellation
can be applied.

## Programmatic use and tests

Run multivariateSelfTest in MATLAB. Its fixtures cover Euclidean distance
reconstruction, non-Euclidean eigenvalues and Lingoes correction, average
ranks, fixed-seed null distributions, degenerate designs and validation.

    D = multivariateDistanceMatrix(data,'braycurtis',false);
    groups = multivariateGroupLabels(axisValues,[4 8]);
    descriptive = multivariatePermanova(D,groups,'Permutations',0);
    ordination = multivariatePcoa(D,'Correction','lingoes');
    % Use free permutations only with an appropriate sampling design.
    test = multivariateAnosim(D,groups,'Permutations',999,'RandomSeed',42);

The tests implement Clarke's ANOSIM R and Anderson's one-factor
PERMANOVA. See [vegan ANOSIM](https://vegandevs.github.io/vegan/reference/anosim.html),
[vegan PERMANOVA](https://vegandevs.github.io/vegan/reference/adonis.html),
and the [vegan permutation designs](https://vegandevs.github.io/vegan/reference/permutations.html).

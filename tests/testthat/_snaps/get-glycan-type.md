# get_glycan_type rejects unsupported inputs

    Code
      get_glycan_type(NULL)
    Condition
      Error in `get_glycan_type()`:
      ! Assertion on 'exp' failed: Must inherit from class 'GlycomicSE'/'GlycoproteomicSE', but has class 'NULL'.

---

    Code
      get_glycan_type(SummarizedExperiment::SummarizedExperiment())
    Condition
      Error in `get_glycan_type()`:
      ! Assertion on 'exp' failed: Must inherit from class 'GlycomicSE'/'GlycoproteomicSE', but has class 'SummarizedExperiment'.


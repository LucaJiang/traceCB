# traceCB

**traceCB** maps trans-ancestry cell-type-specific eQTL effects by integrating
single-cell and bulk-tissue summary statistics. This documentation covers the
installable Python package, full-data workflow, tutorial, simulations, and
manuscript analyses distributed with the repository.

[![traceCB Workflow](img/traceCB.jpg)](img/traceCB.jpg)

!!! info "Key Capabilities"
    traceCB enables researchers to:
    
    * **Integrate** single-cell and bulk eQTL data for trans-ancestry ct-eQTL mapping
    * **Estimate** effects efficiently with a generalized method-of-moments model
    * **Increase** discovery power while maintaining type I error control

---

## Features

<div class="grid cards" markdown>

-   :material-dna: **Integration**
    ---
    Combines cell-type eQTL summary statistics with bulk-tissue information.

-   :material-earth: **Trans-ancestry**
    ---
    Shares information across populations to improve cell-type eQTL estimation.

-   :material-speedometer: **Efficiency**
    ---
    Optimized numerical kernels using `numba` support large datasets.

</div>

## Getting Started

### Installation

Python 3.10 or newer is required. The repository is developed and tested with
the Python 3.12 reference environment in `environment.yml`.

```bash
git clone https://github.com/lucajiang/traceCB.git
cd traceCB
conda env create -f environment.yml
conda activate py312
```

For a library-only installation, use `pip install -e .` in an existing
supported Python environment.

In a lightweight or custom environment, install `.[tutorial]` to run the local
notebook, or `.[enrichment,figures]` for the manuscript analysis scripts.

### Repository organization

* `src/traceCB/`: installable model implementation.
* `scripts/`: preprocessing, LD-score, GMM, and colocalization entry points.
* `src/preprocess/` and `src/coloc/`: workflow implementations.
* `src/simulation/`: main, supplementary, and chromosome 22 simulations.
* `src/enrichment/`: S-LDSC and pathway-enrichment analyses.
* `src/figures/`: manuscript figure scripts.

### Guides

Explore our documentation to learn how to use traceCB:

* [Path configuration](configuration.md) — machine-specific settings, input layouts, and checks before running.
* [Pipeline workflow](pipeline.md) — input sources, formats, preprocessing, and full-data execution.
* [API reference](api_reference.md) — core model functions.
* [Tutorial](tutorial.md) — local and Google Colab walkthroughs.
* [Simulation guide](https://github.com/lucajiang/traceCB/blob/master/src/simulation/README.md) — manuscript simulation entry points.
* [Enrichment guide](https://github.com/lucajiang/traceCB/blob/master/src/enrichment/README.md) — S-LDSC and pathway analyses.

## Citation

> Jiang, W., Xiao, J. & Cai, M. **traceCB: Trans-ancestry cell-type-specific eQTLs
> mapping by integrating scRNA-seq and bulk data.** *Nat Commun* (2026).
> [https://doi.org/10.1038/s41467-026-79631-1](https://doi.org/10.1038/s41467-026-79631-1)

## Support

For any questions or issues, please contact [wx.jiang@my.cityu.edu.hk](mailto:wx.jiang@my.cityu.edu.hk) or open an issue on GitHub.

<!-- cmd to preview: mkdocs serve -->

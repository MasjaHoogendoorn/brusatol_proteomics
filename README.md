# Proteomics - NS001 brusatol (*Plasmodium falciparum*)

Downstream audit and reanalysis of a ProteoFlux v1.10.4 quantitative proteomics run:
15 samples (WT, A, B; 5 replicates each), 3582 protein groups.

- `analysis/` - the workflow and the authored reports. See `analysis/README.md`.
- `results/` - generated output, not tracked; rebuild with `analysis/run.sh`.
- The two ProteoFlux exports (`*.h5ad`, `*.xlsx`) are primary data, kept on disk but
  not tracked. `results/inventory/provenance.yaml` records their size and settings.

Three phases, each extending the previous one:

1. **Audit** - is the ProteoFlux output internally consistent, and what evidence sits
   behind each statistic.
2. **PCA / missingness** - what actually drives the separation between WT, A and B.
3. **proDA reanalysis** - which differences survive a model that treats missing values
   as unknown rather than imputing them, under two normalisations and with sample 008
   held in and out.

Start with `analysis/reports/PRODA_ASSESSMENT.md` for the current conclusions.

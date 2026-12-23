# rna-fold-qc-bench

RNA fold benchmark, scaling and QC-gate harness

Question: when an RNA structure program is scaled from hand-run to run-on-everything, where does it stop being accurate, what does it cost as length grows, and can a cheap reference-free signal tell you which outputs to trust?

Run: `python3 script.py` (needs `pip install ViennaRNA numpy`). About 2 to 4 minutes on one core. Output: `result.txt`.

Data (in `data/`, public, from the Infernal repository, BSD-3): Rfam seed alignments with structure annotation for tRNA, 5S rRNA, Cobalamin riboswitch, bacterial RNase P, plant SRP, Vault, snR75, and SSU rRNA (comparative structures). One eukaryotic SRP file is excluded automatically because its bracket annotation is inconsistent.

Ground truth: per-sequence structure where available, otherwise the family consensus structure projected onto each sequence (canonical pairs, pseudoknots ignored). A proxy for experimental truth.

Programs: four ViennaRNA 2.8 configurations (Turner 2004 MFE, Andronescu 2007 MFE, Langdon 2018 MFE, Turner MEA). They stand in for whatever predictors a team runs; the harness takes any program that maps a sequence to a structure.

Outputs: accuracy (base-pair F1) by family and program, runtime and projected cost by length bin, and a reference-free QC gate based on ensemble defect.

Caveats: timings vary by machine and run; the 800+ nt bin has only two sequences; the cost projection assumes a price per core-hour set in `script.py`.


## Headline results (see result.txt)
- No single program wins: four different ViennaRNA configurations are best across the seven families (tRNA F1 0.83 with Langdon MFE, plant SRP 0.50 with the same).
- Runtime scales roughly with length^2.2 (MFE) to length^2.4 (partition function), so cost is set by the length distribution, not the sequence count.
- A reference-free ensemble-defect gate (AUC 0.64) is a routing signal, not a verdict: keeping the best 70% lifts mean F1 from 0.544 to 0.578.

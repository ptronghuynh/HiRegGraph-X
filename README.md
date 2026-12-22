# HiRegGraph-X R2

**Hexamer vocabulary size and base composition in promoter–enhancer classification across human and mouse datasets**  
Pham Trong Huynh · Ho Chi Minh City University of Natural Resources and Environment

The review manuscript on GitHub main uses continuous line numbering and double-spaced body text. Compilation requires the LaTeX packages lineno, setspace and needspace. Release v2.1 preserves the original data and predictions. To reproduce the current text from the release, replace manuscript.txt and publish.py in the extracted directory with their counterparts from main before running publish.py.

[Download the versioned data, predictions and checkpoints](https://github.com/ptronghuynh/HiRegGraph-X/releases/tag/v2.1). Verify the archives against SHA256SUMS.txt before extraction. A source checkout already contains S1. Extract S2.zip into the same directory to reproduce the report. For checkpoint replay, extract Checkpoints.zip there and run features.py before verify_models.py. The pretrained backbone weights are external dependencies.

This is an independent reconstruction. The earlier unpublished draft, its audit, historical scores and old graphs are not input to any calculation. The older values cannot be attributed to particular checkpoints. R2 uses SVD instead of skip-gram, fixed graph aggregation instead of the unavailable GraphSAGE implementation, and a separate within-vocabulary logistic teacher instead of foundation-model teachers. All four evaluation sets are new.

## Changes in v2.1

The classifier and stored predictions remain R2. The original block bootstrap indexed tied score groups at their final element. Version 2.1 groups equal scores at their first position and checks weighted AUROC against scikit-learn. The corrected point estimates and intervals replace the earlier bootstrap values. The primary conclusions are unchanged. The primary AUROC sweep, checkpoint weights and fitted states have not been replaced.

Average precision replaces trapezoidal PR area in Table 7. Both remain in metrics.csv. Figure 2 and Figure 9 show sample standard deviations. The model contrasts use paired block intervals conditional on the fitted states. Sensitivity analyses use the same genomic split. The code, reversed sample predictions and tables are in sensitivity/. The checks described below use the supplied predictions. Regenerating the original candidate pools requires the raw project data described separately.

## Verify the release

Download S1.zip and S2.zip from [v2.1](https://github.com/ptronghuynh/HiRegGraph-X/releases/tag/v2.1) into the repository root. From the root, run these commands with Python 3.12 in a clean virtual environment.

~~~sh
python -m pip install -r requirements.txt --extra-index-url https://download.pytorch.org/whl/cpu
python acceptance.py
~~~

The check verifies both SHA-256 digests, recomputes scores and intervals in a temporary directory and compares the tables and LaTeX source with the published files. For the optional upstream preparation script under preprocessing, HIREG_LOCAL specifies the local raw data root on Windows. The packaged cohort is sufficient for the analysis. The archive builder bundle.py is for maintainers with all fitted states, checkpoints and figures available.

## Reproduce the report
Unpack S1 and S2 into the same empty directory. Work there. S1 includes the source windows in cohort order, vocabulary lists, graph diagnostics, per-run results and manuscript generator. S2 contains compressed archives under runs, one file per fitted state. Leave these NPZ files compressed. A separate release archive Checkpoints.zip contains weights for replay. The score audit does not require them. Use Python 3.12 on Windows and the pinned requirements. Use the PyTorch CPU wheel index for torch if necessary.

    python -m pip install -r requirements.txt --extra-index-url https://download.pytorch.org/whl/cpu
    python scores.py
    python intervals.py
    python composition.py
    python matched_ci.py
    python additional.py
    python sensitivity/contrasts.py
    python sensitivity/joint.py
    python publish.py

The full article has 14 main tables, seven appendix tables, nine figures and 11 equations. The final reporting command runs tables.py and exhibits.py. It reads the prediction files in runs/ for the ROC and precision–recall plots. Leave S2 unpacked beside the contents of S1. Tables prefixed paper_ contain displayed values. Analysis CSV files retain additional precision. The equations/ directory contains native Word equation XML. Reusing it does not require Microsoft Office or a converter. To rebuild changed equations on Windows, remove only the corresponding XML in a working copy and supply latex2mathml 3.81.1 and the Microsoft Office MML2OMML stylesheet. The LaTeX equations come directly from publish.py. It rebuilds tables, figures, the manuscript DOCX and main.tex. Keep the Architecture directory beside main.tex. Its editable draw.io source, vector PDF, Word PNG and caption are included in S1. Compile twice with pdflatex or export the Word files to PDF. The file main.pdf is compiled from LaTeX. Manuscript.pdf is exported from Word. Both versions place the exhibits near the relevant text. Cohort sizes in the narrative describe the fixed design. Clinical or experimental efficacy is outside the scope of these classification scores.

## Files and interpretation
Rows in windows.txt.gz and the arrays y, logit, prob and pred in each NPZ use exactly the order of cohort.csv, without the header. Use split to identify evaluated rows. HE, HF, ME and MF denote human ENCODE, human FANTOM5, mouse ENCODE and mouse FANTOM5. Coordinates are zero-based half-open. Human uses hg38 and mouse uses mm10. The positive class is promoter. The other splits are train, val, selector and adapt. Do not count training records in test metrics.

A graph run key combines vocabulary, architecture, seed, alpha and endpoint epoch. lr100_cross_42_0.1_30 is reused directly wherever the full 100-word model at seed 42 appears. Epochs 20, 25 and 30 are the three phases of one trajectory. seq, word, dual, plain, align and cross at epoch 30 are the six matched-length variants. plain uses cross addition throughout without alignment or distillation. align excludes distillation. The word branch still uses a sequence-neighbour average when cross addition is active. The isolated word variant omits that refinement. Changing alpha affects this averaging path, not a recurrent pass. Each vocabulary graph is fixed across initialisations. Graphs.csv gives directed neighbour agreement on the actual train-anchored edges rather than a proxy for a within-target graph.

The suffix LR_0 denotes a deterministic logistic fit, not seed zero in a repeated experiment. The logits of each vocabulary-specific teacher are in the corresponding LR_0 file. CNNs use AdamW at 0.004 and eight epochs. The mean-vector control uses full-count relative frequencies times the same 64-dimensional singular vectors. The phase-2 covariance loss uses no mouse labels. Phase 3 retains it. The intentionally target-informed selector is oracle100. Empty standard deviations correspond to single fits. Scores use sklearn ROC and trapezoidal PR integration. AP is the non-interpolated average precision. Sample SD uses divisor n minus one. Bootstrap intervals condition on the fitted models and observed chromosomes. Composition matching was exploratory. No multiplicity adjustment was applied.

## Fresh run
Use a new working copy so fresh training cannot overwrite the distributed runs. Start from cohort.csv and windows.txt.gz to avoid external downloads. Run features.py, train.py, cnn.py, then the pretrained comparisons below, then collect.py, followed by the reporting commands above. Run verify_models.py to replay graph and CNN checkpoints. The optional cohorts.py rebuilds the cohort from the original project layout using the hashes in qc.json and the source metadata in sources.csv. Its external dependencies are the archived GRCh38 FASTA, PLS and pELS BED files, the human enhancer BED and the three earlier prepared CSV.GZ inputs. These source files are unnecessary for running the released cohort. The FASTA parser assumes 50 bases per LF-terminated line as in the archived UCSC file.

Training timing excludes metric calculations and file writes. For graph and logistic models the forward time is the median of seven calls on all 11,200 test rows with precomputed inputs. CNN timing is the median of three passes in batches of 256. CPU is AMD Ryzen 7 6800H, Windows, three threads. GPU logs give separate elapsed times for all 28,200 rows and peak allocated GPU bytes. They are not comparable to cached CPU timings.

## Pretrained controls
Use a separate Python 3.12 environment. Install gpu_requirements.txt there and cuda_requirements.txt in a subdirectory named cuda_chunk using pip --target cuda_chunk --extra-index-url https://download.pytorch.org/whl/cu128. Fetch only config.json, vocab.txt and pytorch_model.bin from the pinned model revisions in models.csv. Use the directory name in that file. Respect the original model licences. The original pretrained backbone weights are not redistributed. The script uses built-in transformer classes and checks file digests before loading. No remote repository code is required.

    python foundation.py DNA
    python foundation.py NT

Use the CPU environment again for collect.py. The classifiers use frozen final hidden states averaged over non-special tokens. DNABERT-6 uses overlapping words with CLS and SEP. NT uses non-overlapping words, then single bases for the remainder, prefixed with CLS. Partial fine-tuning updates only the final encoder block and a new binary head. AdamW uses rates 0.00001 and 0.001 respectively for one epoch at seed 42, batch 32, automatic mixed precision and gradient scaling. All earlier blocks stay frozen. Inference uses batches of 64 on an NVIDIA RTX 3060 Laptop GPU. Training curves are in DNA_loss.csv and NT_loss.csv. Pretrained comparison results are single fits and may vary on different hardware.


## Citation and display checks
The manuscript source is manuscript.txt. The reporting script assigns citation numbers by first appearance, checks references to all 11 equations, 21 tables and nine figures, and writes the same bibliography to both formats. Reference metadata come from the 28 publisher deposits stored in DOI_audit. DOI_check.csv links each reference to its citing sections. DOI_links.csv records the HTTP redirect returned by the DOI resolver. These records allow offline regeneration with references.py. The article uses the print year where available and the online year for online-only records. The abbreviated author lists and conference names follow the manuscript display style.

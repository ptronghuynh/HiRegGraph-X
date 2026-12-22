# R2 exploratory checks

Keep sensitivity under the R2 directory. Run order_check.py, contrasts.py and joint.py in that order with the original R2 analysis environment. The first step requires the original project source layout used by cohorts.py and the ten fitted R2 checkpoints for 100 and 4,096 words. To recompute the contrast table only, use the supplied reversed.csv and reversed.npz with the R2 sources and S1/S2 predictions.

orders.csv gives the replacement counts for each evaluation order relative to HE ME HF MF. E indicates that ENCODE had first priority within a species and F indicates FANTOM5. All 24 orders reduce to four distinct samples with fixed training, validation, selection and adaptation subsets. The reversed data use F priority for both species. Predicted probabilities are indexed by vocabulary (100, 4096), seed (13, 42, 123, 2024, 3407) and row of reversed.csv. The original and reversed data can be combined by species to reconstruct the remaining two samples.

sensitivity.csv reports 4096 minus 100 AUROC gains, resource contrasts and the mouse minus human interaction. Intervals use 2,000 paired genomic block draws conditional on fixed models. The orders are sensitivity checks on one split, not independent replications.

joint_gc_nonzero.csv uses the original evaluation order. windows_before counts distinct windows participating in at least one same-GC opposite-label pair. windows_nonzero counts windows containing a source-selected top-100 hexamer before pairing. Both models are evaluated on the same retained pairs. This changes evaluation only. All checks are exploratory.

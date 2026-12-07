"""Turn the KOfam nitrate-reductase scores into data/kofam_corrections.tsv (one row per corrected
MAG x module), read by common.mag_module_completeness().

Why. anvi'o (anvi-run-kegg-kofams) annotates a gene with a KO when its HMM score passes the KEGG
threshold, or, below it, by a bitscore heuristic that requires every KO scoring above 0.75 x its
threshold to be the same KO (anvio/metabolism/annotate.py, _apply_heuristic). The picocyanobacterial
NarB scores 1,015-1,019 against the K00367 threshold of 1,040.6, and also scores 924-948 against
K00372 (NasA; 0.75 x threshold = 790), so the heuristic sees two KOs and annotates neither. The
JAAUUE01 NarB is a 1,480-aa fusion whose flavoprotein part passes the K00380 threshold, so the gene
is called K00380 instead. All four genes are full-length NarB homologues by BLASTP against
S. elongatus PCC 7942 NarB (kofam_false_negative_check.tsv).

Rule. A cyanobacterial MAG is given K00367 when its best K00367 score is >= 0.75 x the threshold
and is higher than its K00372 score. With NirA (K00366) above threshold, this completes both steps of
M00531 (pathwise completeness 1.0). No heterotrophic MAG is changed.
"""
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
KO_LIST_THRESHOLDS = {"K00367": 1040.57, "K00372": 1052.83, "K00366": 595.37}   # KOfam ko_list.txt
CYANO = "Cyanobacteriota"

s = pd.read_csv(REPO / "data" / "kofam_nitrate_hmm_scores.tsv", sep="\t")
s["score"] = s.apply(lambda r: r.domain_score if r.KO == "K00372" else r.full_score, axis=1)
best = s.groupby(["mag", "KO"]).score.max().unstack()
phylum = pd.read_csv(REPO / "data" / "mag_quality.tsv", sep="\t").set_index("MAG_name").phylum
mc = pd.read_csv(REPO / "data" / "mag_module_pathwise_completeness.tsv", sep="\t").set_index("module")

rows = []
for mag, r in best.iterrows():
    if phylum.get(mag) != CYANO:
        continue
    narb = r.get("K00367", 0) >= 0.75 * KO_LIST_THRESHOLDS["K00367"] and r.get("K00367", 0) > r.get("K00372", 0)
    nira = r.get("K00366", 0) >= KO_LIST_THRESHOLDS["K00366"]
    if narb and nira and float(mc.loc["M00531", mag]) < 1:
        rows.append(dict(MAG=mag, module="M00531", kofam_completeness=float(mc.loc["M00531", mag]),
                         corrected_completeness=1.0, added_KO="K00367",
                         K00367_score=round(r["K00367"], 1), K00367_threshold=KO_LIST_THRESHOLDS["K00367"],
                         K00372_score=round(r.get("K00372", 0), 1),
                         reason="NarB below KOfam threshold and missed by the anvi'o heuristic; full-length by BLASTP"))
out = pd.DataFrame(rows)
out.to_csv(REPO / "data" / "kofam_corrections.tsv", sep="\t", index=False)
print(out.to_string(index=False))

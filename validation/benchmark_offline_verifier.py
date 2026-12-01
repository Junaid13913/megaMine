import pandas as pd
from megaMine.modules.llm_verify import run_llm_verification

gs = pd.read_excel("validation/gold_standard/GOLD_STANDARD_REVIEW_ME.xlsx", "Annotations")
rel = gs["relation_gold"].astype(str).str.strip().str.lower()
print("relation_gold values:", rel.value_counts(dropna=False).to_dict())
gold = rel.isin({"yes", "y", "true", "1", "direct", "positive", "supported"})

df = pd.DataFrame({"pmid": gs["pmid"], "biomarker": gs["gene_gold"], "drug_primary": gs["drug_gold"],
                   "summary_sentence": gs["sentence"], "cancer_type": gs["cancer_gold"], "year": gs["year"]})
out  = run_llm_verification(df.copy(), model="offline", api_key=None, confidence_threshold=0.0)
conf = pd.to_numeric(out["llm_confidence"], errors="coerce").fillna(0)

rows = []
for t in [0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75]:
    pred = conf >= t
    tp, fp = int((pred & gold).sum()), int((pred & ~gold).sum())
    fn, tn = int((~pred & gold).sum()), int((~pred & ~gold).sum())
    p = tp / (tp + fp) if tp + fp else 0; r = tp / (tp + fn) if tp + fn else 0
    rows.append(dict(threshold=t, TP=tp, FP=fp, FN=fn, TN=tn, precision=round(p, 3),
                     recall=round(r, 3), F1=round(2*p*r/(p+r), 3) if p + r else 0, pass_rate=round(pred.mean(), 3)))
res = pd.DataFrame(rows)
print(res.to_string(index=False))
res.to_excel("validation/offline_verifier_threshold_benchmark.xlsx", index=False)
print("Saved validation/offline_verifier_threshold_benchmark.xlsx")

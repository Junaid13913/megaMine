# megaMine gold standard v2 — annotation guideline

Each row is one **item**: a sentence, plus one gene and one drug that both appear in it.
Judge **only** the gene–drug pair shown in that row. The same sentence may appear
several times with different pairs.

Annotate independently. Do not look at megaMine output, the other annotator's sheet,
or the KEY file. If unsure, choose your best label and explain in `notes`.

## 1. `relation` — is there a therapeutic relation between THIS gene and THIS drug?

**yes** if the text links the gene (its mutation, fusion, amplification, expression or
status) to the drug's effect: response, benefit, sensitivity, resistance, lack of
benefit, or use as a predictive biomarker for that drug.

**no** if the two are merely mentioned together, for example:
- listed side by side ("patients received erlotinib; EGFR status was recorded")
- the drug relates to a *different* gene in the sentence
- background about the gene, the drug and the disease with no link between them
- the gene is a drug *target* named only in a description of the drug class
  ("erlotinib, an EGFR tyrosine kinase inhibitor, …") **with no clinical or
  experimental effect stated** — label `no`; if an effect is stated, label `yes`

Negative findings are still relations: "EGFR wild-type tumours did not benefit from
erlotinib" → `relation = yes`, `evidence_type = efficacy`.

## 2. `relation_scope`
- **stated_in_sentence**: the sentence alone establishes the relation
- **needs_abstract_context**: you only know the relation from other sentences (e.g. the
  sentence says "this mutation" or "the inhibitor")

Fill this only when `relation = yes`.

## 3. `evidence_type` (only when `relation = yes`)
| Label | Use when |
|---|---|
| efficacy | response, benefit, sensitivity, survival, or explicit lack of benefit |
| resistance | the alteration causes or is associated with resistance (primary or acquired) |
| toxicity | the gene predicts adverse effects of the drug |
| biomarker_only | the gene is used to select patients, without an outcome in this sentence |
| background | general statement of a known relation, no new data |
| other | anything else (explain in notes) |

If a sentence reports both efficacy and later resistance, choose **resistance** when
resistance is the sentence's main finding.

## 4. `negated` / `speculative`
- **negated = yes**: the relation is explicitly denied ("was not associated with")
- **speculative = yes**: hedged or hypothesised ("may", "might", "could", "we hypothesise")

## 5. `cancer` (optional)
Cancer type stated or clearly implied for this relation, in plain words (e.g. "NSCLC").

## Process
1. Both annotators label the first 40 items, then meet to compare and refine this guide.
   Record changes here with a date. **Do not change labels on the other items after
   seeing each other's sheets.**
2. Label all remaining items independently.
3. A third person adjudicates disagreements in a new sheet named `Adjudicated`
   (same columns), which `b5_score_gold.py` uses automatically.
4. Report Cohen's κ for each field (b5 computes it). κ ≥ 0.6 is generally treated as
   substantial agreement; below that, refine the guideline and re-annotate.

Changes log:
- v1 (2026-12-01): initial guideline.

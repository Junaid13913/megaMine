"""
Download a study's mutations from the public cBioPortal API and save them as a MAF-style table
(Tumor_Sample_Barcode, Hugo_Symbol, HGVSp_Short, Variant_Classification, t_alt_count, t_ref_count, t_depth).

Usage: python benchmarks/fetch_cbioportal_maf.py brca_cptac_2020 coad_cptac_2019 ... --out /path/to/cptac
"""
import argparse
import json
import sys
import urllib.request
from pathlib import Path

import pandas as pd

API = "https://www.cbioportal.org/api"


def fetch(study: str) -> pd.DataFrame:
    url = (f"{API}/molecular-profiles/{study}_mutations/mutations/fetch"
           f"?projection=DETAILED&pageSize=10000000")
    body = json.dumps({"sampleListId": f"{study}_all"}).encode()
    req = urllib.request.Request(url, data=body, method="POST",
                                 headers={"Content-Type": "application/json", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=600) as r:
        data = json.load(r)
    rows = []
    for m in data:
        pc = m.get("proteinChange") or ""
        alt, ref = m.get("tumorAltCount"), m.get("tumorRefCount")
        rows.append({
            "Tumor_Sample_Barcode": m.get("sampleId"),
            "Hugo_Symbol": (m.get("gene") or {}).get("hugoGeneSymbol"),
            "HGVSp_Short": ("p." + pc) if pc and not pc.startswith("p.") else pc,
            "Variant_Classification": m.get("mutationType"),
            "Chromosome": m.get("chr"), "Start_Position": m.get("startPosition"),
            "Reference_Allele": m.get("referenceAllele"), "Tumor_Seq_Allele2": m.get("variantAllele"),
            "t_alt_count": alt, "t_ref_count": ref,
            "t_depth": (alt + ref) if isinstance(alt, (int, float)) and isinstance(ref, (int, float))
                       and alt >= 0 and ref >= 0 else None,
        })
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("studies", nargs="+")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    for s in a.studies:
        d = Path(a.out) / s
        d.mkdir(parents=True, exist_ok=True)
        try:
            df = fetch(s)
        except Exception as e:
            print(f"❌ {s}: {e}")
            continue
        df.to_csv(d / "data_mutations.txt", sep="\t", index=False)
        print(f"✅ {s}: {len(df):,} mutations, {df.Tumor_Sample_Barcode.nunique()} samples, "
              f"types: {', '.join(df.Variant_Classification.value_counts().index[:4])}")


if __name__ == "__main__":
    sys.exit(main())

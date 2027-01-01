"""Fetch a transcript -> gene map from an Ensembl BioMart archive.

Pinned to an archive host so the mapping does not drift between runs. The
deposit does not record which Ensembl release the Salmon index was built from,
so 02_tximport.py treats the fraction of quantified transcripts that map to a
gene as a QC gate rather than assuming it is 100%.
"""
import urllib.parse
import urllib.request

import pandas as pd

from utils import WORK, ensure_dirs, load_config

QUERY = """<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6">
  <Dataset name="{dataset}" interface="default">
    <Attribute name="ensembl_transcript_id"/>
    <Attribute name="ensembl_gene_id"/>
    <Attribute name="external_gene_name"/>
    <Attribute name="gene_biotype"/>
  </Dataset>
</Query>"""


def main() -> None:
    ensure_dirs()
    cfg = load_config()["annotation"]
    out = WORK / "tx2gene.tsv"
    if out.exists():
        print(f"cached  {out} ({out.stat().st_size:,} bytes)")
        return
    url = cfg["biomart_host"].rstrip("/") + "/biomart/martservice"
    body = urllib.parse.urlencode({"query": QUERY.format(dataset=cfg["dataset"])}).encode()
    print(f"fetch   {url} ({cfg['dataset']})")
    with urllib.request.urlopen(urllib.request.Request(url, data=body), timeout=600) as fh:
        text = fh.read().decode("utf8", "replace")
    if "[success]" not in text.splitlines()[-1].lower() and "Query ERROR" in text:
        raise RuntimeError(f"BioMart refused the query: {text[:400]}")
    out.write_text(text)
    df = pd.read_csv(out, sep="\t", dtype=str)
    print(f"        -> {out}  {len(df):,} rows, {df.ensembl_gene_id.nunique():,} genes")


if __name__ == "__main__":
    main()

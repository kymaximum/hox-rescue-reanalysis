"""Download the GEO supplementary archive and sample metadata.

The archive is a tar of per-sample `.tar.gz` Salmon output directories.
Everything lands in data/ and is never modified afterwards.
"""
import re
import tarfile
import urllib.request
from pathlib import Path

import pandas as pd

from utils import DATA, WORK, ensure_dirs, load_config


def fetch(url: str, dest: Path) -> Path:
    if dest.exists():
        print(f"cached  {dest.name} ({dest.stat().st_size:,} bytes)")
        return dest
    print(f"fetch   {url}")
    urllib.request.urlretrieve(url, dest)
    print(f"        -> {dest} ({dest.stat().st_size:,} bytes)")
    return dest


def parse_title(title: str) -> dict:
    """GEO titles look like 'Somitoid, WT, 1' or 'Somitoid-HOXKO_HOXD4, DOX, 1'."""
    head, mid, rep = [p.strip() for p in title.split(",")]
    if head == "Somitoid":
        clone = {"WT": "WT_parental", "HOXKO_clone1": "clone_A", "HOXKO_clone2": "clone_B"}[mid]
        return dict(genotype="WT" if mid == "WT" else "HOXKO", clone=clone,
                    transgene="none", treatment="none", timepoint_h=120,
                    replicate=int(rep), group=mid)
    transgene = head.split("_")[-1]
    # The paper states the HOXD4/HOXB6/HOXC9 inducible lines were all built in the
    # same HOXKO clone; GEO does not record which, so it is labelled generically.
    return dict(genotype="HOXKO", clone="rescue_parent", transgene=transgene,
                treatment=mid, timepoint_h=144, replicate=int(rep),
                group=f"{transgene}_{mid}")


def main() -> None:
    ensure_dirs()
    cfg = load_config()
    tar_path = fetch(cfg["geo"]["suppl_url"], DATA / f"{cfg['geo']['series']}_RAW.tar")

    outer = WORK / "raw_members"
    if not outer.exists():
        outer.mkdir(parents=True)
        with tarfile.open(tar_path) as t:
            t.extractall(outer, filter="data")

    salmon = WORK / "salmon"
    if not salmon.exists():
        salmon.mkdir(parents=True)
        for gz in sorted(outer.glob("*.tar.gz")):
            gsm = gz.name.split("_")[0]
            dest = salmon / gsm
            dest.mkdir(exist_ok=True)
            with tarfile.open(gz) as t:
                t.extractall(dest, filter="data")
    n = len(list(salmon.glob("*/*/quant.sf")))
    print(f"salmon  {n} quant.sf files")

    text = urllib.request.urlopen(cfg["geo"]["metadata_url"], timeout=90).read().decode("utf8", "replace")
    gsms = re.findall(r"\^SAMPLE = (GSM\d+)", text)
    titles = [t.strip() for t in re.findall(r"!Sample_title = (.+)", text)]
    rows = []
    for gsm, title in zip(gsms, titles):
        quant = sorted((salmon / gsm).glob("*/quant.sf"))
        assert len(quant) == 1, f"{gsm}: expected one quant.sf, found {len(quant)}"
        rows.append(dict(gsm=gsm, title=title,
                         quant_path=str(quant[0].relative_to(WORK)), **parse_title(title)))
    meta = pd.DataFrame(rows).set_index("gsm").sort_index()
    meta["is_rescue_line"] = (meta.transgene != "none").astype(int)
    meta.to_csv(WORK / "sample_sheet.csv")
    print(f"meta    {len(meta)} samples -> {WORK / 'sample_sheet.csv'}")
    print(meta.group.value_counts().sort_index().to_string())


if __name__ == "__main__":
    main()

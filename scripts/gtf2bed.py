#!/usr/bin/env python3
"""Convert a reference GTF to a BED12 transcript annotation.

Port of gtf2bed.py from snakemake-workflows/rna-seq-star-deseq2 (v3.1.1).
Creates a gffutils database and writes one BED12 line per transcript with
the transcript id in the name column.

Fail-closed validation: the GTF must exist, produce at least one transcript
feature and valid 12-column BED12 records; the output is written to a
staging file and moved into place atomically (stale output is cleared first).

Usage: gtf2bed.py <genome.gtf> <annotation.bed> <annotation.db>
"""
import os
import sys

if len(sys.argv) != 4:
    print(
        "Usage: gtf2bed.py <genome.gtf> <annotation.bed> <annotation.db>",
        file=sys.stderr,
    )
    raise SystemExit(2)

gtf = sys.argv[1]
bed_path = sys.argv[2]
db_path = sys.argv[3]

# Clear any stale declared output before validation/computation.
if os.path.exists(bed_path):
    os.remove(bed_path)

if not os.path.isfile(gtf):
    raise FileNotFoundError("GTF input does not exist: {}".format(gtf))
if os.path.getsize(gtf) == 0:
    raise ValueError("GTF input is empty: {}".format(gtf))

for path in (bed_path, db_path):
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)

import gffutils

db = gffutils.create_db(
    gtf,
    dbfn=db_path,
    force=True,
    keep_order=True,
    merge_strategy="merge",
    sort_attribute_values=True,
    disable_infer_genes=True,
    disable_infer_transcripts=True,
)

rows = []
for tx in db.features_of_type("transcript", order_by="start"):
    bed = [s.strip() for s in db.bed12(tx).split("\t")]
    if len(bed) != 12:
        raise ValueError(
            "gffutils produced a non-BED12 record for transcript {}: {} columns".format(
                tx.id, len(bed)
            )
        )
    bed[3] = tx.id
    # gffutils emits '-' strand blocks in transcript order
    # (descending genome coordinates); RSeQC computes introns as
    # (block_i.end, block_{i+1}.start) and dies on negative spans
    # (live: 'Count (-501) must be non-negative' in
    # read_distribution's BED.unionBed3). Sort the blocks in
    # ascending genomic order.
    sizes = [int(x) for x in bed[10].rstrip(",").split(",") if x]
    starts = [int(x) for x in bed[11].rstrip(",").split(",") if x]
    if len(sizes) == 0 or len(sizes) != len(starts):
        raise ValueError(
            "invalid BED12 block sizes/starts for transcript {}: {!r} / {!r}".format(
                tx.id, bed[10], bed[11]
            )
        )
    order = sorted(range(len(starts)), key=lambda i: starts[i])
    bed[10] = ",".join(str(sizes[i]) for i in order) + ","
    bed[11] = ",".join(str(starts[i]) for i in order) + ","
    rows.append("\t".join(bed))

if not rows:
    raise ValueError("GTF contains no transcript features: {}".format(gtf))

tmp = "{}.tmp.{}".format(bed_path, os.getpid())
try:
    with open(tmp, "w") as outfileobj:
        for row in rows:
            outfileobj.write(row + "\n")
    if not os.path.isfile(tmp) or os.path.getsize(tmp) == 0:
        raise ValueError("BED output is empty: {}".format(bed_path))
    os.replace(tmp, bed_path)
except Exception:
    if os.path.exists(tmp):
        os.remove(tmp)
    raise

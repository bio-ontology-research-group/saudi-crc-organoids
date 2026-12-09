#!/usr/bin/env python3
"""Score cumulative ONT SV rescue on one matched SURVIVOR union.

The original implementation replaced each sample's PASS call status with a
new DV threshold after force-genotyping. That changed the call universe and
allowed both the shared count and its denominator to shrink. Here the
original PASS presence from ``SUPP_VEC`` is retained and force-genotyping can
only add presence at a previously private union site:

* organoid after = organoid PASS before OR organoid DV >= 3
* tissue after = tissue PASS before OR tissue DV >= 2

The script reports both symmetric cumulative concordance and a fixed-tissue
recapitulation. The latter asks what fraction of the *original tissue PASS
union sites* is present in the organoid after rescue, so its denominator is
identical before and after.

Usage:
    ont_sv_rescue.py UNION.vcf ORGANOID.regt.vcf TISSUE.regt.vcf PATIENT
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path


ORG_DV = 3
TIS_DV = 2

HEADER = [
    "patient",
    "union",
    "before_organoid_present",
    "before_tissue_present",
    "before_shared",
    "before_organoid_only",
    "before_tissue_only",
    "before_recapitulation",
    "before_jaccard",
    "after_organoid_present",
    "after_tissue_present",
    "after_shared",
    "rescued_in_organoid",
    "rescued_in_tissue",
    "after_recapitulation",
    "after_jaccard",
    "fixed_tissue_shared_after",
    "fixed_tissue_recapitulation_after",
    "organoid_genotyped",
    "tissue_genotyped",
]


@dataclass(frozen=True)
class OriginalPresence:
    organoid: bool
    tissue: bool


VariantKey = tuple[str, str, str, str, str, str, str]


def parse_info(value: str) -> dict[str, str]:
    result = {}
    for item in value.split(";"):
        key, sep, val = item.partition("=")
        if sep:
            result[key] = val
    return result


def variant_key(fields: list[str]) -> VariantKey:
    info = parse_info(fields[7])
    return (
        fields[0],
        fields[1],
        fields[2],
        fields[3],
        fields[4],
        info.get("SVTYPE", ""),
        info.get("END", ""),
    )


def describe(key: VariantKey) -> str:
    chrom, pos, site_id, _ref, _alt, svtype, end = key
    return f"{chrom}:{pos}-{end}:{svtype}:{site_id}"


def load_union(path: Path) -> dict[VariantKey, OriginalPresence]:
    sites = {}
    with path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            key = variant_key(fields)
            if key in sites:
                raise ValueError(f"union contains an exactly duplicated variant: {describe(key)}")
            support = parse_info(fields[7]).get("SUPP_VEC")
            if support not in {"10", "01", "11"}:
                raise ValueError(f"unexpected SUPP_VEC for {describe(key)}: {support}")
            sites[key] = OriginalPresence(support[0] == "1", support[1] == "1")
    if not sites:
        raise ValueError(f"union contains no variants: {path}")
    return sites


def load_dv(path: Path, union_keys: set[VariantKey]) -> dict[VariantKey, int]:
    values = {}
    unexpected = []
    with path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            key = variant_key(fields)
            if key in values:
                raise ValueError(
                    f"force-genotyped VCF contains an exactly duplicated variant: {describe(key)}"
                )
            if key not in union_keys:
                unexpected.append(key)
                continue
            genotype = dict(zip(fields[8].split(":"), fields[9].split(":")))
            try:
                values[key] = int(genotype.get("DV", "0"))
            except ValueError:
                values[key] = 0
    if unexpected:
        example = ", ".join(describe(key) for key in unexpected[:3])
        raise ValueError(
            f"{path} contains {len(unexpected)} IDs absent from the matched union (e.g. {example})"
        )
    return values


def fraction(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def main() -> None:
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)

    union_path, organoid_path, tissue_path = map(Path, sys.argv[1:4])
    patient = sys.argv[4]
    sites = load_union(union_path)
    union_keys = set(sites)
    organoid_dv = load_dv(organoid_path, union_keys)
    tissue_dv = load_dv(tissue_path, union_keys)

    before_organoid = before_tissue = before_shared = 0
    after_organoid = after_tissue = after_shared = 0
    rescued_organoid = rescued_tissue = fixed_tissue_shared_after = 0

    for key, original in sites.items():
        if original.organoid:
            before_organoid += 1
        if original.tissue:
            before_tissue += 1
        if original.organoid and original.tissue:
            before_shared += 1

        organoid_present = original.organoid or organoid_dv.get(key, 0) >= ORG_DV
        tissue_present = original.tissue or tissue_dv.get(key, 0) >= TIS_DV
        if organoid_present:
            after_organoid += 1
        if tissue_present:
            after_tissue += 1
        if organoid_present and tissue_present:
            after_shared += 1
        if not original.organoid and organoid_present:
            rescued_organoid += 1
        if not original.tissue and tissue_present:
            rescued_tissue += 1
        if original.tissue and organoid_present:
            fixed_tissue_shared_after += 1

    union_count = len(sites)
    before_organoid_only = before_organoid - before_shared
    before_tissue_only = before_tissue - before_shared
    before_recap = fraction(before_shared, before_tissue)
    before_jaccard = fraction(before_shared, union_count)
    after_recap = fraction(after_shared, after_tissue)
    after_jaccard = fraction(after_shared, union_count)
    fixed_tissue_recap = fraction(fixed_tissue_shared_after, before_tissue)

    # Cumulative rescue must be monotonic by construction. Keep explicit
    # assertions so future refactors cannot silently recreate the old bug.
    assert after_organoid >= before_organoid
    assert after_tissue >= before_tissue
    assert after_shared >= before_shared
    assert fixed_tissue_shared_after >= before_shared
    assert after_shared == before_shared + rescued_organoid + rescued_tissue

    row = [
        patient,
        union_count,
        before_organoid,
        before_tissue,
        before_shared,
        before_organoid_only,
        before_tissue_only,
        f"{before_recap:.3f}",
        f"{before_jaccard:.3f}",
        after_organoid,
        after_tissue,
        after_shared,
        rescued_organoid,
        rescued_tissue,
        f"{after_recap:.3f}",
        f"{after_jaccard:.3f}",
        fixed_tissue_shared_after,
        f"{fixed_tissue_recap:.3f}",
        len(organoid_dv),
        len(tissue_dv),
    ]
    print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()

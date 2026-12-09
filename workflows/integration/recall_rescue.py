#!/usr/bin/env python3
"""Score cumulative Mutect2 force-call rescue on one fixed variant union.

The original organoid and tissue PASS memberships define the before state.
Force-calling may add a previously private site to the paired sample, but it
must never remove an original PASS presence.  This makes before/after shared
counts directly comparable and prevents a support threshold from silently
changing the call universe.

The two PASS VCFs must be normalized, split to biallelic records, and use the
same CHROM/POS/REF/ALT representation supplied to Mutect2 via ``--alleles``.

Usage::

    recall_rescue.py FORCED.vcf[.gz] ORG_PASS.vcf[.gz] \
        TIS_PASS.vcf[.gz] PATIENT ORGANOID_LABEL TISSUE_LABEL
"""

import gzip
import sys


ALT_MIN, VAF_MIN = 3, 0.03
TIS_ALT_MIN, TIS_VAF_MIN = 2, 0.01
NORM_ALT_MAX, NORM_VAF_MAX = 1, 0.02

HEADER = [
    "patient",
    "organoid",
    "tissue",
    "union_sites",
    "before_org_present",
    "before_tis_present",
    "before_shared",
    "before_org_only",
    "before_tis_only",
    "before_recapitulation",
    "before_jaccard",
    "after_org_present",
    "after_tis_present",
    "after_shared",
    "rescued_in_organoid",
    "rescued_in_tissue",
    "recap_rescued",
    "jaccard_rescued",
    "fixed_tissue_shared_after",
    "fixed_tissue_recap_after",
    "org_with_tis_support",
    "forced_sites",
    "missing_forced_union_sites",
    "ignored_forced_outside_union",
]


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def variant_key(fields, alt):
    return fields[0], int(fields[1]), fields[3], alt


def describe(key):
    return f"{key[0]}:{key[1]}:{key[2]}>{key[3]}"


def load_sites(path):
    sites = set()
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            for alt in fields[4].split(","):
                key = variant_key(fields, alt)
                if key in sites:
                    raise ValueError(f"duplicate normalized PASS variant: {describe(key)}")
                sites.add(key)
    return sites


def sample_role(name):
    lowered = name.lower()
    if "cancerorganoid" in lowered:
        return "org"
    if "cancertissue" in lowered:
        return "tis"
    if "normal" in lowered or "blood" in lowered:
        return "nrm"
    return None


def allele_depth(fields, sample_index, alt_index):
    formats = fields[8].split(":")
    try:
        ad_index = formats.index("AD")
        depths = fields[sample_index].split(":")[ad_index].split(",")
        depths = [int(value) if value not in ("", ".") else 0 for value in depths]
        ref = depths[0] if depths else 0
        alt = depths[alt_index] if alt_index < len(depths) else 0
        total = sum(depths)
        return ref, alt, alt / total if total else 0.0
    except (IndexError, ValueError):
        return 0, 0, 0.0


def load_forced(path, union_sites):
    indices = {}
    evidence = {}
    outside_union = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                columns = line.rstrip("\n").split("\t")
                for index, name in enumerate(columns[9:], start=9):
                    role = sample_role(name)
                    if role:
                        if role in indices:
                            raise ValueError(f"multiple forced-VCF samples have role {role}")
                        indices[role] = index
                continue
            fields = line.rstrip("\n").split("\t")
            for alt_index, alt in enumerate(fields[4].split(","), start=1):
                key = variant_key(fields, alt)
                if key not in union_sites:
                    # Mutect2 can discover additional alleles while reassembling a
                    # forced locus. They are not part of the fixed before/after
                    # universe and must not enter the rescue calculation.
                    outside_union += 1
                    continue
                if key in evidence:
                    raise ValueError(f"forced VCF contains a duplicate allele: {describe(key)}")
                evidence[key] = {
                    role: allele_depth(fields, index, alt_index)
                    for role, index in indices.items()
                }

    missing_roles = {"org", "tis", "nrm"} - set(indices)
    if missing_roles:
        raise ValueError(f"forced VCF is missing sample role(s): {', '.join(sorted(missing_roles))}")
    missing_sites = union_sites - set(evidence)
    return evidence, len(missing_sites), outside_union


def fraction(numerator, denominator):
    return numerator / denominator if denominator else 0.0


def main():
    if len(sys.argv) != 7:
        raise SystemExit(__doc__)

    forced_path, organoid_path, tissue_path, patient, organoid_label, tissue_label = sys.argv[1:]
    before_organoid_sites = load_sites(organoid_path)
    before_tissue_sites = load_sites(tissue_path)
    union_sites = before_organoid_sites | before_tissue_sites
    forced, missing_forced, outside_forced = load_forced(forced_path, union_sites)

    before_organoid = len(before_organoid_sites)
    before_tissue = len(before_tissue_sites)
    before_shared = len(before_organoid_sites & before_tissue_sites)
    before_organoid_only = before_organoid - before_shared
    before_tissue_only = before_tissue - before_shared

    after_organoid = after_tissue = after_shared = 0
    rescued_organoid = rescued_tissue = 0
    fixed_tissue_shared_after = 0
    original_organoid_with_tissue_support = 0

    for key in union_sites:
        values = forced.get(
            key,
            {"org": (0, 0, 0.0), "tis": (0, 0, 0.0), "nrm": (0, 0, 0.0)},
        )
        _, organoid_alt, organoid_vaf = values["org"]
        _, tissue_alt, tissue_vaf = values["tis"]
        _, normal_alt, normal_vaf = values["nrm"]
        normal_clean = normal_alt <= NORM_ALT_MAX and normal_vaf < NORM_VAF_MAX

        original_organoid = key in before_organoid_sites
        original_tissue = key in before_tissue_sites
        organoid_present = original_organoid or (
            normal_clean and organoid_alt >= ALT_MIN and organoid_vaf >= VAF_MIN
        )
        tissue_present = original_tissue or (
            normal_clean and tissue_alt >= TIS_ALT_MIN and tissue_vaf >= TIS_VAF_MIN
        )

        if organoid_present:
            after_organoid += 1
        if tissue_present:
            after_tissue += 1
        if organoid_present and tissue_present:
            after_shared += 1
        if not original_organoid and organoid_present:
            rescued_organoid += 1
        if not original_tissue and tissue_present:
            rescued_tissue += 1
        if original_tissue and organoid_present:
            fixed_tissue_shared_after += 1
        if original_organoid and (original_tissue or (normal_clean and tissue_alt >= 1)):
            original_organoid_with_tissue_support += 1

    union_count = len(union_sites)
    before_recapitulation = fraction(before_shared, before_tissue)
    before_jaccard = fraction(before_shared, union_count)
    after_recapitulation = fraction(after_shared, after_tissue)
    after_jaccard = fraction(after_shared, union_count)
    fixed_tissue_recap = fraction(fixed_tissue_shared_after, before_tissue)
    organoid_support = fraction(original_organoid_with_tissue_support, before_organoid)

    assert after_organoid >= before_organoid
    assert after_tissue >= before_tissue
    assert after_shared >= before_shared
    assert fixed_tissue_shared_after >= before_shared
    assert after_shared == before_shared + rescued_organoid + rescued_tissue

    row = [
        patient,
        organoid_label,
        tissue_label,
        union_count,
        before_organoid,
        before_tissue,
        before_shared,
        before_organoid_only,
        before_tissue_only,
        f"{before_recapitulation:.3f}",
        f"{before_jaccard:.3f}",
        after_organoid,
        after_tissue,
        after_shared,
        rescued_organoid,
        rescued_tissue,
        f"{after_recapitulation:.3f}",
        f"{after_jaccard:.3f}",
        fixed_tissue_shared_after,
        f"{fixed_tissue_recap:.3f}",
        f"{organoid_support:.3f}",
        len(forced),
        missing_forced,
        outside_forced,
    ]
    print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()

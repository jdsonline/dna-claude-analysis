"""
23andMe lists some clinically important variants under its own "i" IDs instead
of the rsID. Each pair below was matched by build 37 position and allele type
against gnomAD v2.1.1.

23andMe reports indels as I/D. For a deletion the reference (healthy) genotype
is II; for an insertion it is DD.
"""

ALTERNATE_IDS = {
    "rs113993960": "i3000001",  # CFTR F508del, chr7:117199646
    "rs113993959": "i4000300",  # CFTR G542X, chr7:117227832
    "rs334": "i3003137",        # HBB HbS, chr11:5248232
    "rs387906309": "i4000391",  # HEXA 1278insTATC, chr15:72638920
    "rs147324677": "i4000393",  # HEXA IVS12+1G>C, chr15:72638575
    "rs76763715": "i4000415",   # GBA N370S, chr1:155205634
    "rs80338939": "i4000434",   # GJB2 35delG, chr13:20763691
    "rs80357914": "i4000377",   # BRCA1 185delAG, chr17:41276045
    "rs80357906": "i4000378",   # BRCA1 5382insC, chr17:41209079
    "rs80359550": "i4000379",   # BRCA2 6174delT, chr13:32914438
    "rs1799963": "i3002432",    # F2 prothrombin G20210A, chr11:46761055
    "rs333": "i3003626",        # CCR5-delta32, chr3:46414947
    "rs61816761": "i4000489",   # FLG R501X, chr1:152285861
    "rs1805009": "i3002507",    # MC1R D294H, chr16:89986546
}


def add_alternate_ids(genome):
    """Make markers stored under a 23andMe internal ID available by rsID."""
    for rsid, internal_id in ALTERNATE_IDS.items():
        if rsid not in genome and internal_id in genome:
            genome[rsid] = genome[internal_id]
    return genome

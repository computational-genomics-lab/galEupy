"""
The structure that both parsers return for a contig, as plain dictionaries:

{'gene':       {gene_id: {'location': [[start, end, strand]],
                          'rna': {rna_id: {'type': 'mRNA', 'location': [[start, end]], 'product': ...,
                                           'exon': {'ID': ..., 'location': [[start, end], ...]},
                                           'cds': {'ID': ..., 'location': [...], 'phase': [one per segment],
                                                   'transl_table': ..., 'partial': ...},
                                           'protein_sequence': ...}},
                          'exon': exons that belong to the gene itself}},
 'pseudogene': the same,
 'repeat_region': {'location': [[start, end, strand], ...]}}
"""


def new_gene(location):
    return {'location': [location], 'rna': {}}


def add_segments(parent_dct, feature, feature_id, locations, phase=0):
    """ Add exon or cds segments. The phase is the number of bases before the first complete codon """
    entry = parent_dct.setdefault(feature, {'ID': None, 'location': []})
    if feature_id:
        entry['ID'] = feature_id
    entry['location'].extend([int(segment[0]), int(segment[-1])] for segment in locations)
    if feature == 'cds':
        entry.setdefault('phase', []).extend([phase] * len(locations))
    return entry


def not_loaded_warning(logger, not_loaded):
    if not_loaded:
        summary = ', '.join(f"{count} {name}" for name, count in sorted(not_loaded.items()))
        logger.warning(f"Features that galEupy doesn't store: {summary}")

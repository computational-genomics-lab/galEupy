from .general_utility import translate, reverse_complement, read_fasta_to_dictionary, product_to_dictionary
from functools import cached_property
from .BioFile import gff_parser
import logging
_logger = logging.getLogger("galEupy.processing_utility")


class AnnotationData:
    def __init__(self, org_config):
        self.org_config = org_config

    @cached_property
    def sequence_dct(self):
        # The names in the GFF file decide which of the possible names of a FASTA sequence is used
        return read_fasta_to_dictionary(self.org_config.fasta, self.gff_dct)

    @cached_property
    def gff_dct(self):
        return gff_parser.ReadGFF3(self.org_config.gff).reader()

    @cached_property
    def product_dct(self):
        if self.org_config.product is not None:
            return product_to_dictionary(self.org_config.product)
        else:
            return None

    def prepare_gal_model(self):
        return ModelGFFDict(self.sequence_dct, self.gff_dct, self.product_dct).create_model_dct()


class ModelGFFDict:
    """
    Adds the sequences of the genes and proteins, and the products, to the features of a parser
    """
    def __init__(self, sequence_dct, gff_dct, product_dct=None):
        self.sequence_dct = sequence_dct
        self.gff_dct = gff_dct
        self.product_dct = product_dct

    def create_model_dct(self):
        for contig_id, sequence in self.sequence_dct.items():
            contig_dct = self.gff_dct.get(contig_id, {})
            for kind in ('gene', 'pseudogene'):
                for gene_dct in contig_dct.get(kind, {}).values():
                    self.process_gene_dict(sequence, gene_dct, is_pseudogene=kind == 'pseudogene')
        return self.gff_dct

    def process_gene_dict(self, sequence, gene_dct, is_pseudogene):
        gene_dct['gene_sequence'], strand = get_gene_sequence(sequence, gene_dct['location'])

        for rna_id, rna_dct in gene_dct['rna'].items():
            if self.product_dct and 'product' not in rna_dct:
                if rna_id in self.product_dct:
                    rna_dct['product'] = self.product_dct[rna_id]

            if 'cds' in rna_dct:
                if is_pseudogene:
                    rna_dct.pop('protein_sequence', None)
                elif 'protein_sequence' not in rna_dct:
                    rna_dct['protein_sequence'] = get_protein_sequence(sequence, rna_dct['cds'], strand)
                if 'exon' not in rna_dct:
                    rna_dct['exon'] = {'ID': rna_dct['cds']['ID'], 'location': rna_dct['cds']['location']}
                if 'location' not in rna_dct:
                    rna_dct['location'] = get_start_end_list(rna_dct['cds']['location'])


def get_protein_sequence(sequence, cds_dct, strand):
    segments = sorted(zip(cds_dct['location'], cds_dct['phase']))
    phase = segments[-1 if strand == '-' else 0][1]
    coding_sequence = merge_cds_list(sequence, cds_dct['location'], strand)[phase:]
    has_start = phase == 0 and not cds_dct.get('partial')
    protein = translate(coding_sequence, cds_dct.get('transl_table'), has_start)
    return protein[:-1] if protein.endswith('_') else protein  # the stop codon isn't part of the protein


def sorted_segments(location_list):
    """
    Return the (start, end) of each segment as numbers, in the order of the sequence. The locations are text, and
    sorted as text "1000" comes before "998".
    """
    return sorted((min(segment), max(segment)) for segment in
                  ([int(location[0]), int(location[-1])] for location in location_list))


def get_start_end_list(location_list):
    segments = sorted_segments(location_list)
    return [[segments[0][0], max(end for start, end in segments)]]


def merge_cds_list(sequence, location_list, strand):
    # locations count from 1 and include both ends
    cds_sequence = ''.join([sequence[start - 1:end] for start, end in sorted_segments(location_list)])
    if strand == '-':
        cds_sequence = reverse_complement(cds_sequence)
    return cds_sequence


def get_gene_sequence(sequence, location_list):
    start_location, end_location, strand = location_list[0]
    return merge_cds_list(sequence, [[start_location, end_location]], strand), strand

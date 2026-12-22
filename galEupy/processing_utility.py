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
        sequence_dct = read_fasta_to_dictionary(self.org_config.fasta)
        return sequence_dct

    @cached_property
    def gff_dct(self):
        gff_obj = gff_parser.ReadGFF3(self.org_config.gff)
        gff_dct = gff_obj.reader()
        return gff_dct

    @cached_property
    def product_dct(self):
        if self.org_config.product is not None:
            blast_dct = product_to_dictionary(self.org_config.product)
            return blast_dct
        else:
            return None

    def prepare_gal_model(self):
        # model_gff_dct = create_gal_model_dct(self.sequence_dct, self.gff_dct, self.product_dct)
        model_gff_obj = ModelGFFDict(self.sequence_dct, self.gff_dct, self.product_dct)
        # print(json.dumps(self.gff_dct, indent=3))
        model_gff_dct = model_gff_obj.create_model_dct()
        return model_gff_dct


class ModelGFFDict:
    def __init__(self, sequence_dct, gff_dct, product_dct={}):
        self.sequence_dct = sequence_dct
        self.gff_dct = gff_dct
        self.product_dct = product_dct
        self.model_dct = gff_dct # this dct is a placehoder for further processing
        self.delete_list = []

    def create_model_dct(self):
        # print(self.gff_dct)
        for contig_id, sequence in self.sequence_dct.items():
            if contig_id in self.gff_dct:
                if 'gene' in self.gff_dct[contig_id]:
                    for gene_id, gene_dct in self.gff_dct[contig_id]['gene'].items():
                        if gene_id is None:
                            self.delete_list.append([contig_id, 'gene', gene_id])
                            continue
                        else:
                            self.process_gene_dict(contig_id, gene_id)

        for del_list in self.delete_list:
            del self.model_dct[del_list[0]][del_list[1]][del_list[2]]

        return self.model_dct
    
    def process_gene_dict(self, contig_id, gene_id):
        gene_dct = self.gff_dct[contig_id]['gene'][gene_id]
        gene_sequence, strand = get_gene_sequence(self.sequence_dct[contig_id], gene_dct['location'])

        # Add gene sequence in the feature dictionary
        self.model_dct[contig_id]['gene'][gene_id]['gene_sequence'] = gene_sequence
       
        # filter rna keys
        rna_keys =  [key_name for key_name in list(gene_dct.keys()) if key_name.endswith('rna')] 
        for rna_type in rna_keys:
            # for each mrna id
            for rna_id, rna_dct in gene_dct[rna_type].items():
                if self.product_dct:
                    product = ""
                    if 'product' not in rna_dct:
                        if rna_id in self.product_dct:
                            product = self.product_dct[rna_id]
                        elif rna_type =="mrna":
                            product = "Hypothetical Protein"

                        self.model_dct[contig_id]['gene'][gene_id][rna_type][rna_id]['product'] = product

                if 'cds' in rna_dct:
                    location_list = rna_dct['cds']['location']
                    if 'protein_sequence' not in rna_dct:
                        merged_cds = merge_cds_list(self.sequence_dct[contig_id], location_list, strand)
                        protein_seq = translate(merged_cds)
                        if protein_seq.endswith('_'):
                            protein_seq = protein_seq[:-1]  # the stop codon isn't part of the protein
                        self.model_dct[contig_id]['gene'][gene_id][rna_type][rna_id]['protein_sequence'] = protein_seq

                if 'exon' not in rna_dct:
                    self.model_dct[contig_id]['gene'][gene_id][rna_type][rna_id]['exon'] = rna_dct['cds']

                if 'location' not in rna_dct:
                    if 'cds' in rna_dct:
                        location_list = rna_dct['cds']['location']
                        location = get_start_end_list(location_list, strand)
                        self.model_dct[contig_id]['gene'][gene_id][rna_type][rna_id]['location'] = location
                    else:
                        self.model_dct[contig_id]['gene'][gene_id][rna_type][rna_id]['location'] = gene_dct['location']


def create_gal_model_dct(sequence_dct, gff_dct, blast_dct={}):
    # this code is going to be deleted. Will be replaced by
    model_dct = gff_dct
    delete_list = []
    for seq_id, sequence in sequence_dct.items():
        if seq_id in gff_dct:
            if 'gene' in gff_dct[seq_id]:
                for gene_id, gene_dct in gff_dct[seq_id]['gene'].items():
                    if gene_id is None:
                        delete_list.append([seq_id, 'gene', gene_id])
                        continue
                    try:
                        gene_sequence, strand = get_gene_sequence(sequence, gene_dct['location'])
                    except (RuntimeError, TypeError, NameError, ValueError):
                        # print(json.dumps(gene_dct['location'], indent=4))
                        print("Warning Check: %s" % gene_id)
                        # print(json.dumps(gene_dct, indent=4))
                        break

                    # Add gene sequence in the feature dictionary
                    model_dct[seq_id]['gene'][gene_id]['gene_sequence'] = gene_sequence

                    if 'mrna' in gene_dct:
                        # for each mrna id
                        for rna_id, rna_dct in gene_dct['mrna'].items():
                            if blast_dct:
                                if 'product' not in rna_dct:
                                    if rna_id in blast_dct:
                                        product = blast_dct[rna_id]
                                    else:
                                        product = "Hypothetical Protein"

                                    model_dct[seq_id]['gene'][gene_id]['mrna'][rna_id]['product'] = product

                            if 'cds' in rna_dct:
                                location_list = rna_dct['cds']['location']
                                if 'protein_sequence' not in rna_dct:

                                    merged_cds = merge_cds_list(sequence, location_list, strand)
                                    protein_seq = translate(merged_cds)
                                    model_dct[seq_id]['gene'][gene_id]['mrna'][rna_id]['protein_sequence'] = protein_seq

                            if 'exon' not in rna_dct:
                                model_dct[seq_id]['gene'][gene_id]['mrna'][rna_id]['exon'] = rna_dct['cds']

                            if 'location' not in rna_dct:
                                if 'cds' in rna_dct:
                                    location_list = rna_dct['cds']['location']
                                    location = get_start_end_list(location_list, strand)
                                    model_dct[seq_id]['gene'][gene_id]['mrna'][rna_id]['location'] = location
                                else:
                                    model_dct[seq_id]['gene'][gene_id]['mrna'][rna_id]['location'] = gene_dct['location']

    for del_list in delete_list:
        del model_dct[del_list[0]][del_list[1]][del_list[2]]
    return model_dct


def sorted_segments(location_list):
    """
    Return the (start, end) of each segment as numbers, in the order of the sequence. The locations are text, and
    sorted as text "1000" comes before "998".
    """
    return sorted((min(segment), max(segment)) for segment in
                  ([int(location[0]), int(location[-1])] for location in location_list))


def get_start_end_list(location_list, strand):
    segments = sorted_segments(location_list)
    return [[segments[0][0], max(end for start, end in segments), strand]]


def merge_cds_list(sequence, location_list, strand):
    # locations count from 1 and include both ends
    cds_sequence = ''.join([sequence[start - 1:end] for start, end in sorted_segments(location_list)])
    if strand == '-':
        cds_sequence = reverse_complement(cds_sequence)
    return cds_sequence


def get_gene_sequence(sequence, location_list):
    start_location, end_location, strand = location_list[0]
    return merge_cds_list(sequence, [[start_location, end_location]], strand), strand


def fix_multiple_splicing_bugs(feature_data_dct):
    level_to_del = []
    for locus_name, locus_dct in feature_data_dct.items():
        for feature_name, feature_dct in locus_dct.items():
            if feature_name == 'gene':
                for gene_id, gene_dct in feature_dct.items():
                    for gene_feature, gene_feature_dct in gene_dct.items():
                        if gene_feature == 'mrna':
                            for feature_id, feature_id_dct in gene_feature_dct.items():
                                if 'cds' not in feature_id_dct:
                                    level_to_del.append((locus_name, feature_name, gene_id, gene_feature, feature_id))

    for lvl1, lvl2, lvl3, lvl4, lvl5 in level_to_del:
        feature_data_dct[lvl1][lvl2][lvl3][lvl4].pop(lvl5, None)

    return feature_data_dct

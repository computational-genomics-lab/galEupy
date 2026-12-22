import logging
# Assuming .dbtable_utility exists in the same package or a relative path
from .dbtable_utility import TableUtility


_logger = logging.getLogger("galEupy.process_tables")

class TableProcessUtility(TableUtility):
    """
    Utility class for processing GFF data and interacting with database tables.
    Inherits from TableUtility.
    """
    def __init__(self, db_dots, upload_dir, organism, taxonomy_id, version):
        """
        Initializes TableProcessUtility, calling the parent constructor.
        """

        super().__init__(db_dots, upload_dir, organism, taxonomy_id, version)

    def process_gff_gene_data(self, scaffold, gene_id, gene_dct, scaffold_na_sequence_id, data_type='gene'):
        """
        Processes a single gene's data from a GFF structure. The data type is 'gene' or 'pseudogene'
        """
        gene_name = self.prefix + gene_id
        gene_data = GeneInfo(gene_name, gene_dct)

        # Process the gene feature itself
        self.na_sequenceimp_gene(
            self.NaSequenceId, scaffold, scaffold_na_sequence_id, gene_data
        )
        gene_na_feature_id = self.add_feature(
            data_type, gene_name, "NULL", [[gene_data.gene_start, gene_data.gene_end]], gene_data.strand
        )
        if 'exon' in gene_dct:
            self.process_segments('exon', gene_dct['exon'], gene_id, gene_data.strand, gene_na_feature_id)

        for rna_id, rna_dct in gene_dct['rna'].items():
            rna_na_feature_id = self.add_feature(
                rna_dct['type'], rna_id, gene_na_feature_id, rna_dct['location'], gene_data.strand
            )
            # A pseudogene has no protein
            if rna_dct['type'] == 'mRNA' and data_type == 'gene':
                annotation = rna_dct.get('product', 'Hypothetical Protein')
                self.gene_instance(self.GeneInstanceId, rna_na_feature_id, annotation)
                self.protein(
                    self.ProteinId, gene_name, annotation, self.GeneInstanceId, rna_dct.get('protein_sequence', "")
                )
                self.GeneInstanceId += 1
                self.ProteinId += 1

            for feature_name in ('cds', 'exon'):
                if feature_name in rna_dct:
                    self.process_segments(feature_name, rna_dct[feature_name], rna_id, gene_data.strand,
                                          rna_na_feature_id)

    def process_segments(self, feature_name, feature_dct, parent_name, strand, parent_na_feature_id):
        """
        Processes the CDS or the exons of a gene or RNA as one feature with a location for each segment
        """
        name = feature_dct['ID'] or f'{feature_name}_for_{parent_name}'
        self.add_feature(feature_name, name, parent_na_feature_id, feature_dct['location'], strand)

    def add_feature(self, data_type, name, parent_na_feature_id, locations, strand, na_sequence_id=None):
        """
        Writes a feature and its locations, and returns its ID
        """
        na_feature_id = self.NaFeatureId
        self.na_featureimp(
            na_feature_id, na_sequence_id or self.NaSequenceId, data_type, name, parent_na_feature_id
        )
        for start, end in locations:
            self.na_location(self.na_location_Id, na_feature_id, start, end, strand)
            self.na_location_Id += 1
        self.NaFeatureId += 1
        return na_feature_id

    def process_repeat_data(self, feature, feature_dct, scaffold_na_sequence_id):
        """
        Processes repeat features. They belong to the scaffold, not to a gene
        """
        for start, end, strand in feature_dct['location']:
            self.add_feature(
                feature, feature, "NULL", [[start, end]], 1 if strand == '-' else 0, scaffold_na_sequence_id
            )


class GeneInfo:
    """
    Simple class to hold basic Gene info (sequence, location, strand).
    """
    def __init__(self, gene_name, gene_dct):
        self.gene_name = gene_name
        self.gene_sequence = gene_dct['gene_sequence']
        self.gene_start, self.gene_end, strand = gene_dct['location'][0]
        # Convert strand representation: 1 for '-' (reverse), 0 for '+' (forward) or other
        self.strand = 1 if strand == '-' else 0

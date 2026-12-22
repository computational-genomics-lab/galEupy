import logging
from pathlib import Path
from .dbtable_utility import TableStatusID
import re
import csv
# from .BioFile.interproscan_parser import ParseInterproResult
from .directory_utility import ProteinAnnotationFiles
from .general_utility import tsv_escape
# import time


# _logger = logging.getLogger("galEupy.protein_annotation_utility")

_logger = logging.getLogger("galEupy.protein_annotation_utility")

class TranscriptMap:
    def __init__(self, db_dots, taxonomy_id, org_version):
        self.db_dots = db_dots
        self.taxonomy_id = taxonomy_id
        self.org_version = org_version
        self._transcript_map_dct = self.build_transcript_map_dct()


    def build_transcript_map_dct(self):
        sql_query = """
SELECT gi.gene_instance_ID, mrna.name AS mrna_name, cds.name AS cds_name,
 p.name AS protein_name FROM nasequenceimp na JOIN nafeatureimp mrna
 ON mrna.na_sequence_ID = na.na_sequence_ID AND
 mrna.feature_type = 'mRNA' JOIN geneinstance gi ON
   gi.na_feature_ID = mrna.na_feature_ID LEFT JOIN nafeatureimp
   cds ON cds.parent_ID = mrna.na_feature_ID AND
   cds.feature_type = 'cds' JOIN protein p ON
     p.gene_instance_ID = gi.gene_instance_ID WHERE
     na.taxon_ID = %s AND na.strain_number = %s

        """

        transcript_name_dct = {}

        for row in self.db_dots.query(sql_query, (self.taxonomy_id, self.org_version)):
            gid = row['gene_instance_ID']

            # 1) map the raw mRNA ID (e.g. XM_… or g1.t1)
            transcript_name_dct[row['mrna_name']] = gid

            # 2) map the CDS accession (NP_… / XP_…)
            #transcript_name_dct[row['cds_name']]  = gid
            cds = row['cds_name']           # e.g. "cds-NP_596862.1"
            if cds:
                transcript_name_dct[cds] = gid
                if cds.startswith('cds-'):
                    transcript_name_dct[cds[len('cds-'):]] = gid

            # 3) map the protein table’s `p.name` too, in case it differs
            transcript_name_dct[row['protein_name']] = gid

            # 4) still support Funannotate‐style aliasing if needed
            for source in (row['mrna_name'], row['protein_name']):
                if self._is_funannotate_name(source):
                    alias = self.modify_transcript_name(source)
                    transcript_name_dct[alias] = gid


        # # Pretty format the dictionary
        # pp = pprint.pformat(transcript_name_dct)

        # # Log the dictionary
        # _logger.info(f"Pretty formatted dictionary:\n{pp}")
        return transcript_name_dct


    @staticmethod
    def _is_funannotate_name(gene_name: str) -> bool:
        # e.g. funannotate mRNA names look like “g1”, “g32”, “g100” etc.
        # or protein names like “something_1234”
        return bool(re.match(r'^[^_]+_\d+$', gene_name))


    @staticmethod
    def modify_transcript_name(gene_name: str) -> str:
        """
        Turn a Funannotate protein name like “XYZ_123” into “123.t1”.
        Leave any other name untouched.
        """
        m = re.match(r'^[^_]+_(\d+)$', gene_name)
        if not m:
            # not Funannotate style → assume it's already an NCBI-style transcript
            return gene_name

        suffix = m.group(1)
        return f"{suffix}.t1"


    def find_transcript_entry(self, transcript_name):
        pid = self._transcript_map_dct.get(transcript_name)
        if pid is None:
            _logger.debug(f"Could not find transcript entry for '{transcript_name}'")
        return pid

class BaseProteinAnnotations(ProteinAnnotationFiles, TableStatusID):
    def __init__(self, db_conn, path_config, org_config, random_str):
        ProteinAnnotationFiles.__init__(self, path_config.upload_dir, random_str)
        TableStatusID.__init__(self, db_conn)
        self.db_conn = db_conn
        self.org_config = org_config
        self.path_config = path_config
        self.random_str = random_str

    @property
    def protein_file(self):
        protein_path = Path(self.path_config.upload_dir).joinpath(self.random_str + '.aa')
        _logger.debug(f"protein_path: {protein_path}")
        return protein_path

    def create_protein_file(self, taxonomy_id, org_version):
        _logger.debug("Creating protein file to store the protein information")

        query = """select nf.feature_type, nf.name, p.description, p.gene_instance_ID, p.sequence from
        nasequenceimp ns, nafeatureimp nf, geneinstance gi, protein p where ns.taxon_ID = %s
        and ns.strain_number = %s and ns.sequence_type_ID = 6 and nf.na_sequence_ID = ns.na_sequence_ID
        and nf.feature_type = 'mRNA' and gi.na_feature_ID = nf.na_feature_ID and
        p.gene_instance_ID = gi.gene_instance_ID"""

        result = self.db_dots.query(query, (taxonomy_id, org_version))
        with open(self.protein_file, 'w') as fh:
            for value in result:
                header_text = f">{value['name']};gi='{value['gene_instance_id']}'\n{value['sequence']}\n"
                fh.write(header_text)

    @property
    def table_status_dct(self):
        table_info_dct = self.get_protein_feature_table_status()
        return table_info_dct

class ProteinAnnotations(BaseProteinAnnotations, TranscriptMap):
    def __init__(self, db_conn, path_config, org_config, random_str, taxonomy_id, org_version):
        BaseProteinAnnotations.__init__(self, db_conn, path_config, org_config, random_str)
        TranscriptMap.__init__(self, db_conn, taxonomy_id, org_version)
        self.taxonomy_id = taxonomy_id  # Ensure these lines are present
        self.org_version = org_version

    def parse_eggnog_result(self, parsed_file):
        _logger.info("Parsing EGGNOG data: Initiated")
        _logger.info(f"taxonomy id is {self.taxonomy_id}")

        eggnog_row_id = self.table_status_dct['protein_instance_feature_ID']
        field_list = ['Description', 'COG_category', 'GOs', 'EC', 'KEGG_ko', 'KEGG_Pathway',
                    'KEGG_Module', 'KEGG_Reaction', 'KEGG_rclass', 'BRITE', 'KEGG_TC', 'PFAMs']

        with open(parsed_file, 'r', encoding='utf-8') as file, open(self.eggnog, 'w', encoding='utf-8') as eggnog_write_fh:
            # eggNOG-mapper doesn't quote, so a quote is part of the text
            reader = csv.reader(file, delimiter='\t', quoting=csv.QUOTE_NONE)
            header_indices = {}
            not_found = 0
            found = 0

            def field(field_name):
                index = header_indices.get(field_name)
                return row[index] if index is not None and index < len(row) else '-'

            for row in reader:
                if not row or row[0].startswith('##'):
                    continue
                if row[0].startswith('#'):
                    header = row
                    header_indices = {name: index for index, name in enumerate(header) if name in field_list}
                    for field_name in field_list:
                        if field_name not in header_indices:
                            _logger.error(f"{field_name} doesn't exist")
                    continue

                if header_indices:
                    protein_instance_id = self.find_transcript_entry(row[0])
                    if protein_instance_id is None:
                        not_found += 1
                        continue
                    found += 1
                    feature_name = "EGGNOG"
                    subclass_dct = {}

                    desc = field('Description')
                    cog_cat = field('COG_category')
                    gos = field('GOs')
                    kegg_ko = field('KEGG_ko')
                    pfams = field('PFAMs')

                    if desc != '-':
                        subclass_dct['COG'] = [desc, cog_cat] + [None] * 10
                    if gos != '-':
                        subclass_dct['GO'] = [None, None, gos] + [None] * 9
                    if kegg_ko != '-':
                        kegg_values = [None if field(key) == '-' else field(key) for key in field_list[3:]]
                        subclass_dct['KEGG'] = [None, None, None] + kegg_values
                    if pfams != '-':
                        subclass_dct['Pfam'] = [None] * 11 + [pfams]

                    for subclass_view, data_list in subclass_dct.items():
                        eggnog_row_id += 1
                        mapping_list = [eggnog_row_id, protein_instance_id, feature_name, subclass_view, self.taxonomy_id, self.org_version]
                        columns_data = mapping_list + data_list
                        eggnog_write_fh.write("\t".join(map(tsv_escape, columns_data)) + '\n')

        if not_found:
            if not found:
                raise ValueError(f"None of the proteins in {parsed_file} are in the database")
            _logger.warning(f"{not_found} proteins of the eggNOG file aren't in the database, so they were left out")
        _logger.info("Parsing EGGNOG data: Complete")


    def upload_eggnog_data(self):

        _logger.info(f"Parsing EGGNOG data: Initiated with taxonomy_id={self.taxonomy_id}, strain_number={self.org_version}")
        _logger.info(f"Uploading EGGNOG data from {self.eggnog}")
        column_list = ['protein_instance_feature_ID', 'protein_instance_ID', 'feature_name', 'subclass_view', 'taxonomy_id', 'strain_number',
                    'domain_name', 'prediction_id', 'go_id',
                    'text1', 'text2', 'text3', 'text4', 'text5', 'text6', 'text7', 'text8', 'text9']

        # Uploading the annotation again replaces it
        self.db_conn.insert("DELETE FROM proteininstancefeature WHERE taxonomy_id = %s AND strain_number = %s "
                            "AND feature_name = 'EGGNOG'", (self.taxonomy_id, self.org_version))
        self.db_conn.load_file('proteininstancefeature', self.eggnog, column_list)

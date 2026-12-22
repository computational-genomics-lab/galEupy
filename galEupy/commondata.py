import io
import logging
import shutil
import tarfile
import urllib.request
from pathlib import Path
from .general_utility import tsv_escape
_logger = logging.getLogger("galEupy.commondata")


def upload_shared_data(db, main_path, download_path):
    shared_data = UploadCommonData(main_path, download_path, db)

    shared_data.upload_genetic_code()
    shared_data.upload_taxonomy_data()
    shared_data.upload_go_evidence()
    shared_data.upload_go_term()
    #shared_data.upload_gram_strain()


class DefaultSharedData:
    def __init__(self, data_path, download_path):
        """
        Class constructor for getting common data directories
        parameters
        ------------
        data_path : Path
            directory of the data files that come with galEupy
        download_path : Path
            directory of the files made by DownloadCommonData
        """

        self.data_path = Path(data_path)

        #gram_strain_file = 'GramStrain.txt'
        # go_term_file = 'go_daily-termdb-tables/term.txt'
        go_term_file = "go_termData.csv"
        go_evidence_file = 'goevidence.out'
        taxonomy_file = 'taxon.out'
        genetic_code_file = 'gene_code.out'

        self.genetic_code_file = Path(download_path).joinpath(genetic_code_file)
        self.taxonomy_file = Path(download_path).joinpath(taxonomy_file)
        self.go_evidence_file = self.data_path.joinpath(go_evidence_file)
        self.go_term_file = self.data_path.joinpath(go_term_file)
        #self.gram_strain_file = self.data_path.joinpath(gram_strain_file)


class UploadCommonData(DefaultSharedData):
    def __init__(self, main_path, download_path, db_shared_resource):
        """
        class constructor for uploading common data
        parameters
        -----------
        main_path: path
            Path for common data directory
        download_path: path
            Path of the downloaded and parsed taxonomy files
        db_shared_resource: Database Object
            database object for the shared data

        """

        DefaultSharedData.__init__(self, main_path, download_path)
        self.db_sres = db_shared_resource

    def load_if_empty(self, table, path, columns=(), **file_format):
        if not self.db_sres.is_empty(table):
            return False
        _logger.debug(f"Upload shared data: {table}")
        with self.db_sres.transaction():
            self.db_sres.load_file(table, path, columns, complete=False, **file_format)
        return True

    def upload_genetic_code(self):
        self.load_if_empty('geneticcode', self.genetic_code_file,
                           ['geneticcode_ID', 'ncbi_geneticcode_ID', 'abbreviation', 'name', 'code', 'starts'])

    def upload_taxonomy_data(self):
        if self.load_if_empty('taxon', self.taxonomy_file,
                              ['ncbi_taxon_ID', 'parent_ID', 'taxon_name', 'taxon_strain', 'rank', 'genetic_code_ID',
                               'mitochondrial_genetic_code_ID']):
            # Organisms are looked up by name. Adding the index after loading is much faster than loading with it.
            self.db_sres.insert("ALTER TABLE taxon ADD INDEX taxon_name (taxon_name)")

    def upload_go_evidence(self):
        self.load_if_empty('goevidencecode', self.go_evidence_file, ['name', 'description', 'modification_date'])

    def upload_go_term(self):
        self.load_if_empty('go_term', self.go_term_file, separator=',', optionally_enclosed=False)

    # def upload_gram_strain(self):
    #     if self.gram_strain_file == 0:
    #         _logger.debug("Upload shared gram strain data")
    #         query = """LOAD DATA LOCAL INFILE '{}' INTO TABLE gramstrain FIELDS TERMINATED BY '\t' OPTIONALLY 
    #             ENCLOSED BY '"' LINES TERMINATED BY '\n'(taxon_ID, strain_type, organism, membrane_type);""".format(
    #             self.gram_strain_file)
    #         self.db_sres.insert(query)


class DownloadCommonData:
    taxonomy_url = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"

    def __init__(self, download_path):
        self.download_path = Path(download_path)

    def download_file(self, url):
        filename = self.download_path.joinpath(Path(url).name)
        _logger.info("Starting to download: {}.".format(url))
        with urllib.request.urlopen(url, timeout=60) as response, open(filename, 'wb') as write_fh:
            shutil.copyfileobj(response, write_fh, 1024 * 1024)
        _logger.info("Download Complete: {}".format(url))
        return filename

    @staticmethod
    def read_dump(tar, name):
        """
        Read the rows of one NCBI .dmp file directly from the archive. Nothing is unpacked, so the paths in the
        archive are never used.
        More info: https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_readme.txt
        """
        with tar.extractfile(name) as dump_fh:
            for line in io.TextIOWrapper(dump_fh, encoding='utf-8'):
                yield line.rstrip('\n')[:-2].split('\t|\t')

    def make_taxon(self, tar, genetic_code_id_dct):
        """
        This script combines data from names.dmp and taxon.dmp from
        genbank and makes into our taxonomy table format.

        The nodes.dmp file does not have proper mitochondrial code
        so just replacing it with 1 for the time being
        """
        names = {}
        for row in self.read_dump(tar, 'names.dmp'):
            if row[3] == 'scientific name':
                names[row[0]] = row[1]

        taxonomy_file = self.download_path.joinpath("taxon.out")
        with open(taxonomy_file, "w", encoding='utf-8') as write_fh:
            for row in self.read_dump(tar, 'nodes.dmp'):
                genetic_code_id = genetic_code_id_dct[row[6]]
                mit_id = genetic_code_id_dct[row[8]]
                write_fh.write(f'{row[0]}\t{row[1]}\t{tsv_escape(names[row[0]])}\t\t{row[2]}\t{genetic_code_id}\t{mit_id}\n')
        return taxonomy_file

    def parse_genetic_code(self, tar):
        """
        Author : Arijit
        Date : 20th Jun 2017
        Description: This script takes genetic code file downloaded from ncbi taxonomy directory
        and parses into sres.GeneticCode table format.
        """
        id_dct = {}
        with open(self.download_path.joinpath("gene_code.out"), "w", encoding='utf-8') as write_fh:
            for i, row in enumerate(self.read_dump(tar, 'gencode.dmp'), 1):
                row += [''] * (5 - len(row))
                id_dct[row[0]] = i
                write_fh.write('\t'.join([str(i)] + row[:5]) + '\n')
        return id_dct

    def download_parse_goterm_and_taxon(self):
        # need to find the go term link
        _logger.info("Starting downloading NCBI taxon data...............")
        filename = self.download_file(self.taxonomy_url)
        with tarfile.open(filename) as tar:
            genetic_code_id_dct = self.parse_genetic_code(tar)
            self.make_taxon(tar, genetic_code_id_dct)

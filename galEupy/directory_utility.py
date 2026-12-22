import atexit
import logging
import os
import shutil
import tempfile
from pathlib import Path
_logger = logging.getLogger("galEupy.directory_utility")


_run_directories = {}


def _is_own_directory(directory):
    # In a directory that belongs to someone else, that user can replace our files before they are loaded
    if not directory.is_dir():
        return False
    return not hasattr(os, 'getuid') or directory.stat().st_uid == os.getuid()


def run_directory(upload_dir):
    """
    Return a private directory for this run's temporary files, inside upload_dir or, if that can't be used, inside
    GALUploadTmp in the working directory. It is deleted when the program ends.
    """
    upload_dir = Path(upload_dir)
    if upload_dir in _run_directories.values():
        return upload_dir
    if upload_dir not in _run_directories:
        parent = upload_dir
        if not _is_own_directory(parent):
            parent = Path("GALUploadTmp")
            parent.mkdir(mode=0o700, exist_ok=True)
        directory = Path(tempfile.mkdtemp(prefix="run_", dir=parent))
        atexit.register(shutil.rmtree, directory, ignore_errors=True)
        _run_directories[upload_dir] = directory
    return _run_directories[upload_dir]


class BaseUploadDirectory:
    def __init__(self, upload_dir):
        """ class constructor sets the directory for this run's temporary files
        parameters
        ---------
        upload_dir: basestring

        """
        self.upload_dir = run_directory(upload_dir)

    @staticmethod
    def create_directory(directory):
        try:
            directory.mkdir(parents=True, exist_ok=True)
        except (FileExistsError, FileNotFoundError) as e:
            raise e


class UploadDirectory(BaseUploadDirectory):
    def __init__(self, upload_dir):
        BaseUploadDirectory.__init__(self, upload_dir)

        self.NaSequenceImp = self.upload_dir.joinpath("nasequenceimp.parsed")
        self.NaFeatureImp = self.upload_dir.joinpath("nafeatureimp.parsed")
        self.NaLocation = self.upload_dir.joinpath("nalocation.parsed")
        self.GeneInstance = self.upload_dir.joinpath("geneinstance.parsed")
        self.Protein = self.upload_dir.joinpath("protein.parsed")

    def protein_feature_directory(self):
        directory_name = "ProteinFeatureData"
        directory_path = self.upload_dir.joinpath(directory_name)
        self.create_directory(directory_path)
        return directory_path

    def blast_feature_directory(self):
        nucleotide_directory_name = "output"
        protein_blast_directory_name = "protein_output"
        nucleotide_directory_path = self.upload_dir.joinpath(nucleotide_directory_name)
        protein_blast_directory_path = self.upload_dir.joinpath(protein_blast_directory_name)
        self.create_directory(nucleotide_directory_path)
        self.create_directory(protein_blast_directory_path)
        return nucleotide_directory_path, protein_blast_directory_path


class GALFileHandler(UploadDirectory):
    def __init__(self, upload_dir):
        UploadDirectory.__init__(self, upload_dir)
        _logger.info('Reset the temporary files')
        self.NaSequenceImp_fh = open(self.NaSequenceImp, 'w', encoding='utf-8')
        self.NaFeatureImp_fh = open(self.NaFeatureImp, 'w', encoding='utf-8')
        self.NALocation_fh = open(self.NaLocation, 'w', encoding='utf-8')
        self.GeneInstance_fh = open(self.GeneInstance, 'w', encoding='utf-8')
        self.Protein_fh = open(self.Protein, 'w', encoding='utf-8')

    def close_files(self):
        """ The files have to be closed, and so written completely, before they are loaded into the database """
        for file_handle in (self.NaSequenceImp_fh, self.NaFeatureImp_fh, self.NALocation_fh, self.GeneInstance_fh,
                            self.Protein_fh):
            file_handle.close()


class ProteinAnnotationFiles(UploadDirectory):
    def __init__(self, upload_path, random_string,  default_dir_name='ProteinFeatureData'):
        UploadDirectory.__init__(self, upload_path)

        self.feature_path = Path(upload_path).joinpath(default_dir_name)
        self.create_directory(self.feature_path)

        # self.PFam = self.feature_path.joinpath("HmmPFam.parsed")
        # self.TmHmm = self.feature_path.joinpath("TmHmm.parsed")
        # self.SignalP = self.feature_path.joinpath("SignalP.parsed")
        self.eggnog = self.feature_path.joinpath("eggnog.parsed")

        # self.PFam_out = self.feature_path.joinpath(f"{random_string}.PFam")
        # self.TmHmm_out = self.feature_path.joinpath(f"{random_string}.TmHmm")
        # self.SignalP_out = self.feature_path.joinpath(f"{random_string}.SignalP")
        self.eggnog_out = self.feature_path.joinpath(f"{random_string}.eggnog")


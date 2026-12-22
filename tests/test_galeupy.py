"""Tests that need no database. Run with: python -m pytest"""
import io
import os
import tarfile

import pymysql
import pytest

from galEupy import config_utility, directory_utility
from galEupy.BioFile.gff_parser import ReadGFF3
from galEupy.commondata import DownloadCommonData
from galEupy.dbconnect import GuardedConnection, quote_identifier
from galEupy.general_utility import (BaseCount, read_fasta_to_dictionary, reverse_complement, translate, tsv_escape)
from galEupy.processing_utility import get_gene_sequence, get_start_end_list, merge_cds_list
from galEupy.taxomony import DotsOrganism, like_prefix


@pytest.mark.parametrize("name", ["x`; DROP TABLE organism", "a.b", "", "x" * 65, "a b"])
def test_unsafe_identifiers_are_refused(name):
    with pytest.raises(ValueError):
        quote_identifier(name)


def test_identifier_is_quoted():
    assert quote_identifier("gal_db-1") == "`gal_db-1`"


class FakePacket:
    def __init__(self, data):
        self.data = data

    def is_load_local_packet(self):
        return self.data[:1] == b"\xfb"

    def get_all_data(self):
        return self.data


def reply(monkeypatch, allowed, *packets):
    """ Read a server's reply to a query with GuardedConnection """
    packets = [FakePacket(data) for data in packets]
    monkeypatch.setattr(pymysql.connections.Connection, "_read_packet", lambda self, *args: packets.pop(0))
    monkeypatch.setattr(pymysql.connections.Connection, "_read_query_result",
                        lambda self, *args: [self._read_packet() for _ in list(packets)])
    connection = GuardedConnection(defer_connect=True)
    connection.allowed_infile = allowed
    return connection._read_query_result()


def test_server_only_gets_the_file_being_loaded(monkeypatch):
    assert reply(monkeypatch, "/tmp/a.parsed", b"\xfb/tmp/a.parsed")
    for allowed in (None, "/tmp/a.parsed"):
        with pytest.raises(pymysql.err.OperationalError, match="/etc/passwd"):
            reply(monkeypatch, allowed, b"\xfb/etc/passwd")


def test_row_starting_with_null_is_not_a_file_request(monkeypatch):
    assert len(reply(monkeypatch, None, b"\x01", b"\xfb")) == 2


class FakeDatabase:
    def __init__(self):
        self.calls = []

    def query_one(self, query, args=None):
        self.calls.append((query, args))


def test_organism_name_is_sent_as_a_parameter():
    database = FakeDatabase()
    name = "Genus sp' OR '1'='1"
    assert DotsOrganism(database, name, "1").taxonomy_id_dots() is None
    query, args = database.calls[0]
    assert name not in query and args == (name, "1")


def test_like_prefix():
    assert like_prefix("a_b%") == r"a\_b\%%"


ORGANISM_INI = """[OrganismDetails]
Organism: {organism}
strain_number: {number}
strain: S1
assembly_version: 1
[SequenceType]
SequenceType: chromosome
[filePath]
FASTA: genomes/a.fna
eggnog: /data/a.annotations
"""


def test_organism_config(tmp_path):
    path = tmp_path / "organism.ini"
    path.write_text(ORGANISM_INI.format(organism="Genus species", number="2"))
    config = config_utility.OrganismConf(path)
    assert config.fasta == tmp_path / "genomes/a.fna"
    assert not config.eggnog.exists()  # an absolute path is a Path too
    for organism, number in (("Genus species", "1 OR 1=1"), ("Genus", "1")):
        path.write_text(ORGANISM_INI.format(organism=organism, number=number))
        with pytest.raises(config_utility.ConfigError):
            config_utility.OrganismConf(path)


def test_database_config(tmp_path, caplog):
    path = tmp_path / "database.ini"
    path.write_text("[dbconnection]\ndb_username: u\ndb_password: 50%off\nhost: h\ndb_name: d\n")
    path.chmod(0o600)
    config = config_utility.DatabaseConf(path)
    assert (config.db_password, config.db_port, config.ssl_ca) == ("50%off", None, None)
    assert not caplog.records
    if os.name == "posix":
        path.chmod(0o644)
        config_utility.DatabaseConf(path)
        assert "chmod 600" in caplog.text
    path.write_text("[dbconnection]\nhost: h\n")
    with pytest.raises(config_utility.ConfigError, match="db_name"):
        config_utility.DatabaseConf(path)


def test_temporary_files_are_private(tmp_path):
    directory = directory_utility.run_directory(tmp_path)
    assert directory.parent == tmp_path
    assert directory_utility.run_directory(tmp_path) == directory_utility.run_directory(directory) == directory
    if os.name == "posix":
        assert directory.stat().st_mode & 0o077 == 0


def test_tsv_escape():
    assert tsv_escape('a\tb\\c\nd') == r'a\tb\\c\nd'
    assert tsv_escape('"quoted" x') == r'\"quoted" x'
    assert tsv_escape(None) == "None"


def test_sequences():
    assert reverse_complement("AACGN") == "NCGTT"
    assert reverse_complement("aacGn") == "nCgtt"
    assert translate("atgAAATAGNN") == "MK_"
    assert translate("NNN") == "X"
    assert translate("") == ""
    assert BaseCount("AaTGNc").print_base_count() == "2\t1\t1\t1\t1"


def test_gene_and_cds_sequences():
    #           1..3 4..6 7..9 10..12
    sequence = "ATG" "ggg" "AAA" "TAG"
    assert get_gene_sequence(sequence, [["1", "12", "+"]]) == (sequence, "+")
    # both ends are included, and 10 comes after 7
    assert merge_cds_list(sequence, [["10", "12"], ["7", "9"], ["1", "3"]], "+") == "ATGAAATAG"
    assert merge_cds_list(reverse_complement(sequence), [["1", "3"], ["4", "6"], ["10", "12"]], "-") == "ATGAAATAG"
    assert get_start_end_list([["998", "999"], ["1000", "1200"]], "+") == [[998, 1200, "+"]]


def test_fasta(tmp_path):
    path = tmp_path / "a.fna"
    path.write_text(">c1, Genus species strain X chromosome 1\nACGT\nAC\n>gi|1|ref|NC_1.1| short\nGG\n>12_c3\nTT\n")
    assert read_fasta_to_dictionary(path) == {"c1": "ACGTAC", "": "GG", "c3": "TT"}


def test_gff(tmp_path):
    path = tmp_path / "a.gff"
    path.write_text("##gff-version 3\n"
                    "c1\tx\tgene\t1\t90\t.\t+\t.\tID=g1\n"
                    "c1\tx\tmRNA\t1\t90\t.\t+\t.\tID=m1;Parent=g1;product=a=b\n"
                    "c1\tx\texon\t1\t40\t.\t+\t.\tID=e1;Parent=m1\n"
                    "c1\tx\tCDS\t1\t40\t.\t+\t0\tID=cds-P1;Parent=m1;protein_id=P1\n"
                    "c1\tx\tCDS\t50\t90\t.\t+\t0\tID=cds-P1;Parent=m1;protein_id=P1\n"
                    "c1\tx\tregion\t1\t90\t.\t+\t.\tID=r1\n\n")
    mrna = ReadGFF3(path).reader()["c1"]["gene"]["g1"]["mrna"]["m1"]
    assert mrna["product"] == "a b"
    assert mrna["cds"] == {"ID": "cds-P1", "protein_id": "P1", "location": [["1", "40"], ["50", "90"]]}
    assert mrna["exon"]["location"] == [["1", "40"]]


def test_taxonomy_is_read_without_unpacking_the_archive(tmp_path):
    files = {
        "gencode.dmp": "0\t|\t\t|\tUnspecified\t|\t\t|\t\t|\n1\t|\t\t|\tStandard\t|\tFF\t|\t-M\t|\n",
        "names.dmp": "1\t|\troot\t|\t\t|\tscientific name\t|\n1\t|\tall\t|\t\t|\tsynonym\t|\n",
        "nodes.dmp": "1\t|\t1\t|\tno rank\t|\t\t|\t8\t|\t0\t|\t1\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n",
        "../evil": "x",
    }
    download = tmp_path / "download"
    download.mkdir()
    with tarfile.open(download / "source.tar.gz", "w:gz") as tar:
        for name, text in files.items():
            info = tarfile.TarInfo(name)
            info.size = len(text)
            tar.addfile(info, io.BytesIO(text.encode()))
    common_data = DownloadCommonData(download)
    common_data.download_file = lambda url: download / "source.tar.gz"
    common_data.download_parse_goterm_and_taxon()
    assert (download / "taxon.out").read_text() == "1\t1\troot\t\tno rank\t2\t1\n"
    assert (download / "gene_code.out").read_text() == "1\t0\t\tUnspecified\t\t\n2\t1\t\tStandard\tFF\t-M\n"
    assert not (tmp_path / "evil").exists()

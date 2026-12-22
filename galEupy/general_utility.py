import re
import random
import datetime
from functools import lru_cache
import logging
_logger = logging.getLogger("galEupy.general_utility")


_COMPLEMENT = str.maketrans('ACGTacgt', 'TGCAtgca')  # lower case is a soft-masked repeat

_CODON_TABLE = {
    'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
    'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
    'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
    'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
    'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
    'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
    'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
    'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
    'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
    'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
    'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
    'TAC': 'Y', 'TAT': 'Y', 'TAA': '_', 'TAG': '_',
    'TGC': 'C', 'TGT': 'C', 'TGA': '_', 'TGG': 'W',
}


def tsv_escape(value):
    """
    Escape a value for a file read by LOAD DATA, so that text from an input file (a tab, a backslash or a leading
    quote in a product name, for example) can't shift or change the columns that follow it.
    """
    value = str(value)
    if '\\' in value or '\t' in value or '\n' in value:
        value = value.replace('\\', '\\\\').replace('\t', '\\t').replace('\n', '\\n')
    if value.startswith('"'):
        value = '\\' + value
    return value


def reverse_complement(sequence):
    return sequence[::-1].translate(_COMPLEMENT)


# How NCBI's other genetic codes differ from the standard one, by the number in a GFF or GenBank "transl_table".
# https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
_CODON_CHANGES = {
    1: {}, 11: {},
    2: {'AGA': '_', 'AGG': '_', 'ATA': 'M', 'TGA': 'W'},
    3: {'ATA': 'M', 'CTT': 'T', 'CTC': 'T', 'CTA': 'T', 'CTG': 'T', 'TGA': 'W'},
    4: {'TGA': 'W'},
    5: {'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W'},
    6: {'TAA': 'Q', 'TAG': 'Q'},
    9: {'AAA': 'N', 'AGA': 'S', 'AGG': 'S', 'TGA': 'W'},
    10: {'TGA': 'C'},
    12: {'CTG': 'S'},
    13: {'AGA': 'G', 'AGG': 'G', 'ATA': 'M', 'TGA': 'W'},
    14: {'AAA': 'N', 'AGA': 'S', 'AGG': 'S', 'TAA': 'Y', 'TGA': 'W'},
    15: {'TAG': 'Q'},
    16: {'TAG': 'L'},
    21: {'AAA': 'N', 'AGA': 'S', 'AGG': 'S', 'ATA': 'M', 'TGA': 'W'},
    22: {'TCA': '_', 'TAG': 'L'},
    23: {'TTA': '_'},
    24: {'AGA': 'S', 'AGG': 'K', 'TGA': 'W'},
    25: {'TGA': 'G'},
    26: {'CTG': 'A'},
}
# Start codons other than ATG, which are translated as M at the start of a complete CDS
_START_CODONS = {
    1: 'TTG CTG', 2: 'ATT ATC ATA GTG', 3: 'ATA GTG', 4: 'TTA TTG CTG ATT ATC ATA GTG', 5: 'TTG ATT ATC ATA GTG',
    9: 'GTG', 11: 'TTG CTG ATT ATC ATA GTG', 12: 'CTG', 13: 'TTG ATA GTG', 21: 'GTG', 23: 'ATT GTG',
    24: 'TTG CTG GTG', 25: 'TTG GTG', 26: 'CTG',
}


@lru_cache(maxsize=None)
def codon_table(transl_table):
    if transl_table not in _CODON_CHANGES:
        raise ValueError(f"The genetic code {transl_table} (transl_table) isn't supported")
    return {**_CODON_TABLE, **_CODON_CHANGES[transl_table]}


def translate(dna_string, transl_table=None, has_start=False):
    """
    Translate a DNA sequence into protein. "_" is a stop codon, and "X" a codon with an unknown base.
    transl_table is the number of the genetic code. has_start says that the sequence begins with a start codon; it is
    only used if the genetic code is given.
    """
    table = codon_table(int(transl_table or 1))
    dna_string = dna_string.upper()
    end = len(dna_string) - (len(dna_string) % 3)
    protein = "".join([table.get(dna_string[i:i + 3], "X") for i in range(0, end, 3)])
    if has_start and transl_table and dna_string[:3] in _START_CODONS.get(int(transl_table), '').split():
        protein = 'M' + protein[1:]
    return protein


def read_fasta_to_dictionary(genome_file, known_names=()):
    """
    this function reads a sequence file in FASTA format and stores
    in a dictionary format for future manipulation. A sequence whose header is e.g. "gi|1|ref|NC_1.1|" or "12_c3" can
    be called NC_1.1 or c3 elsewhere: such a name is used if it is one of the known names.
    """
    dct = {}
    name = None
    lines = []

    with open(genome_file, 'r') as read_fh:
        for line in read_fh:
            line = line.rstrip()
            if line.startswith('>'):
                if name is not None:
                    dct[name] = "".join(lines)
                name = fasta_name(line, known_names)
                if name in dct:
                    raise ValueError(f"{genome_file}: there are two sequences called {name}")
                lines = []
            elif name is not None:
                lines.append(line)
            elif line:
                raise ValueError(f"{genome_file} isn't a FASTA file: it doesn't start with \">\"")
    if name is not None:
        dct[name] = "".join(lines)

    return dct


def fasta_name(header, known_names):
    words = header[1:].split(None, 1)
    if not words:
        raise ValueError("A sequence in the FASTA file has no name")
    name = words[0]
    without_numbers = re.sub(r'(\d+)_', "", name)
    for candidate in (name, name.replace(',', ''), name.strip('|').split('|')[-1], without_numbers,
                      re.sub(r'.*\|', "", without_numbers)):
        if candidate in known_names:
            return candidate
    return name.replace(',', '')


def product_to_dictionary(filename):
    dct = {}
    with open(filename, 'r') as read_fh:
        for line in read_fh:
            line = line.rstrip()
            if line.startswith('#'):
                continue
            tmp = line.split('\t')
            if len(tmp) == 2:
                dct[tmp[0]] = tmp[1]
    return dct


def random_string(length=10):
    valid_letters = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ1234567890'
    return ''.join((random.choice(valid_letters) for i in range(length)))


def get_date():
    i = datetime.datetime.now()
    today = '{}-{}-{}'.format(i.year, i.month, i.day)
    return today


class BaseCount:
    def __init__(self, sequence):
        self.sequence = sequence
        self.A_count = sequence.count('A') + sequence.count('a')
        self.T_count = sequence.count('T') + sequence.count('t')
        self.G_count = sequence.count('G') + sequence.count('g')
        self.C_count = sequence.count('C') + sequence.count('c')

    def length(self):
        return len(self.sequence)

    def other_count(self):
        count = len(self.sequence) - self.A_count - self.T_count - self.G_count - self.C_count
        return count

    def print_base_count(self):
        other_count = self.other_count()
        return '{}\t{}\t{}\t{}\t{}'.format(self.A_count, self.T_count, self.G_count, self.C_count, other_count)

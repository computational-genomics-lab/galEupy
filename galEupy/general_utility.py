import re
import random
import datetime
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


def translate(dna_string):
    # Translate a given DNA sequence into protein
    dna_string = dna_string.upper()
    end = len(dna_string) - (len(dna_string) % 3)
    return "".join([_CODON_TABLE.get(dna_string[i:i + 3], "X") for i in range(0, end, 3)])


def read_fasta_to_dictionary(genome_file):
    """
    this function reads a sequence file in FASTA format and stores
    in a dictionary format for future manipulation
    """
    dct = {}
    id_name = ""
    lines = []
    seen_header = False

    with open(genome_file, 'r') as read_fh:
        for line in read_fh:
            line = line.rstrip()
            if line.startswith('>') and len(line) > 1 and not line[1].isspace():
                if seen_header:
                    dct[id_name] = "".join(lines)
                tokens = line[1:].split(None, 6)
                if len(tokens) >= 6:
                    id_name = tokens[0].replace(',', '')
                else:
                    id_name = re.sub(r'(\d+)_', "", tokens[0])
                    id_name = re.sub(r'.*\|', "", id_name)
                seen_header = True
                lines = []
            else:
                lines.append(line)
    dct[id_name] = "".join(lines)

    return dct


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

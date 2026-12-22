import logging
import re
from collections import Counter
from urllib.parse import unquote
from .gene_model import add_segments, new_gene, not_loaded_warning
_logger = logging.getLogger("galEupy.BioFile.gff_parser")

RNA_TYPES = {'mrna': 'mRNA', 'trna': 'tRNA', 'rrna': 'rRNA'}  # other types are stored as they are written


def contig_name(column):
    """ The contig is the first column of a GFF line, up to a space if it has one """
    match_obj = re.search(r'^(\S+) (.*)', column) if ' ' in column else None
    return match_obj.group(1) if match_obj else column


class ReadGFF3:
    def __init__(self, gff_file):
        self.gff_file = gff_file
        self.dct = {}
        self.genes = {}      # (contig, gene ID): gene
        self.rnas = {}       # (contig, RNA ID): (RNA, gene ID, gene)
        self.not_loaded = Counter()

    def reader(self):
        """
            This function takes gff file as input and return a dictionary of the gff file (see gene_model.py)
        """
        rna_lines, segment_lines = [], []
        with open(self.gff_file, 'r', encoding="utf-8") as read_fh:
            for line in read_fh:
                if line.startswith('#'):
                    continue
                cols = line.rstrip().split('\t')
                if len(cols) < 9:
                    continue

                feature_type = cols[2].lower()
                if feature_type in ('gene', 'pseudogene'):
                    self.process_gene_line(feature_type, cols)
                elif feature_type.endswith(('rna', 'transcript')):
                    rna_lines.append(cols)
                elif feature_type in ('cds', 'exon'):
                    segment_lines.append((feature_type, cols))
                elif feature_type == 'repeat_region':
                    repeats = self.contig(cols).setdefault(feature_type, {'location': []})
                    repeats['location'].append([int(cols[3]), int(cols[4]), cols[6]])
                else:
                    self.not_loaded[cols[2]] += 1

        # A child can come before its parent in the file
        self.process_rna_lines(rna_lines)
        for feature_type, cols in segment_lines:
            self.process_segment_line(feature_type, cols)

        for rna_dct, gene_id, gene_dct in self.rnas.values():
            if 'cds' in rna_dct:
                rna_dct['type'] = 'mRNA'  # AUGUSTUS calls it a transcript
        not_loaded_warning(_logger, self.not_loaded)
        return self.dct

    def contig(self, cols):
        return self.dct.setdefault(contig_name(cols[0]), {'gene': {}, 'pseudogene': {}})

    def process_gene_line(self, feature_type, cols):
        attribute_dct = parse_single_feature_line(cols[8])
        if not attribute_dct:
            gene_id = cols[8]
        elif attribute_dct.get('id'):
            gene_id = attribute_dct['id']
        else:
            raise ValueError(f"Please check your Gff file: this gene has no ID: {cols[8]}")

        if attribute_dct.get('pseudo') == 'true' or 'pseudogene' in attribute_dct:
            feature_type = 'pseudogene'
        # A gene on several lines has the location of the first one
        key = (contig_name(cols[0]), gene_id)
        if key not in self.genes:
            self.genes[key] = new_gene([int(cols[3]), int(cols[4]), cols[6]])
            self.contig(cols)[feature_type][gene_id] = self.genes[key]

    def process_rna_lines(self, rna_lines):
        # An RNA can be made from another one, such as a miRNA from its primary transcript
        while rna_lines:
            waiting = []
            for cols in rna_lines:
                attribute_dct = parse_single_feature_line(cols[8])
                if attribute_dct:
                    rna_id, parents = attribute_dct.get('id'), attribute_dct.get('parent')
                else:
                    rna_id, parents = cols[8], cols[8].split('.')[0]  # AUGUSTUS: "g1.t1"
                if not rna_id or not parents or not self.add_rna(cols, rna_id, parents.split(','), attribute_dct):
                    waiting.append(cols)
            if len(waiting) == len(rna_lines):
                for cols in waiting:
                    self.not_loaded[f"{cols[2]} without a gene"] += 1
                break
            rna_lines = waiting

    def add_rna(self, cols, rna_id, parents, attribute_dct):
        contig = contig_name(cols[0])
        for parent in parents:
            if (contig, parent) in self.genes:
                gene_id, gene_dct = parent, self.genes[contig, parent]
            elif (contig, parent) in self.rnas:
                _, gene_id, gene_dct = self.rnas[contig, parent]
            else:
                continue
            if (contig, rna_id) not in self.rnas:
                rna_dct = {'type': RNA_TYPES.get(cols[2].lower(), cols[2]), 'location': [[int(cols[3]), int(cols[4])]]}
                if attribute_dct.get('product'):
                    rna_dct['product'] = unquote(attribute_dct['product'])
                gene_dct['rna'][rna_id] = rna_dct
                self.rnas[contig, rna_id] = (rna_dct, gene_id, gene_dct)
            return True
        return False

    def process_segment_line(self, feature_type, cols):
        attribute_dct = parse_single_feature_line(cols[8])
        contig = contig_name(cols[0])
        parents = attribute_dct.get('parent') or attribute_dct.get('transcript_id') or ''
        found = False
        for parent in parents.split(','):
            if (contig, parent) in self.rnas:
                parent_dct = self.rnas[contig, parent][0]
            elif (contig, parent) in self.genes:
                parent_dct = self.genes[contig, parent]
                if feature_type == 'cds':
                    parent_dct = self.rna_of_cds(contig, parent, attribute_dct)
            else:
                continue
            found = True

            phase = int(cols[7]) if cols[7] in ('0', '1', '2') else 0
            entry = add_segments(parent_dct, feature_type, attribute_dct.get('id'), [cols[3:5]], phase)
            if feature_type == 'cds':
                entry['transl_table'] = attribute_dct.get('transl_table') or entry.get('transl_table')
                entry['partial'] = entry.get('partial') or attribute_dct.get('partial') == 'true'
        if not found:
            self.not_loaded[f"{cols[2]} without a gene or RNA"] += 1

    def rna_of_cds(self, contig, gene_id, attribute_dct):
        """
        In files of bacteria and organelles, a CDS belongs directly to its gene. Its mRNA gets the name that it has
        in a GenBank file. A gene can have several of them.
        """
        gene_dct = self.genes[contig, gene_id]
        cds_id = attribute_dct.get('id')
        rna_id = f'{gene_id}-mRNA'
        rna_dct = gene_dct['rna'].get(rna_id)
        if rna_dct and rna_dct['cds']['ID'] != cds_id:
            rna_id = f'{gene_id}-mRNA-{cds_id}'
            rna_dct = gene_dct['rna'].get(rna_id)
        if rna_dct is None:
            rna_dct = gene_dct['rna'][rna_id] = {'type': 'mRNA'}
            if attribute_dct.get('product'):
                rna_dct['product'] = unquote(attribute_dct['product'])
        return rna_dct


def parse_single_feature_line(attribute_string):
    attributes = dict()
    for key_value_pair in attribute_string.split(';'):
        if not key_value_pair:
            # empty string due to a trailing ";"
            continue

        if "=" in key_value_pair:
            sub_attributes = key_value_pair.strip().split("=")
            if len(sub_attributes) == 1:
                attributes[sub_attributes[0].lower()] = None
            elif len(sub_attributes) == 2:
                attributes[sub_attributes[0].lower()] = sub_attributes[1]
            else:
                attributes[sub_attributes[0].lower()] = "=".join(sub_attributes[1:])
        elif " " in key_value_pair:
            key_value_pair = key_value_pair.strip()
            key, val = key_value_pair.split(" ", maxsplit=1)
            val = val.strip('"')
            attributes[key.lower()] = val
    return attributes

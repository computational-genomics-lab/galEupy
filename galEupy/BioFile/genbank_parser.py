import logging
import re
import sys
from collections import Counter
from .gene_model import add_segments, new_gene, not_loaded_warning

_logger = logging.getLogger("galEupy.BioFile.genbank_parser")

_NOT_SEQUENCE = str.maketrans('', '', '0123456789 \t\r\n')


def get_data(fp_in):
    """
    Read a GenBank file. Returns the features and the sequences of each record, by its LOCUS name. The features have
    the same structure as those of a GFF file (see gene_model.py).
    """
    feature_dct = {}
    sequence_dct = {}
    not_loaded = Counter()
    name = None
    section = None
    features = []
    sequence = []

    for line in fp_in:
        if isinstance(line, bytes):
            line = line.decode()

        if line.startswith('LOCUS '):
            name = line.split()[1]
            section, features, sequence = 'header', [], []
        elif line.startswith('//'):
            if name is not None:
                feature_dct[name] = RecordFeatures(features, not_loaded).contig_dct
                sequence_dct[name] = ''.join(sequence)
            name, section = None, None
        elif line.startswith('FEATURES '):
            section = 'features'
        elif line.startswith('ORIGIN'):
            section = 'sequence'
        elif section == 'sequence':
            sequence.append(line.translate(_NOT_SEQUENCE))
        elif section == 'features':
            if line[:1].strip():
                section = 'other'
            elif line[5:6].strip():
                features.append((line[5:21].strip(), [line[21:].strip()]))
            elif features:
                features[-1][1].append(line[21:].strip())

    not_loaded_warning(_logger, not_loaded)
    return feature_dct, sequence_dct


class RecordFeatures:
    """
    Builds the genes of one GenBank record
    """
    def __init__(self, features, not_loaded):
        self.contig_dct = {'gene': {}, 'pseudogene': {}}
        self.not_loaded = not_loaded
        self.gene_by_tag = {}   # locus_tag or gene name: (gene feature, gene_id)
        self.used_mrna = set()

        children = []
        gene = None
        for feature_key, lines in features:
            if feature_key == 'gene':
                gene = self.add_gene(*parse_feature(feature_key, lines))
            elif feature_key == 'repeat_region':
                _, location, strand, _ = parse_feature(feature_key, lines)
                start, end = location_span(location)
                self.contig_dct.setdefault(feature_key, {'location': []})['location'].append([start, end, strand])
            elif feature_key == 'CDS' or feature_key.endswith('RNA'):
                children.append((feature_key, gene, parse_feature(feature_key, lines)))
            elif feature_key != 'source':
                self.not_loaded[feature_key] += 1

        # An mRNA can come after its CDS
        for feature_key, gene, feature in children:
            if feature_key != 'CDS':
                self.add_rna(feature_key, gene, *feature)
        for feature_key, gene, feature in children:
            if feature_key == 'CDS':
                self.add_cds(gene, *feature)

    def add_gene(self, qualifiers, location, strand, partial):
        kind = 'pseudogene' if 'pseudo' in qualifiers or 'pseudogene' in qualifiers else 'gene'
        start, end = location_span(location)
        gene_id = get_gene_name(qualifiers) or f"gene_{start}_{end}"
        # Several genes of a genome can have the same name, but not the same locus tag
        if self.is_used(gene_id):
            gene_id = qualifiers.get('locus_tag') or gene_id
        gene_id = unique_name(gene_id, self.is_used)

        gene = (self.contig_dct[kind].setdefault(gene_id, new_gene([start, end, strand])), gene_id)
        for key in ('locus_tag', 'gene'):
            if qualifiers.get(key):
                self.gene_by_tag.setdefault((key, qualifiers[key]), gene)
        return gene

    def is_used(self, gene_id):
        return gene_id in self.contig_dct['gene'] or gene_id in self.contig_dct['pseudogene']

    def find_gene(self, qualifiers, previous_gene):
        for key in ('locus_tag', 'gene'):
            if qualifiers.get(key):
                return self.gene_by_tag.get((key, qualifiers[key]))
        return previous_gene

    def add_rna(self, feature_key, previous_gene, qualifiers, location, strand, partial):
        gene = self.find_gene(qualifiers, previous_gene)
        if gene is None:
            self.not_loaded[f"{feature_key} without a gene"] += 1
            return
        gene_dct, gene_id = gene
        rnas = gene_dct['rna']
        default_name = f'{gene_id}-mRNA' if feature_key == 'mRNA' else gene_id
        rna_id = unique_name(qualifiers.get('transcript_id') or default_name, rnas.__contains__)
        rna_dct = {'type': feature_key, 'location': [list(location_span(location))]}
        if qualifiers.get('product'):
            rna_dct['product'] = qualifiers['product']
        add_segments(rna_dct, 'exon', None, location)
        rnas[rna_id] = rna_dct

    def add_cds(self, previous_gene, qualifiers, location, strand, partial):
        gene = self.find_gene(qualifiers, previous_gene)
        if gene is None:
            self.not_loaded["CDS without a gene"] += 1
            return
        gene_dct, gene_id = gene
        rna_dct = self.find_mrna(gene_dct, qualifiers, location)
        if rna_dct is None:
            rna_dct = {'type': 'mRNA', 'location': [list(location_span(location))]}
            gene_dct['rna'][unique_name(f'{gene_id}-mRNA', gene_dct['rna'].__contains__)] = rna_dct
        self.used_mrna.add(id(rna_dct))

        if qualifiers.get('product'):
            rna_dct.setdefault('product', qualifiers['product'])
        if qualifiers.get('translation'):
            rna_dct['protein_sequence'] = qualifiers['translation']
        # codon_start counts from 1, and applies to the first base of the coding sequence
        phase = int(qualifiers.get('codon_start') or 1) - 1
        add_segments(rna_dct, 'cds', None, location, phase)
        rna_dct['cds'].update(transl_table=qualifiers.get('transl_table'), partial=partial)

    def find_mrna(self, gene_dct, qualifiers, location):
        """
        GenBank files don't say which mRNA a CDS belongs to. It is one with the same introns, and if several have
        them, the one with the same product ("isoform A" of a CDS is "transcript variant A" of its mRNA)
        """
        unused = [rna_dct for rna_dct in gene_dct['rna'].values()
                  if rna_dct['type'] == 'mRNA' and id(rna_dct) not in self.used_mrna]
        candidates = [rna_dct for rna_dct in unused if fits_exons(location, rna_dct['exon']['location'])]
        if not candidates and len(unused) == 1:
            return unused[0]
        product = variant_name(qualifiers.get('product'))
        for rna_dct in candidates:
            if variant_name(rna_dct.get('product')) == product:
                return rna_dct
        return candidates[0] if candidates else None


def fits_exons(cds_location, exon_location):
    """ True if the CDS lies in the exons and has the same introns, from its start to its end """
    cds = sorted([int(segment[0]), int(segment[-1])] for segment in cds_location)
    exons = sorted([int(segment[0]), int(segment[-1])] for segment in exon_location)
    start, end = cds[0][0], cds[-1][1]
    overlapping = [[max(start, exon[0]), min(end, exon[1])] for exon in exons if exon[0] <= end and exon[1] >= start]
    return overlapping == cds


def variant_name(product):
    return re.sub(r'\b(isoform|transcript variant|variant)\b', 'variant', product or '').replace(',', '')


def unique_name(name, is_used):
    unique, number = name, 1
    while is_used(unique):
        number += 1
        unique = f'{name}-{number}'
    return unique


def parse_feature(feature_key, lines):
    """ Return the qualifiers, location, strand and whether an end of the feature is missing """
    _, location_text, qualifiers = process_single_feature_data(feature_key, lines)
    location, strand = parse_location(location_text)
    return transform_qualifier_dct(qualifiers), location, strand, '<' in location_text or '>' in location_text


def location_span(location):
    numbers = [int(number) for segment in location for number in segment]
    return min(numbers), max(numbers)


def get_gene_name(dct):
    return dct.get('gene') or dct.get('locus_tag')


def transform_qualifier_dct(feature_qualifier):
    qualifier_dct = {}

    for data in feature_qualifier:
        if len(data) == 2:
            data = list(data)
            if data[0] == 'product':
                data[1] = data[1].replace('\n', ' ')
            elif data[1] is not None:
                data[1] = data[1].replace('\n', '')
            qualifier_dct[data[0]] = data[1]
    return qualifier_dct


def process_single_feature_data(feature_key, data_array):
    iterator = (x for x in data_array if x)
    try:
        line = next(iterator)

        feature_location = line.strip()
        while feature_location[-1:] == ",":
            line = next(iterator)
            feature_location += line.strip()
        if feature_location.count("(") > feature_location.count(")"):
            while feature_location[-1:] == "," or feature_location.count("(") > feature_location.count(")"):
                line = next(iterator)
                feature_location += line.strip()
        qualifiers = []
        for line_number, line in enumerate(iterator):
            if line_number == 0 and line.startswith(")"):
                feature_location += line.strip()
            elif line[0] == "/":
                i = line.find("=")
                key = line[1:i]
                value = line[i + 1:]
                if i == -1:
                    key = line[1:]
                    qualifiers.append((key, None))
                elif not value:
                    qualifiers.append((key, ""))
                elif value == '"':
                    qualifiers.append((key, value))
                elif value[0] == '"':
                    value_list = [value]
                    while value_list[-1][-1] != '"':
                        value_list.append(next(iterator))
                    value = '\n'.join(value_list)
                    value = re.sub('"', '', value)
                    qualifiers.append((key, value))
                else:
                    qualifiers.append((key, value))
            else:
                assert len(qualifiers) > 0
                assert key == qualifiers[-1][0]
                if qualifiers[-1][1] is None:
                    raise StopIteration
                qualifiers[-1] = (key, qualifiers[-1][1] + "\n" + line)

        return feature_key, feature_location, qualifiers

    except StopIteration:
        raise ValueError("Problem with '%s' feature:\n%s" % (feature_key, "\n".join(data_array)))


def parse_location(location):
    """
    Return the segments of a location such as "complement(join(1..50,70..>90))", and its strand
    """
    strand = '-' if 'complement' in location else '+'
    segments = re.sub(r'[^0-9.,]', '', location).split(',')
    return [segment.split('..') for segment in segments if segment], strand


def open_input_file(input_filename):
    try:
        _logger.debug("Genbank file: {}".format(input_filename))
        fp_in = open(input_filename, "rb")
    except IOError as e:
        _logger.error("Genbank file: {}".format(input_filename))
        _logger.error("I/O error({0}): {1}".format(e.errno, e.strerror))
        sys.exit(1)
    except ValueError:
        _logger.error("Could not convert data to an integer.")
        sys.exit(1)
    except:
        _logger.error("Unexpected error:", sys.exc_info()[0])
        raise
    return fp_in

import re
from collections import defaultdict, OrderedDict
from functools import cached_property
import logging
_logger = logging.getLogger("galEupy.BioFile.gff_parser")


def contig_name(column):
    """ The contig is the first column of a GFF line, up to a space if it has one """
    match_obj = re.search(r'^(\S+) (.*)', column) if ' ' in column else None
    return match_obj.group(1) if match_obj else column


def dct_structure():
    return defaultdict(dct_structure)


class ReadGFF3:
    def __init__(self, gff_file):
        self.gff_file = gff_file
        self.pseudo_gene_id_dct = dct_structure()

    def reader(self):
        """
            This function takes gff file as input and return a dictionary of the gff file
        """
        dct = dct_structure()
        gene_id_dct = dct_structure()
        
        with open(self.gff_file, 'r', encoding="utf-8") as read_fh:
            for line in read_fh:
                if line.startswith('#'):
                    continue
                cols = line.rstrip().split('\t')
                if len(cols) < 9:
                    continue

                feature_type = cols[2].lower()
                if feature_type in ('gene', 'pseudogene'):
                    dct = self.process_gene_line(dct, cols)
                elif feature_type in ('mrna', 'rrna', 'trna'):
                    dct, gene_id_dct = self.process_rna_features(dct, cols, gene_id_dct)
                elif feature_type == 'transcript':
                    dct, gene_id_dct = self.process_augustus_transcript_line(dct, cols, gene_id_dct)
                elif feature_type == 'cds':
                    self.process_cds_line(dct, cols, gene_id_dct)
                elif feature_type == 'exon':
                    self.process_exon_line(dct, cols, gene_id_dct)

        return dct

    def process_cds_line(self, dct, cols, gene_id_dct):
        gff_line_obj = ParseGffLine(cols)
        source = contig_name(cols[0])
        super_parent_id, parent_id = gff_line_obj.get_super_parent_id(gene_id_dct, source)
        attribute_dct = gff_line_obj.attribute_dct  # Get parsed attributes

        # Extract CDS-specific attributes
        cds_id = attribute_dct.get('id', None)
        protein_id = attribute_dct.get('protein_id', None)

        location_list = [cols[3], cols[4]]

        # Determine the correct gene type (pseudogene or regular gene)
        gene_type = 'pseudogene' if super_parent_id in dct[source]['pseudogene'] else 'gene'

        # Access the mRNA entry, creating 'cds' and 'location' if necessary
        mrna_entry = dct[source][gene_type][super_parent_id]['mrna'][parent_id]

        #Initialise cds entry if missing
        if 'cds' not in mrna_entry:
            mrna_entry['cds'] = {
                'ID': cds_id,
                'protein_id': protein_id,
                'location': []}

        else :
            mrna_entry['cds']['ID'] = cds_id or mrna_entry['cds'].get('ID')
            mrna_entry['cds']['protein_id'] = protein_id or mrna_entry['cds'].get('protein_id')

        # Append the CDS location
        #try: NO MORE TRY
        mrna_entry['cds']['location'].append(location_list)
        # except AttributeError:
        #     # In case 'location' exists but isn't a list
        #     mrna_entry['cds']['location'] = [location_list]

    def process_exon_line(self, dct, cols, gene_id_dct):
        gff_line_obj = ParseGffLine(cols)
        source = contig_name(cols[0])
        super_parent_id, parent_id = gff_line_obj.get_super_parent_id(gene_id_dct, source)
        attribute_dct = gff_line_obj.attribute_dct  # Get parsed attributes

        # Extract exon-specific attributes
        exon_id = attribute_dct.get('id', None)
        protein_id = None  # Exons don't directly have protein_id, but we can get it from the parent mRNA

        location_str = [cols[3], cols[4]]

        if super_parent_id is not None and parent_id is not None:
            rna_type = gff_line_obj.id_to_rna_type(gene_id_dct, source, parent_id)

            # Determine gene type (pseudogene or regular)
            gene_type = 'pseudogene' if super_parent_id in self.pseudo_gene_id_dct else 'gene'

            # Access the mRNA entry
            mrna_entry = dct[source][gene_type][super_parent_id][rna_type][parent_id]

            # Initialize exon entry if missing
            if 'exon' not in mrna_entry:
                mrna_entry['exon'] = {
                    'ID': exon_id,
                    'protein_id': mrna_entry.get('product', None),  # Optional: Inherit protein_id from mRNA
                    'location': []
                }
            else:
                # Update fields if they were missing
                mrna_entry['exon']['ID'] = exon_id or mrna_entry['exon'].get('ID')

            # Append location
            mrna_entry['exon']['location'].append(location_str)

    def process_gene_line(self, dct, cols):
        attribute_dct = parse_single_feature_line(cols[8])

        gff_attribute = GffAttribute()
        if not attribute_dct:
            gene_id = cols[8]
        elif gff_attribute.id in attribute_dct:
            gene_id = attribute_dct[gff_attribute.id]
        else:
            raise Exception('Please check your Gff file')

        source = contig_name(cols[0])

        gene_feature = "gene"
        if cols[2].lower() in ['pseudogene']:
            gene_feature = 'pseudogene'
            self.pseudo_gene_id_dct[gene_id] = gene_feature
            
        location_str = [cols[3], cols[4], cols[6]]
        try:
            dct[source][gene_feature][gene_id]['location'].append(location_str)
        except AttributeError:
            dct[source][gene_feature][gene_id]['location'] = [location_str]

        return dct

    def process_rna_features(self, dct, cols, gene_id_dct):
        contig = cols[0]
        rna_type = cols[2].lower()

        attribute_dct = parse_single_feature_line(cols[8])

        gff_attribute = GffAttribute()
        rna_id = None
        if gff_attribute.id in attribute_dct:
            rna_id = attribute_dct[gff_attribute.id]

        if gff_attribute.parent in attribute_dct and rna_id:
            gene_id = attribute_dct[gff_attribute.parent]
            gene_id_dct[contig][rna_id] = {'ID': gene_id, 'FeatureType':rna_type}

            location_str = [cols[3], cols[4], cols[6]]
            if gene_id in self.pseudo_gene_id_dct:
                try:
                    dct[contig]['pseudogene'][gene_id][rna_type][rna_id]['location'].append(location_str)
                except AttributeError:
                    dct[contig]['pseudogene'][gene_id][rna_type][rna_id]['location'] = [location_str]
                if gff_attribute.product in attribute_dct:
                    dct[contig]['pseudogene'][gene_id][rna_type][rna_id]['product'] = attribute_dct[gff_attribute.product]
            else:
                try:
                    dct[contig]['gene'][gene_id][rna_type][rna_id]['location'].append(location_str)
                except AttributeError:
                    dct[contig]['gene'][gene_id][rna_type][rna_id]['location'] = [location_str]

                    if gff_attribute.product in attribute_dct:
                        dct[contig]['gene'][gene_id][rna_type][rna_id]['product'] = attribute_dct[gff_attribute.product]
        return dct, gene_id_dct
    
    def process_augustus_transcript_line(self, dct, tmp, gene_id_dct):
        attribute_dct = parse_single_feature_line(tmp[8])
        source = tmp[0]
        if not attribute_dct:
            arr = tmp[8].split('.')
            gene_id = arr[0]
            rna_id = tmp[8]
            gene_id_dct[source][tmp[8]] = arr[0]
            try:
                dct[source]['gene'][gene_id]['mrna'][rna_id]['location'].append([tmp[3], tmp[4]])
            except AttributeError:
                dct[source]['gene'][gene_id]['mrna'][rna_id]['location'] = [[tmp[3], tmp[4]]]
        else:
            dct, gene_id_dct = self.process_rna_features(dct, tmp, gene_id_dct)

        return dct, gene_id_dct

    
class GffAttribute:
    product = 'product'
    id = 'id'
    parent = 'parent'


class ParseGffLine:
    def __init__(self, gff_line):
        self.line_cols = gff_line

    @cached_property
    def attribute_dct(self):
        return parse_single_feature_line(self.line_cols[8])

    def get_super_parent_id(self, gene_id_dct, contig):
        """If its exon: 
            parent is rna
            superparent is gene 
        """
        attribute_dct = self.attribute_dct

        super_parent_id, parent_id = None, None
        if 'parent' in attribute_dct:
            parent_id = attribute_dct['parent']
            if parent_id in gene_id_dct[contig]:
                super_parent_id = gene_id_dct[contig][parent_id]['ID']
        elif 'transcript_id' in attribute_dct:
            parent_id = attribute_dct['transcript_id']
            super_parent_id = attribute_dct['gene_id']

        return super_parent_id, parent_id

    def id_to_rna_type(self, gene_id_dct, contig, rna_id):
        
        rna_type = gene_id_dct[contig][rna_id]['FeatureType']
        return rna_type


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
                attributes[sub_attributes[0].lower()] = " ".join(sub_attributes[1:])
        elif " " in key_value_pair:
            key_value_pair = key_value_pair.strip()
            key, val = key_value_pair.split(" ", maxsplit=1)
            val = val.strip('"')
            attributes[key.lower()] = val
    return attributes


def make_custom_order(dct):
    sort_order = ['gene', 'mrna', 'cds', 'exon']

    all_sites_ordered = OrderedDict(OrderedDict(sorted(dct.items(), key=lambda i: sort_order.index(i[0]))))
    return all_sites_ordered


def make_custom_sort(orders):
    orders = [{k: -i for (i, k) in enumerate(reversed(order), 1)} for order in orders]

    def process(stuff):
        if isinstance(stuff, dict):
            l = [(k, process(v)) for (k, v) in stuff.items()]
            keys = set(stuff)
            for order in orders:
                if keys.issuperset(order):
                    return OrderedDict(sorted(l, key=lambda x: order.get(x[0], 0)))
            return OrderedDict(sorted(l))
        if isinstance(stuff, list):
            return [process(x) for x in stuff]
        return stuff
    return process

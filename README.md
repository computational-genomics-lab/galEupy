# galEupy  
**Genomic Analysis and Loading (GAL) Module**  
*A Python tool for batch processing and managing genomic data in MySQL databases*

> **galEupy is a legacy tool.** It is kept for the databases and portals that already use it, and gets corrections
> only. For new work, use its successor, [cgload](https://github.com/computational-genomics-lab/cgload): it needs no
> database server, checks that every feature of a file reached the database, and has a genome portal built in.


## Table of Contents
1. [Installation](#installation)
2. [Configuration](#configuration)
3. [Basic Usage](#basic-usage)
4. [Batch Upload Pipeline](#batch-upload-pipeline)
5. [Upgrading from 1.0](#upgrading)
6. [Test Dataset](#test-dataset)
7. [Web Application Setup](#web-application-setup)
8. [Troubleshooting](#troubleshooting)
9. [Known limitations](#known-limitations)

## Installation <a name="installation"></a>

### Latest Development Version
```bash
git clone https://github.com/computational-genomics-lab/galEupy.git
cd galEupy
pip install .
```
### Verify Installation
```bash
galEupy --help
```
## Configuration <a name="configuration"></a>

### Database Configuration (database.ini)

Use a MySQL account that can only change galEupy's database, not `root`. An administrator creates it once,
and allows `LOAD DATA LOCAL`, which galEupy loads its files with:
```sql
CREATE USER 'galeupy'@'localhost' IDENTIFIED BY 'your_password';
GRANT ALL ON gal_db.* TO 'galeupy'@'localhost';
SET PERSIST local_infile = 1;   -- MySQL 8; on older versions set it in my.cnf
```

Create/modify database.ini with MySQL credentials:
```bash
[dbconnection]
db_username = galeupy
db_password = your_password
host = localhost
db_name = gal_db
# ssl_ca = /path/to/ca.pem   # for a server on another machine: encrypts the connection and checks the server
```
The file holds a password, so run `chmod 600 database.ini` and don't commit it.
### Organism Configuration Template (organism_config_format.ini)
Template for organism uploads:
```bash
[OrganismDetails]
Organism = Genus_species
strain_number = 1

[SequenceType]
SequenceType = chromosome
scaffold_prefix = 

[filePath]
FASTA = path/to/genomes/Org_strain.fna
GFF = path/to/genomes/Org_strain.gff3
eggnog = path/to/genomes/Org_strain.emapper.annotations
```

## Basic Usage <a name="basic-usage"></a>
Use the CLI with -db flag to specify configuration:

| Command | Description |
| -------- | ------- |
| galEupy -db database.ini -org organism_config_format.ini -v d -upload all |Upload Genomic Data|
|galEupy -db database.ini -info	|Check database status|
|galEupy -db database.ini -remove_org	-org organism.ini|Remove specific organism|
|galEupy -db database.ini -remove_db	|WARNING: Wipe entire database|
|galEupy -db database.ini -upgrade_db	|Bring a database made by galEupy 1.0 up to date|

An organism is stored completely or not at all: if an upload fails, galEupy says why, exits with status 1 and
leaves the database as it was, so you can run it again. Uploads into the same database take turns.

An upload also fails if the database skips a row or shortens a value, or if a sequence that has genes in the GFF file
is missing from the FASTA file. Feature types that galEupy doesn't store are listed in a warning.

## Batch upload pipeline <a name="batch-upload-pipeline"></a>
### Automated pipeline
Use the included script for bulk uploads:
```bash
bash upload_genomes_pipeline.sh
```
### FASTA File Requirements
#### 1. FASTA file Header Structure Requirements
**Required Format:** Each FASTA file **must** contain headers with the following structure: 
``` fasta
>ID Genus species [strain <identifier>] [additional information]
```

**Parsing Rules**

| Field | Content | Extraction Method |
|------------|-------|----------|
| 1 |	Sequence ID	| Mandatory |
| 2-3	| Organism (Genus species)	| Mandatory (fields 2 and 3) |
| 4+	| Strain	| strain <value> OR field 4 |

 **Valid Examples**

 1. With explicit strain:
```fasta
>NC_003424.3 Phytophthora melonis strain CJ26 chromosome 1
```
   - Organism: *Phytophthora melonis*
   - Strain: CJ26

 2. Without "strain" keyword :
   ```fasta
   >NZ_CP015450.1 Bacillus subtilis 168 complete genome
   ```
   - Organism: *Bacillus subtilis*
   - Strain: 168

**Invalid Examples**
```fasta
>NG_045678 Saccharomyces (missing species)
>LT962581.1 Fusarium scaffold_5 (missing strain)
```
**⚠️ Error Message for Malformed Files:** 
```bash
"Invalid FASTA file format in [filename]: Header does not match expected formats; skipping."
```

#### 2. File Naming Convention
**Pattern:** `<3-letter genus><3-letter species>_<strain>.fna`  
**Example:** `Schpom_972h-.fna` (For *Schizosaccharomyces pombe* strain 972h-)

| Component  | Format          | Extraction Rule                |
|------------|-----------------|---------------------------------|
| Genus      | First 3 letters | First 3 characters of filename |
| Species    | Next 3 letters  | Characters 4-6 of filename     |
| Strain     | Alphanumeric    | After underscore (_)           |

#### Some features of the web application (the genic region visualisation portion) will be non-functional if this naming convention is not followed. 


## Upgrading from 1.0 <a name="upgrading"></a>
Version 1.0 stored wrong data, so organisms loaded with it have to be loaded again:

| Loaded from | What was wrong |
|---|---|
| GFF | Most protein sequences: exons joined in the wrong order, the last base of genes and exons missing, the reading frame of incomplete genes ignored. Exons of tRNA and rRNA, pseudogenes, and genes of bacteria whose CDS belongs directly to the gene were missing |
| GenBank | tRNA, rRNA, repeat regions and genes with the same name as another one were missing. Pseudogenes were stored as genes with a protein |
| both | CDS segments also stored as positions of the mRNA. GO term lists cut at 100 characters. eggNOG annotation of a gene with several transcripts all on one of them |

1. Back up the database, and install this version: `git pull && pip install .`
2. Upgrade the database once: `galEupy -db database.ini -upgrade_db`. This widens columns, adds indexes and makes the
   views run with the rights of the user who reads them, instead of root's. It doesn't change the organisms.
3. Remove and upload each organism, with the organism name and `strain_number` it has in the `organism` table:
   ```bash
   galEupy -db database.ini -org organism.ini -remove_org
   galEupy -db database.ini -org organism.ini -upload all
   ```

The IDs of genes and proteins change. Pseudogenes now have the feature type `pseudogene`, and no protein, so
the portal no longer lists them as genes.

## Test dataset <a name="test-dataset"></a>
### Download Test Files 
[Zenodo Link](https://doi.org/10.5281/zenodo.15461870)
##### Includes sample data for 7 organisms.
##### the system works for both Refseq gff file format obtained from NCBI as well the funannonate generated gff3 file format. 

### Setup Instructions
- Download all the files from the zenodo link
- Put the zip folder in the galEupy current directory, extract and rename the folder to "genomes"
- Update configuration files with your MySQL credentials

## Web Application Setup <a name="web-application-setup"></a>

`modify_nextjs_app.sh` sets up a genome portal for the database you loaded. It clones
[P_melonis_web_app](https://github.com/computational-genomics-lab/P_melonis_web_app), which holds one
portal per folder (`oomycetes/`, `melonis/`, `apiospora/`), and installs one of them. By default
that's `melonis/`. To set up another, run `PORTAL=oomycetes bash modify_nextjs_app.sh`.

### 1. Configuration (web.ini)
```bash
PORT = 3000           # port where web application will be launched
IP_ADDRESS = localhost  # or your server IP or domain name
SITE_NAME = Pythium   # optional: name shown in the header and on the home page
```
The script reads the database connection from `database.ini` (see [Configuration](#configuration)).

### 2. Launch Web App
#### Requires Ubuntu version 20 and above
Run it from the galEupy folder, with your genome files in `genomes/`:
```bash
bash modify_nextjs_app.sh
```
The script:
* installs Node.js 18 (through nvm), PM2, the JBrowse CLI, BLAST, EMBOSS, samtools and genometools
* writes the database settings to `.env.local` in the portal's folder, readable only by you
* copies the genomes into the portal, builds the JBrowse configuration and the BLAST databases
* builds the portal and starts it under PM2 on `PORT`

### 3. Running the Application
The portal runs in the background under PM2, which restarts it if it crashes:
```bash
pm2 status                          # is it running?
pm2 logs galeupy-melonis-3000       # its output (the name is galeupy-<portal>-<port>)
pm2 startup                         # once: start PM2's apps when the server boots
```
After changing the portal's code, rebuild it and reload:
```bash
cd galEupy_webApplication/melonis
NEXT_DIST_DIR=.next-prod npx next build
pm2 reload galeupy-melonis-3000
```
Don't run `npm run dev` under PM2. It's a development server, and it restarts in a loop when its
port is still held.

## Troubleshooting <a name="troubleshooting"></a>

### Common Issues

#### 1. Database Connection Errors:
* Verify MySQL credentials in database.ini
* Ensure MySQL service is running

#### 2. File Upload Failures:
* Confirm strict adherence to naming conventions
* Check relative file paths in configs

#### 3. Web App Dependencies:

* The script uses sudo for system packages only. Node.js, PM2 and the JBrowse CLI are installed
  for your user through nvm.
* Check network permissions for IP/port binding
* If the portal doesn't start, `pm2 logs <name>` shows why. A wrong password in `database.ini`
  shows up there as a database error: fix it, run the script again, or edit `.env.local` in the
  portal's folder and run `pm2 reload <name>`.

## Known limitations <a name="known-limitations"></a>
These won't be fixed here. [cgload](https://github.com/computational-genomics-lab/cgload) is the maintained tool.

* Features other than genes, pseudogenes, RNAs, CDS, exons and `repeat_region` aren't stored, such as UTRs,
  `mobile_genetic_element` and `misc_feature`.
* The protein of a GFF file is translated from the genome. Exceptions such as selenocysteine (`transl_except`) are
  ignored: they appear as a stop, `_`. The genetic code is the standard one unless the CDS has `transl_table`.
* A gene whose parts are on both strands (trans-splicing), or that spans the origin of a circular genome, is stored in
  the order of the sequence.
* `strain_number` in the batch pipeline counts all organisms with a repeated name together, so the numbers of a species
  may not start at 1.
* A FASTA file without annotation can't be loaded.

#### **Maintainers:** Computational Genomics Lab
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
 

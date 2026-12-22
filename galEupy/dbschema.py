import re
import tempfile
import logging
from .dbconnect import DatabaseCreate, Database
from .commondata import DownloadCommonData, upload_shared_data
from .config_utility import DATA_PATH, DatabaseConfig
_logger = logging.getLogger("galEupy.dbschema")


def database_schema(db_config):
    _logger.debug('Checking database Schemas')
    schema = UploadSchema(db_config)
    schema_existence = schema.check_schema_existence()

    if schema_existence:
        _logger.debug('Database Schema already exist')
        if schema.db_connection.is_empty('taxon'):
            _logger.info('The taxonomy table is empty, so the shared data is loaded again')
            schema.download_upload_commondata()
        return True
    else:
        _logger.debug('Uploading Database Scheme : Processing')
        schema.upload_schema()

        schema.add_database_constrain()
        _logger.debug('Uploading Database Scheme : Complete')

        _logger.debug('Uploading Shared data : Processing')
        schema.download_upload_commondata()
        _logger.debug('Uploading Shared data : Complete')

        return True


class DefaultSchemaPath:
    def __init__(self):
        db_schema = "DbSchema.sql"
        self.schema_path = DATA_PATH.joinpath('DbSchema', db_schema)


class UploadSchema(DefaultSchemaPath, DatabaseConfig):
    def __init__(self, db_config):
        """
        class constructor for Uploading schema
        parameters
        -----------
        db_config: Path
            Database configuration file
        """
        DefaultSchemaPath.__init__(self)
        DatabaseConfig.__init__(self, db_config)

        # _logger.debug('UploadSchema class initiation')
        self.db = DatabaseCreate(self.host, self.db_username, self.db_password, port=self.db_port, ssl_ca=self.ssl_ca)
        self.db_name = self.db_name

    def create_database(self):
        db_name = self.db.create(self.db_name)
        _logger.debug(f"Database created: {self.db_name}")
        return db_name

    @property
    def db_connection(self):
        _logger.debug("connect to database")
        db_dots = Database(self.host, self.db_username, self.db_password, self.db_name, 1, port=self.db_port,
                           ssl_ca=self.ssl_ca)
        return db_dots

    def check_schema_existence(self):
        # _logger.debug('Checking Schema existence')
        return self.db.table_exists(self.db_name, 'geneticcode')

    def upload_schema(self):
        if self.db.db_existence(self.db_name) is None:
            _logger.debug(f"Database not exist: {self.db_name}")
            self.create_database()
            # self.create_shared_resource()

        _logger.debug("Uploading schema")

        if self.schema_path.exists():
            _logger.debug(f"Schema path: {self.schema_path}")
            self.upload_schema_lines(self.schema_path, self.db_connection)
        else:
            _logger.error(f"File not found: {self.schema_path}")

    def add_database_constrain(self):
        self.db_connection.insert("ALTER TABLE organism ADD FOREIGN KEY (taxon_ID) REFERENCES taxon(ncbi_taxon_ID)")

    def download_upload_commondata(self):
        # The downloaded files are only needed until they are in the database
        with tempfile.TemporaryDirectory(prefix='galEupy_') as download_path:
            _logger.debug("Downloading common data")
            DownloadCommonData(download_path).download_parse_goterm_and_taxon()

            _logger.debug("Uploading common data")
            upload_shared_data(self.db_connection, DATA_PATH.joinpath('CommonData'), download_path)
        """
        shared_data = UploadCommonData(default_common_data_path, self.db_sres)
        shared_data.upload_genetic_code()
        shared_data.upload_taxonomy_data()
        shared_data.upload_go_evidence()
        # shared_data.upload_go_term()
        shared_data.upload_gram_strain()
        """

    def upgrade_database(self):
        """
        Bring a database made by an older galEupy up to date: columns that cut long values, missing indexes, and
        views that run with the rights of root. It can be run again. The organisms aren't changed.
        """
        db = self.db_connection
        schema = self.schema_path.read_text()
        text_columns = ', '.join(f"MODIFY {column} TEXT" for column in ['go_id'] + [f'text{i}' for i in range(1, 10)])
        with db.transaction():
            # Older rows have empty dates (0000-00-00), which the default mode refuses when a table is changed
            db.insert("SET SESSION sql_mode = ''")
            db.insert("ALTER TABLE nasequenceimp MODIFY sequence LONGTEXT")
            db.insert("ALTER TABLE protein MODIFY sequence MEDIUMTEXT NOT NULL")
            db.insert(f"ALTER TABLE proteininstancefeature {text_columns}")
            for table, index, columns in (('taxon', 'taxon_name', 'taxon_name'),
                                          ('proteininstancefeature', 'proteininstancefeature_organism',
                                           'taxonomy_id, strain_number')):
                if not db.query(f"SHOW INDEX FROM {table} WHERE Key_name = %s", (index,)):
                    db.insert(f"ALTER TABLE {table} ADD INDEX {index} ({columns})")
            for view in re.findall(r"^CREATE (ALGORITHM=UNDEFINED SQL SECURITY INVOKER VIEW .*?);", schema,
                                   re.DOTALL | re.MULTILINE):
                db.insert(f"CREATE OR REPLACE {view}")
        _logger.info(f"The database {self.db_name} is up to date")

    @staticmethod
    def upload_schema_lines(filename, db):
        _logger.debug('Processing schema line by line')
        try:
            with open(filename, 'r') as FH:
                query = " ".join(FH.readlines())
                query_array = query.split(';')
                for line, each_query in enumerate(query_array[:-1]):
                    if each_query:
                        db.insert(each_query)

        except (OSError, ValueError, TypeError) as e:
            _logger.error("Schema upload has issue: {}".format(filename))
            _logger.error("Error: {}".format(e))



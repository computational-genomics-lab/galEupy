import hashlib
import logging
import re
import sys
import warnings
from contextlib import contextmanager

import pymysql

warnings.filterwarnings("ignore", category=pymysql.Warning)
_logger = logging.getLogger("galEupy.dbconnect")


def quote_identifier(name):
    """
    Return a database or table name quoted for use in SQL. Identifiers can't be sent as query
    parameters, so anything other than letters, digits, "_", "$" and "-" is refused.
    """
    if not re.fullmatch(r"[0-9A-Za-z_$-]{1,64}", str(name)):
        raise ValueError(f"Invalid database or table name: {name!r}")
    return f"`{name}`"


class GuardedConnection(pymysql.connections.Connection):
    """
    A connection that only sends the file it was asked to load.

    With LOAD DATA LOCAL the server names the file it wants, in reply to any query, and PyMySQL
    sends it. A hostile or impersonated server could so read any file of the user running galEupy.
    """
    allowed_infile = None
    _awaiting_reply = False

    def _read_query_result(self, *args, **kwargs):
        self._awaiting_reply = True
        try:
            return super()._read_query_result(*args, **kwargs)
        finally:
            self._awaiting_reply = False

    def _read_packet(self, *args, **kwargs):
        packet = super()._read_packet(*args, **kwargs)
        # Only the first packet of a reply can be a file request; a later one that starts with the
        # same byte is a row whose first column is NULL.
        if self._awaiting_reply:
            self._awaiting_reply = False
            if packet.is_load_local_packet():
                requested = packet.get_all_data()[1:].decode("utf-8", "replace")
                if self.allowed_infile is None or requested != self.allowed_infile:
                    self._force_close()
                    raise pymysql.err.OperationalError(
                        f"The database server asked for a file that galEupy isn't loading: {requested!r}")
        return packet


def server_message(cursor):
    """ Return the server's summary of the last statement """
    message = getattr(cursor._result, 'message', None) or b''
    message = message.decode("utf-8", "replace") if isinstance(message, bytes) else str(message)
    return message[message.find("Records"):] if "Records" in message else message


class BaseDatabase:
    def __init__(self, host, user, password, port=None, ssl_ca=None):
        self.host = host
        self.user = user
        self.password = password
        self.port = 3306 if port is None else port
        self.ssl_ca = ssl_ca
        self.connection = None

    def connect(self, **options):
        if self.ssl_ca:
            options.update(ssl_ca=str(self.ssl_ca), ssl_verify_cert=True, ssl_verify_identity=True)
        return GuardedConnection(host=self.host, user=self.user, password=self.password, port=self.port, **options)

    def __del__(self):
        connection = getattr(self, 'connection', None)
        if connection is not None and connection.open:
            connection.close()


class DatabaseCreate(BaseDatabase):
    def __init__(self, host, user, password, port=None, ssl_ca=None):
        BaseDatabase.__init__(self, host, user, password, port, ssl_ca)
        try:
            self.connection = self.connect()
            self.cursor = self.connection.cursor()
        except pymysql.Error as e:
            _logger.error(f"Error in database connection.......: {e}")
            sys.exit(1)

    def db_existence(self, db_name):
        try:
            cursor = self.connection.cursor(pymysql.cursors.DictCursor)
            cursor.execute("SELECT SCHEMA_NAME FROM INFORMATION_SCHEMA.SCHEMATA WHERE SCHEMA_NAME = %s", (db_name,))
            return cursor.fetchone()
        except pymysql.Error as e:
            _logger.error("Error {}".format(e))
            return None

    def create(self, db_name):
        try:
            self.cursor.execute(f"CREATE DATABASE {quote_identifier(db_name)}")
            self.connection.commit()
            _logger.debug(f"{db_name} create database: successful")
        except pymysql.Error as e:
            _logger.error(f"Failed to create database: {db_name} \n{e}")
            self.connection.rollback()
            return 1

    def drop_database(self, db_name):
        try:
            self.cursor.execute(f"DROP DATABASE {quote_identifier(db_name)}")
            _logger.debug(f"{db_name} deletion: successful")
        except pymysql.Error as e:
            _logger.error(f"Failed to delete  database: {db_name} \n{e}")
            self.connection.rollback()
            return None

    def table_exists(self, db_name, table):
        self.cursor.execute("SELECT 1 FROM INFORMATION_SCHEMA.TABLES WHERE TABLE_SCHEMA = %s AND TABLE_NAME = %s",
                            (db_name, table))
        return self.cursor.fetchone() is not None


def check_db_connection(host, db_username, db_password, port=None, ssl_ca=None):
    _logger.debug("Checking db connection")
    database = BaseDatabase(host, db_username, db_password, port, ssl_ca)
    try:
        database.connection = database.connect()
        with database.connection.cursor() as cursor:
            cursor.execute("SELECT VERSION()")
            return cursor.fetchone() is not None
    except pymysql.Error as e:
        _logger.error(f"Error in database connection: {e}")
        return False


class Database(BaseDatabase):
    def __init__(self, host, user, password, db, infile, port=None, ssl_ca=None):
        BaseDatabase.__init__(self, host, user, password, port, ssl_ca)
        self.db = db
        self.in_transaction = False
        try:
            self.connection = self.connect(database=self.db, local_infile=bool(infile))
            self.cursor = self.connection.cursor()
        except pymysql.Error as e:
            _logger.error("MySQL::Error in database connection. %s" % str(e))
            sys.exit(1)

    @contextmanager
    def transaction(self):
        """
        Everything inside is stored together, or not at all: the first error rolls it back and is raised.
        """
        self.in_transaction = True
        try:
            yield self
            self.connection.commit()
        except BaseException:
            if self.connection.open:
                self.connection.rollback()
            raise
        finally:
            self.in_transaction = False

    @contextmanager
    def upload_lock(self, timeout=3600):
        """
        Allow one upload into a database at a time. Row IDs are assigned from the highest ID in each table, and
        LOAD DATA LOCAL skips rows whose ID exists, so two uploads at once would silently lose data.
        """
        name = "galEupy_" + hashlib.sha256(self.db.encode()).hexdigest()[:32]
        self.cursor.execute("SELECT GET_LOCK(%s, 0)", (name,))
        if self.cursor.fetchone()[0] != 1:
            _logger.warning(f"Waiting for another galEupy upload into {self.db} to finish")
            self.cursor.execute("SELECT GET_LOCK(%s, %s)", (name, timeout))
            if self.cursor.fetchone()[0] != 1:
                raise RuntimeError(f"Another galEupy upload into {self.db} is still running")
        try:
            self.connection.commit()  # so that reads see what the previous upload stored
            yield self
        finally:
            if self.connection.open:
                self.cursor.execute("SELECT RELEASE_LOCK(%s)", (name,))

    def insert(self, query, args=None):
        """
        Run a statement that changes the database. Inside transaction() an error is raised, otherwise it is logged.
        """
        try:
            self.cursor.execute(query, args)
            if not self.in_transaction:
                self.connection.commit()
            return self.cursor.rowcount
        except pymysql.Error as e:
            if self.in_transaction:
                raise
            _logger.error("Error {}".format(e))
            self.connection.rollback()

    def load_file(self, table, path, columns=(), separator='\t', optionally_enclosed=True, complete=True):
        """
        Load a delimited text file into a table with LOAD DATA LOCAL. If complete, every row has to be stored in full.
        """
        path = str(path)
        column_sql = f"({', '.join(quote_identifier(column) for column in columns)})" if columns else ""
        query = f"""LOAD DATA LOCAL INFILE %s INTO TABLE {quote_identifier(table)}
        FIELDS TERMINATED BY %s {'OPTIONALLY' if optionally_enclosed else ''} ENCLOSED BY '"'
        LINES TERMINATED BY '\\n' {column_sql}"""
        self.connection.allowed_infile = path
        try:
            rows = self.insert(query, (path, separator))
            if complete:
                self.check_load(table)
        finally:
            self.connection.allowed_infile = None
        _logger.debug(f"{table}: loaded {rows} rows from {path}")
        return rows

    def check_load(self, table):
        """
        LOAD DATA LOCAL skips a row that doesn't fit and shortens text that is too long, both without an error
        """
        summary = server_message(self.cursor)
        counts = {name: int(count) for name, count in re.findall(r"(\w+): (\d+)", summary)}
        if counts.get('Skipped') or counts.get('Warnings'):
            self.cursor.execute("SHOW WARNINGS LIMIT 3")
            details = '; '.join(row[2] for row in self.cursor.fetchall())
            raise ValueError(f"The database didn't store everything in {table} ({summary}): {details}. If an older "
                             f"galEupy made this database, run galEupy with -upgrade_db first.")

    def query(self, query, args=None):
        try:
            cursor = self.connection.cursor(pymysql.cursors.DictCursor)
            cursor.execute(query, args)
            return cursor.fetchall()
        except pymysql.Error as e:
            if self.in_transaction:
                raise
            _logger.error("Error {}".format(e))

    def query_one(self, query, args=None):
        try:
            cursor = self.connection.cursor(pymysql.cursors.DictCursor)
            cursor.execute(query, args)
            return cursor.fetchone()
        except pymysql.Error as e:
            if self.in_transaction:
                raise
            _logger.error("Error {}".format(e))

    def is_empty(self, table):
        self.cursor.execute(f"SELECT 1 FROM {quote_identifier(table)} LIMIT 1")
        return self.cursor.fetchone() is None

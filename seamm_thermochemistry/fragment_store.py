# -*- coding: utf-8 -*-

"""The fragment-energy store: energies of CBH fragments (and targets) computed
earlier, so that a species is computed once per level of theory.

The store is one SQLite file, ``fragments.db`` next to the ATcT cache
(``Parameters/thermochemistry/``), and must live on a **local disk**: SQLite
locking is unreliable on GPFS/NFS, so the connection uses no memory mapping,
a busy timeout and the rollback journal, and nothing on a compute node ever
writes to it. Jobs store their species' energies as properties on their own
configurations (the systems named ``CBH:<SMILES>``); afterwards the single
writer, ``seamm-thermochemistry-fragments harvest <job>`` on the host,
promotes them with insert-or-ignore and full provenance.

A record is keyed by the species identity (canonical SMILES, charge and spin
multiplicity), two opaque *fingerprints* -- the one of the calculation that
gave the energy and the one of the calculation that gave the frequencies (ZPE
and thermal enthalpy), which can be at different levels -- and the *geometry
level* (``geometry_level``): the frequency fingerprint of the level whose
geometry the energy was computed on. A record with thermal data is at its own
frequency level; a record of an energy alone (a single point at a higher
level) is at the level of the geometry it was computed on, so single points on
r2SCAN-3c and on PBE0 geometries, say, are two records, not one. An energy
alone at the level its structure was optimized at (a run without thermal
corrections) is on its own geometry: its level is its energy fingerprint. '' means that
the geometry level is not known (a record from before schema 5 that nothing
else in the store places). The QC step owns the fingerprint (a hash of the
generated input without the lines that do not affect the energy, plus program
and version); this module never
interprets it. The model chemistry string is kept for people to read. A
record without a fingerprint is keyed on the model chemistry and code
version instead and flagged *unverified*: it is used only when nothing
verified exists, and the caller is told.

E, ZPE and H(T) are separate fields in kJ/mol. A record whose key already
exists is ignored (first value wins); if its values differ from the stored
ones by more than 0.1 kJ/mol the attempt is logged in ``duplicate_log``, never
overwritten, which catches a different conformer or SCF solution. A value
known to be wrong (a wrong conformer, say) is replaced only explicitly, with
``supersede``: the old values move to the ``superseded`` table with the date
and the reason, and the record keeps its key and id, so nothing is lost and
the replacement is visible.

Reads are best effort: a missing, locked or corrupt store gives None and a
log message, and the caller computes the species.
"""

from collections import defaultdict
import datetime
import glob
import hashlib
import json
import logging
from pathlib import Path
import shutil
import sqlite3

from .geometry_store import (  # noqa: F401 (AS_GIVEN* re-exported)
    AS_GIVEN,
    AS_GIVEN_MINIMUM,
    AS_GIVEN_NOT_A_MINIMUM,
    GEOMETRY_SCHEMA,
    SCHEMA_VERSION,
    EnergyRecord,
    GeometryEnergyMixin,
    GeometryRecord,
    PairingError,
    _as_list,
    _unverified,
    hash_geometry,
    is_unusable,
    quarantine_reason,
    same_model_chemistry,
    split_model_chemistry,
)

logger = logging.getLogger(__name__)

__all__ = [
    "FragmentStore",
    "FragmentRecord",
    "GeometryRecord",
    "EnergyRecord",
    "PairingError",
    "fragment_store_path",
    "harvest_job",
    "harvest_configuration",
    "check_structure",
    "store_is_writable",
    "load_species_map",
    "split_model_chemistry",
]

DUPLICATE_TOLERANCE = 0.1  # kJ/mol
#: How closely ``ZPE`` must equal the scale factor times ``ZPE uncorrected``, kJ/mol
ZPE_SCALE_TOLERANCE = 1.0e-6
UNVERIFIED = "unverified"

# Energy units to kJ/mol
_TO_KJ = {
    "kJ/mol": 1.0,
    "kj/mol": 1.0,
    "kcal/mol": 4.184,
    "E_h": 2625.4996394799,
    "hartree": 2625.4996394799,
    "Hartree": 2625.4996394799,
    "eV": 96.48533212331,
    None: 1.0,
    "": 1.0,
}

#: The fragment table, with its name as a placeholder (the schema 5 migration
#: builds the new table under another name)
_FRAGMENT_TABLE = """
CREATE TABLE IF NOT EXISTS {name} (
    id INTEGER PRIMARY KEY,
    species TEXT NOT NULL,
    charge INTEGER NOT NULL DEFAULT 0,
    multiplicity INTEGER NOT NULL DEFAULT 1,
    energy_fingerprint TEXT NOT NULL,
    frequency_fingerprint TEXT NOT NULL DEFAULT '',
    geometry_level TEXT NOT NULL DEFAULT '',
    verified INTEGER NOT NULL DEFAULT 1,
    model_chemistry TEXT,
    frequency_model_chemistry TEXT,
    program TEXT,
    version TEXT,
    E REAL,
    ZPE REAL,
    H REAL,
    T REAL,
    geometry_hash TEXT,
    job TEXT,
    configuration TEXT,
    source TEXT,
    date TEXT,
    UNIQUE (
        species, charge, multiplicity, energy_fingerprint, frequency_fingerprint,
        geometry_level
    )
);
"""

_SCHEMA = _FRAGMENT_TABLE.format(name="fragment") + """
CREATE INDEX IF NOT EXISTS fragment_species ON fragment (species, charge, multiplicity);
CREATE TABLE IF NOT EXISTS superseded (
    id INTEGER PRIMARY KEY,
    fragment INTEGER NOT NULL REFERENCES fragment (id),
    verified INTEGER,
    model_chemistry TEXT,
    frequency_model_chemistry TEXT,
    program TEXT,
    version TEXT,
    E REAL,
    ZPE REAL,
    H REAL,
    T REAL,
    geometry_hash TEXT,
    job TEXT,
    configuration TEXT,
    source TEXT,
    date TEXT,
    superseded_on TEXT,
    reason TEXT
);
CREATE TABLE IF NOT EXISTS duplicate_log (
    id INTEGER PRIMARY KEY,
    fragment INTEGER NOT NULL REFERENCES fragment (id),
    E REAL,
    ZPE REAL,
    H REAL,
    geometry_hash TEXT,
    job TEXT,
    configuration TEXT,
    source TEXT,
    date TEXT,
    difference REAL
);
"""


def official_store_path(path=None):
    """The official store: `path` if given, else ``fragments-official.db`` next
    to the local one (``<...>/Parameters/thermochemistry/``)."""
    if path is not None:
        return Path(path).expanduser()
    from .atct import atct_directory

    return atct_directory().parent / "fragments-official.db"


def fragment_store_path(path=None):
    """The store file: `path` if given, else ``fragments.db`` next to the ATcT
    cache (``<...>/Parameters/thermochemistry/fragments.db``)."""
    if path is not None:
        return Path(path).expanduser()
    from .atct import atct_directory

    return atct_directory().parent / "fragments.db"


def geometry_hash(symbols, coordinates, digits=4):
    """A hash of the geometry (symbols and coordinates rounded to `digits` Å),
    to tell apart records of the same species at different geometries."""
    text = ";".join(
        f"{s}:" + ",".join(f"{float(x):.{digits}f}" for x in xyz)
        for s, xyz in zip(symbols, coordinates)
    )
    return hashlib.sha256(text.encode()).hexdigest()[:16]


#: The fragment table's key, as a WHERE clause (FragmentRecord.key's order)
_KEY_WHERE = (
    "species = ? AND charge = ? AND multiplicity = ? AND energy_fingerprint = ? "
    "AND frequency_fingerprint = ? AND geometry_level = ?"
)


def _has_geometry_level(db):
    """Whether a store's fragment table has the geometry level (schema 5)."""
    columns = [r[1] for r in db.execute("PRAGMA table_info(fragment)")]
    return "geometry_level" in columns


#: The order of the records :meth:`FragmentStore.get` chooses from: those with
#: thermal data (H) first, then the oldest
_PREFER_THERMAL = "ORDER BY (H IS NULL), id"


def geometry_level_of(record):
    """The geometry level of a fragment record (a dict): its own frequency
    fingerprint when it has thermal data, else its ``geometry_level``,
    '' if not known (a record from a store before schema 5)."""
    return record.get("frequency_fingerprint") or record.get("geometry_level") or ""


class FragmentRecord(dict):
    """One record of the store, a dict with the columns of ``fragment`` and
    ``verified`` as a bool."""

    @property
    def key(self):
        return (
            self["species"],
            self["charge"],
            self["multiplicity"],
            self["energy_fingerprint"],
            self["frequency_fingerprint"],
            geometry_level_of(self),
        )

    @staticmethod
    def make(
        species,
        *,
        charge=0,
        multiplicity=1,
        E=None,
        ZPE=None,
        H=None,
        T=298.15,
        energy_fingerprint=None,
        frequency_fingerprint=None,
        geometry_level=None,
        model_chemistry=None,
        frequency_model_chemistry=None,
        program=None,
        version=None,
        geometry_hash=None,
        job=None,
        configuration=None,
        source=None,
        date=None,
    ):
        """Build a record. Without an energy fingerprint the record is keyed on
        the model chemistry and code version and flagged unverified. The model
        chemistries are stored bare, with the program in ``program``
        (:func:`split_model_chemistry`).

        `geometry_level` is the geometry level of a record of an energy
        alone: the frequency fingerprint of the level whose geometry the energy
        was computed on (None: not known). A record with thermal data is at its
        own frequency level, whatever is given."""
        if not program:
            _, program = split_model_chemistry(model_chemistry)
        if not program:
            _, program = split_model_chemistry(frequency_model_chemistry)
        verified = bool(energy_fingerprint)
        if not energy_fingerprint:
            if not model_chemistry:
                raise ValueError(
                    "A record needs an energy fingerprint or a model chemistry."
                )
            energy_fingerprint = _unverified(model_chemistry, version, program)
        if frequency_fingerprint is None:
            frequency_fingerprint = ""
        if ZPE is None and H is None:
            frequency_fingerprint = ""
        elif not frequency_fingerprint:
            level = frequency_model_chemistry or model_chemistry
            frequency_fingerprint = _unverified(level, version, program)
        if frequency_fingerprint:
            geometry_level = frequency_fingerprint
        model_chemistry, program = split_model_chemistry(model_chemistry, program)
        frequency_model_chemistry, _ = split_model_chemistry(
            frequency_model_chemistry, program
        )
        return FragmentRecord(
            species=species,
            charge=int(charge),
            multiplicity=int(multiplicity),
            energy_fingerprint=energy_fingerprint,
            frequency_fingerprint=frequency_fingerprint,
            geometry_level=geometry_level or "",
            verified=verified,
            model_chemistry=model_chemistry,
            frequency_model_chemistry=frequency_model_chemistry or model_chemistry,
            program=program,
            version=version,
            E=E,
            ZPE=ZPE,
            H=H,
            T=T if H is not None else None,
            geometry_hash=geometry_hash,
            job=str(job) if job is not None else None,
            configuration=str(configuration) if configuration is not None else None,
            source=source,
            date=date or datetime.datetime.now().isoformat(timespec="seconds"),
        )


def _fragment_table_exists(db):
    return (
        db.execute(
            "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'fragment'"
        ).fetchone()
        is not None
    )


def derive_geometry_levels(db):
    """The geometry level of every fragment row of a store from before schema 5,
    from what the store itself holds.

    A row with thermal data is at its own frequency level. A row of an energy
    alone takes the frequency fingerprint of the row with thermal data from the
    same job and configuration (the level the configuration's geometry was
    optimized and its frequencies computed at); failing that, the frequency
    fingerprint of the geometry table's rows for the geometry that the energy
    table has for the same job, configuration and energy fingerprint; failing
    both, or when either gives more than one level, '' (not known).

    Returns ({fragment id: level}, {how: number of rows}).
    """
    thermal = defaultdict(set)
    for job, configuration, level in db.execute(
        "SELECT job, configuration, frequency_fingerprint FROM fragment WHERE "
        "frequency_fingerprint != '' AND job IS NOT NULL AND configuration IS NOT NULL"
    ):
        thermal[(job, configuration)].add(level)
    by_geometry = defaultdict(set)
    try:
        for job, configuration, energy, level in db.execute(
            "SELECT e.job, e.configuration, e.energy_fingerprint, "
            "g.frequency_fingerprint FROM energy e JOIN geometry g ON "
            "g.geometry_hash = e.geometry_hash WHERE e.job IS NOT NULL AND "
            "e.configuration IS NOT NULL"
        ):
            by_geometry[(job, configuration, energy)].add(level)
    except sqlite3.OperationalError:  # a store from before the geometry tables
        pass
    levels = {}
    counts = {
        "thermal data (own level)": 0,
        "energy alone: same configuration": 0,
        "energy alone: geometry table": 0,
        "energy alone: not known": 0,
    }
    for row_id, job, configuration, energy, frequency in db.execute(
        "SELECT id, job, configuration, energy_fingerprint, frequency_fingerprint "
        "FROM fragment ORDER BY id"
    ):
        if frequency:
            levels[row_id] = frequency
            counts["thermal data (own level)"] += 1
            continue
        found = thermal.get((job, configuration), set())
        if len(found) == 1:
            levels[row_id] = next(iter(found))
            counts["energy alone: same configuration"] += 1
            continue
        found = by_geometry.get((job, configuration, energy), set())
        if len(found) == 1:
            levels[row_id] = next(iter(found))
            counts["energy alone: geometry table"] += 1
            continue
        levels[row_id] = ""
        counts["energy alone: not known"] += 1
    return levels, counts


def migrate_geometry_level(db, dry_run=False):
    """Add the geometry level to the fragment table's key (schema 5).

    Every row is kept with its id (``superseded`` and ``duplicate_log`` refer
    to it) and gets its level from :func:`derive_geometry_levels`; the new key
    is finer than the old one, so no two rows can collide. The table is rebuilt
    in one transaction (SQLite cannot change a UNIQUE constraint in place).

    Returns the counts of :func:`derive_geometry_levels`, or None when the
    store has the geometry level already. With `dry_run` nothing is written.
    """
    if not _fragment_table_exists(db) or _has_geometry_level(db):
        return None
    levels, counts = derive_geometry_levels(db)
    if dry_run:
        return counts
    old = [r[1] for r in db.execute("PRAGMA table_info(fragment)")]
    columns = ", ".join(old)
    isolation = db.isolation_level
    db.commit()
    db.isolation_level = None
    try:
        db.execute("BEGIN IMMEDIATE")
        db.execute(_FRAGMENT_TABLE.format(name="fragment_schema5"))
        db.execute(
            f"INSERT INTO fragment_schema5 ({columns}, geometry_level) "
            f"SELECT {columns}, '' FROM fragment ORDER BY id"
        )
        db.executemany(
            "UPDATE fragment_schema5 SET geometry_level = ? WHERE id = ?",
            [(level, row_id) for row_id, level in levels.items() if level],
        )
        n_old = db.execute("SELECT COUNT(*) FROM fragment").fetchone()[0]
        n_new = db.execute("SELECT COUNT(*) FROM fragment_schema5").fetchone()[0]
        if n_old != n_new:  # pragma: no cover - the INSERT copies every row
            raise sqlite3.DatabaseError(f"copied {n_new} of {n_old} fragment rows")
        db.execute("DROP TABLE fragment")
        db.execute("ALTER TABLE fragment_schema5 RENAME TO fragment")
        db.execute(
            "CREATE INDEX IF NOT EXISTS fragment_species ON fragment "
            "(species, charge, multiplicity)"
        )
        db.execute("PRAGMA user_version = 5")
        db.execute("COMMIT")
    except BaseException:
        db.execute("ROLLBACK")
        raise
    finally:
        db.isolation_level = isolation
    return counts


class NewerSchemaError(PermissionError):
    """The store's schema is newer than this code's, so it is not written:
    older code would not maintain what the newer schema adds."""


#: The stores with a newer schema already warned about when read
_warned_newer = set()


def _newer_schema(path, version):
    return (
        f"The fragment store {path} is at schema version {version}, newer than "
        f"this seamm-thermochemistry understands ({SCHEMA_VERSION})"
    )


def file_schema_version(path):
    """A store file's ``PRAGMA user_version``, or None if it cannot be read."""
    try:
        db = sqlite3.connect(f"file:{path}?mode=ro", uri=True, timeout=30)
        try:
            return db.execute("PRAGMA user_version").fetchone()[0]
        finally:
            db.close()
    except sqlite3.Error:
        return None


class FragmentStore(GeometryEnergyMixin):
    """The fragment-energy store (see the module docstring), with the geometry
    and energy tables of :mod:`.geometry_store`.

    Parameters
    ----------
    path : str or Path, optional
        The SQLite file; default next to the ATcT cache.
    create : bool
        Create the file and schema if missing (the writer); a reader passes
        False and gets an empty store when there is no file.
    immutable : bool
        Open a file that nothing will change while it is open (the official
        store) read-only without locking (SQLite's ``immutable=1``), which is
        safe on network filesystems such as GPFS.
    layer : str
        For a new file (with `create`): its layer, "local" (the default),
        "official" or "contribution", recorded in its ``meta`` table.
    schema_backup : bool
        With `create`, copy a store from before schema 5 to
        ``<file>.pre-schema5-<date>`` before giving its fragment table the
        geometry level (False when the caller has made a copy).
    """

    def __init__(
        self,
        path=None,
        *,
        create=False,
        immutable=False,
        layer="local",
        schema_backup=True,
    ):
        self.path = fragment_store_path(path)
        self._schema_backup = schema_backup
        self._db = None
        self._readonly = not create
        self._immutable = immutable and not create
        self._new_layer = layer
        if create:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self._connect(create=True)

    # -- connection ---------------------------------------------------------

    def _connect(self, create=False):
        if self._db is not None:
            return self._db
        if create:
            db = sqlite3.connect(self.path, timeout=30)
        else:
            if not self.path.exists():
                raise FileNotFoundError(f"No fragment store at {self.path}")
            flags = "mode=ro&immutable=1" if self._immutable else "mode=ro"
            db = sqlite3.connect(f"file:{self.path}?{flags}", uri=True, timeout=30)
        db.row_factory = sqlite3.Row
        # Local-disk discipline: no memory mapping, wait for locks, the
        # rollback journal (never WAL on a network filesystem)
        db.execute("PRAGMA mmap_size = 0")
        db.execute("PRAGMA busy_timeout = 30000")
        # A store from newer code is never written (older code would not
        # maintain what its schema adds, e.g. a quarantine column), and reading
        # it is warned about once
        version = db.execute("PRAGMA user_version").fetchone()[0]
        if version > SCHEMA_VERSION:
            if create:
                db.close()
                raise NewerSchemaError(
                    _newer_schema(self.path, version)
                    + ", so it is not written to. Update seamm-thermochemistry."
                )
            if str(self.path) not in _warned_newer:
                _warned_newer.add(str(self.path))
                logger.warning(
                    _newer_schema(self.path, version)
                    + ": it is read as the older schema, without what the newer "
                    "one adds, and never written. Update seamm-thermochemistry."
                )
        if create:
            db.execute("PRAGMA journal_mode = DELETE")
            # A store from before schema 5: an exact copy first (under the write
            # lock), then the fragment table gets the geometry level in its key
            schema5 = _fragment_table_exists(db) and not _has_geometry_level(db)
            backup = None
            if schema5 and self._schema_backup:
                backup = self.path.with_name(
                    f"{self.path.name}.pre-schema5-"
                    + datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
                )
                db.execute("BEGIN IMMEDIATE")
                try:
                    shutil.copy2(self.path, backup)
                finally:
                    db.commit()
            db.executescript(_SCHEMA + GEOMETRY_SCHEMA)
            if schema5:
                counts = migrate_geometry_level(db)
                logger.warning(
                    f"The fragment store {self.path} now has the geometry level in "
                    "the fragment table's key (schema 5)"
                    + (f"; the store before is {backup}" if backup else "")
                    + f". Geometry levels: {counts}"
                )
            if db.execute("PRAGMA user_version").fetchone()[0] < SCHEMA_VERSION:
                db.execute(f"PRAGMA user_version = {SCHEMA_VERSION}")
            # A store from before the meta table is a local one
            db.execute(
                "INSERT OR IGNORE INTO meta (key, value) VALUES ('layer', ?)",
                (self._new_layer,),
            )
            db.execute(
                "INSERT OR IGNORE INTO meta (key, value) VALUES ('created', ?)",
                (datetime.datetime.now().isoformat(timespec="seconds"),),
            )
            db.commit()
        self._db = db
        return db

    def close(self):
        if self._db is not None:
            self._db.close()
            self._db = None

    # -- the meta table: the layer and an official store's version ----------

    def meta(self):
        """The ``meta`` table as a dict ({} for a store from before it, or no
        store)."""
        try:
            db = self._connect()
        except (FileNotFoundError, sqlite3.Error):
            return {}
        try:
            return {r[0]: r[1] for r in db.execute("SELECT key, value FROM meta")}
        except sqlite3.OperationalError:
            return {}

    @property
    def layer(self):
        """ "local", "official" or "contribution"; a store from before the meta
        table is a local one."""
        return self.meta().get("layer", "local")

    def set_meta(self, **values):
        """Set ``meta`` entries (the writer only)."""
        if self._readonly:
            raise PermissionError("The fragment store was opened read-only.")
        db = self._connect(create=True)
        for key, value in values.items():
            db.execute(
                "INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)",
                (key, None if value is None else str(value)),
            )
        db.commit()

    def superseded_values(self, table, row_id):
        """The old values of a row that were superseded, newest first: from
        ``row_history`` for the geometry and energy tables, from ``superseded``
        for the fragment table. Each is a dict with E (and ZPE, H), the date
        and the reason."""
        try:
            db = self._connect()
        except (FileNotFoundError, sqlite3.Error):
            return []
        out = []
        try:
            if table == "fragment":
                for r in db.execute(
                    "SELECT E, ZPE, H, superseded_on, reason FROM superseded "
                    "WHERE fragment = ? ORDER BY id DESC",
                    (row_id,),
                ):
                    out.append(
                        {
                            "E": r[0],
                            "ZPE": r[1],
                            "H": r[2],
                            "date": r[3],
                            "reason": r[4],
                        }
                    )
            else:
                for r in db.execute(
                    "SELECT old, date, reason FROM row_history WHERE table_name = ? "
                    "AND row = ? AND kind = 'superseded' ORDER BY id DESC",
                    (table, row_id),
                ):
                    old = json.loads(r[0]) if r[0] else {}
                    out.append(
                        {
                            "E": old.get("E"),
                            "ZPE": old.get("ZPE"),
                            "H": old.get("H"),
                            "date": r[1],
                            "reason": r[2],
                        }
                    )
        except sqlite3.OperationalError:
            return []
        return out

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def __len__(self):
        try:
            db = self._connect()
        except FileNotFoundError:
            return 0
        return db.execute("SELECT COUNT(*) FROM fragment").fetchone()[0]

    # -- writing --------------------------------------------------------------

    def put(self, record):
        """Insert a record unless its key exists.

        Returns "inserted", "duplicate" (same key, same values), "logged"
        (same key, values differing by more than 0.1 kJ/mol: the attempt went
        to ``duplicate_log``, the stored values stay) or "quarantined" (the
        key is held by a record quarantined by hand, ``UNUSABLE: <reason>``:
        it stays, and the attempt goes to ``row_history``; only
        :meth:`supersede`, a person's decision with a reason, replaces it).
        """
        if self._readonly:
            raise PermissionError("The fragment store was opened read-only.")
        db = self._connect(create=True)
        columns = [
            "species",
            "charge",
            "multiplicity",
            "energy_fingerprint",
            "frequency_fingerprint",
            "geometry_level",
            "verified",
            "model_chemistry",
            "frequency_model_chemistry",
            "program",
            "version",
            "E",
            "ZPE",
            "H",
            "T",
            "geometry_hash",
            "job",
            "configuration",
            "source",
            "date",
        ]
        values = [record.get(c) for c in columns]
        values[5] = geometry_level_of(record)
        values[6] = 1 if record.get("verified", True) else 0
        cursor = db.execute(
            f"INSERT OR IGNORE INTO fragment ({', '.join(columns)}) VALUES "
            f"({', '.join('?' * len(columns))})",
            values,
        )
        if cursor.rowcount == 1:
            db.commit()
            return "inserted"
        existing = db.execute(
            f"SELECT * FROM fragment WHERE {_KEY_WHERE}", values[:6]
        ).fetchone()
        if is_unusable(existing["model_chemistry"]):
            # A record quarantined by hand holds the key: it stays, and the
            # attempt is logged. Only a person releases a quarantine, with a
            # reason (supersede).
            self._keep_quarantined(
                db, "fragment", ("E", "ZPE", "H"), dict(record), existing
            )
            return "quarantined"
        difference = 0.0
        for field in ("E", "ZPE", "H"):
            a, b = existing[field], record.get(field)
            if a is None or b is None:
                continue
            difference = max(difference, abs(float(a) - float(b)))
        if difference <= DUPLICATE_TOLERANCE:
            return "duplicate"
        db.execute(
            "INSERT INTO duplicate_log (fragment, E, ZPE, H, geometry_hash, job, "
            "configuration, source, date, difference) VALUES (?,?,?,?,?,?,?,?,?,?)",
            (
                existing["id"],
                record.get("E"),
                record.get("ZPE"),
                record.get("H"),
                record.get("geometry_hash"),
                record.get("job"),
                record.get("configuration"),
                record.get("source"),
                record.get("date"),
                difference,
            ),
        )
        db.commit()
        logger.warning(
            f"The fragment store already has {record['species']} at this level with "
            f"values differing by {difference:.3f} kJ/mol (job "
            f"{record.get('job')}); kept the stored ones and logged the attempt."
        )
        return "logged"

    _VALUE_COLUMNS = (
        "verified",
        "model_chemistry",
        "frequency_model_chemistry",
        "program",
        "version",
        "E",
        "ZPE",
        "H",
        "T",
        "geometry_hash",
        "job",
        "configuration",
        "source",
        "date",
    )

    def supersede(self, record, reason, force=False):
        """Replace the stored values for the record's key, keeping the old ones.

        The old values go to the ``superseded`` table with today's date and
        `reason`; the record keeps its key and id. A key not yet in the store
        is simply inserted. A value the new record lacks (None) keeps the
        stored one, so a corrected energy does not erase a stored ZPE or H.

        With `force`, values that differ by less than the duplicate tolerance
        (0.1 kJ/mol) are replaced too, so that a correction applied to a whole
        level of theory reaches every record, however small; identical values
        are still left alone.

        Returns "inserted", "unchanged" (same values within 0.1 kJ/mol, or
        identical with `force`: nothing to replace) or "superseded".
        """
        if self._readonly:
            raise PermissionError("The fragment store was opened read-only.")
        if not reason:
            raise ValueError("Superseding a record needs a reason.")
        db = self._connect(create=True)
        if not isinstance(record, FragmentRecord):
            # The same key normalization as FragmentRecord.make (NULL never
            # matches in SQL, and UNIQUE treats NULLs as distinct)
            record = FragmentRecord(record)
            if not record.get("energy_fingerprint"):
                raise ValueError(
                    "A plain dict needs its energy fingerprint; build records with "
                    "FragmentRecord.make()."
                )
            record["frequency_fingerprint"] = record.get("frequency_fingerprint") or ""
            record["charge"] = int(record.get("charge") or 0)
            record["multiplicity"] = int(record.get("multiplicity") or 1)
        key = record.key
        existing = db.execute(
            f"SELECT * FROM fragment WHERE {_KEY_WHERE}", key
        ).fetchone()
        if existing is None:
            return self.put(record)
        if is_unusable(record.get("model_chemistry")):
            raise ValueError("A quarantined record cannot supersede another one.")
        if is_unusable(existing["model_chemistry"]):
            reason = (
                f"{reason} (released the quarantine: "
                f"{quarantine_reason(existing['model_chemistry'])})"
            )
        difference = 0.0
        for field in ("E", "ZPE", "H"):
            a, b = existing[field], record.get(field)
            if b is None:
                continue  # the stored value is kept
            if a is None:
                difference = float("inf")  # the new record adds a value
            else:
                difference = max(difference, abs(float(a) - float(b)))
        if not is_unusable(existing["model_chemistry"]) and (
            difference == 0.0 or (difference <= DUPLICATE_TOLERANCE and not force)
        ):
            return "unchanged"
        columns = self._VALUE_COLUMNS
        now = datetime.datetime.now().isoformat(timespec="seconds")
        db.execute(
            f"INSERT INTO superseded (fragment, {', '.join(columns)}, superseded_on, "
            f"reason) VALUES ({', '.join('?' * (len(columns) + 3))})",
            [existing["id"]] + [existing[c] for c in columns] + [now, reason],
        )
        values = [record.get(c) for c in columns]
        values[0] = 1 if record.get("verified", True) else 0
        for i, c in enumerate(columns):
            if c in ("E", "ZPE", "H", "T") and values[i] is None:
                values[i] = existing[c]
        assignments = ", ".join(f"{c} = ?" for c in columns)
        db.execute(
            f"UPDATE fragment SET {assignments} WHERE id = ?",
            values + [existing["id"]],
        )
        self._clear_flags_on_supersede(db, "fragment", existing["id"], reason)
        db.commit()
        logger.info(
            f"Superseded {record['species']} (record {existing['id']}): {reason}"
        )
        return "superseded"

    def release_candidates(self, species=None):
        """New values that met a row quarantined by hand and were kept out.

        A harvest or write-back that brings a row for a key held by a
        quarantined row logs it in ``row_history`` (kind "quarantined") after
        it passed every check of the harvest. Each such attempt whose row is
        still quarantined is a candidate for :meth:`release`. Returns, oldest
        first, [{id, table, row, species, charge, multiplicity, conformer,
        date, job, quarantine, old, new}], old and new each with E (and ZPE, H)
        and the model chemistry; `species` keeps only its rows.
        """
        db = self._reader()
        if db is None:
            return []
        try:
            history = db.execute(
                "SELECT * FROM row_history WHERE kind = 'quarantined' ORDER BY id"
            ).fetchall()
        except sqlite3.OperationalError:
            return []
        species_of = {}
        for r in db.execute("SELECT geometry_hash, species FROM geometry"):
            species_of[r[0]] = r[1]
        keep = ("E", "ZPE", "H", "model_chemistry")
        out = []
        for h in history:
            current = db.execute(
                f"SELECT model_chemistry FROM {h['table_name']} WHERE id = ?",
                (h["row"],),
            ).fetchone()
            if current is None or not is_unusable(current["model_chemistry"]):
                continue  # released or gone since
            old = json.loads(h["old"]) if h["old"] else {}
            new = json.loads(h["new"]) if h["new"] else {}
            name = old.get("species") or species_of.get(old.get("geometry_hash"))
            if species is not None and name != species:
                continue
            out.append(
                {
                    "id": h["id"],
                    "table": h["table_name"],
                    "row": h["row"],
                    "species": name,
                    "charge": old.get("charge"),
                    "multiplicity": old.get("multiplicity"),
                    "conformer": old.get("conformer"),
                    "date": h["date"],
                    "job": new.get("job"),
                    "quarantine": quarantine_reason(current["model_chemistry"]),
                    "old": {k: old.get(k) for k in keep},
                    "new": {k: new.get(k) for k in keep},
                }
            )
        return out

    def release(self, candidate, reason):
        """Release a quarantined row: replace it with the values of a release
        candidate (an id from :meth:`release_candidates`), keeping the
        quarantined values as superseded, with `reason` (a person's).

        Returns "superseded"; raises ValueError if `candidate` is not a
        candidate (not logged as one, or its row no longer quarantined).
        """
        if not reason:
            raise ValueError("Releasing a quarantined row needs a reason.")
        found = [c for c in self.release_candidates() if c["id"] == int(candidate)]
        if not found:
            raise ValueError(
                f"{candidate} is not a release candidate: see release_candidates()."
            )
        db = self._connect(create=True)
        h = db.execute(
            "SELECT * FROM row_history WHERE id = ?", (int(candidate),)
        ).fetchone()
        record = json.loads(h["new"])
        record.pop("id", None)
        table = h["table_name"]
        reason = f"{reason} (release candidate {candidate})"
        if table == "fragment":
            outcome = self.supersede(record, reason)
        elif table == "geometry":
            outcome, _ = self.supersede_geometry(GeometryRecord(record), reason)
        else:
            outcome, _ = self.supersede_energy(EnergyRecord(record), reason)
        if outcome != "superseded":  # pragma: no cover - quarantined rows differ
            raise ValueError(f"Release candidate {candidate}: {outcome}")
        return outcome

    def superseded(self, species=None):
        """The superseded values, newest first, each with the species and the
        values that replaced them; all, or those of one species."""
        try:
            db = self._connect()
        except FileNotFoundError:
            return []
        try:
            sql = (
                "SELECT s.*, f.species, f.charge, f.multiplicity, f.E AS current_E, "
                "f.ZPE AS current_ZPE, f.H AS current_H FROM superseded s "
                "JOIN fragment f ON f.id = s.fragment"
            )
            args = ()
            if species is not None:
                sql += " WHERE f.species = ?"
                args = (species,)
            rows = db.execute(sql + " ORDER BY s.id DESC", args).fetchall()
        except sqlite3.OperationalError:  # a store from before the table existed
            return []
        return [dict(r) for r in rows]

    # -- reading --------------------------------------------------------------

    def get(
        self,
        species,
        *,
        charge=0,
        multiplicity=1,
        energy_fingerprint=None,
        frequency_fingerprint=None,
        model_chemistry=None,
        version=None,
        geometry_level=None,
    ):
        """The best record for a species at a level, or None.

        With fingerprints, the verified record with those fingerprints (the
        frequency fingerprint may be None to accept any, including none; each
        may be one or several, see :meth:`geometries`). Without, or when there
        is no verified record, an unverified record of the same model chemistry
        (either spelling, see :func:`split_model_chemistry`; and code version if
        given); the caller sees ``record["verified"]`` and reports it.

        `geometry_level` (one or several frequency fingerprints), when given,
        keeps only records on a geometry of that level (see
        :func:`geometry_level_of`): a record with thermal data at that frequency
        level, or an energy alone computed on such a geometry. A record whose
        geometry level is not known never matches it. In a store from before
        schema 5 the energies alone have no known level.

        A record with thermal data (H) comes before one with the energy alone
        (stored by a run without thermal corrections, e.g. MOPAC's enthalpy of
        formation taken as the enthalpy), so either kind of run finds what it
        needs when both are stored for a level.

        Any error reading the store gives None and a log message.
        """
        try:
            db = self._connect()
        except FileNotFoundError:
            return None
        except sqlite3.Error as e:
            logger.warning(f"The fragment store {self.path} could not be read: {e}")
            return None
        try:
            where = "species = ? AND charge = ? AND multiplicity = ?"
            args = [species, int(charge), int(multiplicity)]
            if geometry_level is not None:
                levels = [lv for lv in _as_list(geometry_level) if lv]
                if not levels:
                    return None
                column = (
                    "geometry_level"
                    if _has_geometry_level(db)
                    else "frequency_fingerprint"
                )
                where += f" AND {column} IN ({', '.join('?' * len(levels))})"
                args.extend(levels)
            for fingerprint in _as_list(energy_fingerprint):
                sql = where + " AND energy_fingerprint = ? AND verified = 1"
                args_v = args + [fingerprint]
                if frequency_fingerprint is not None:
                    frequencies = _as_list(frequency_fingerprint) or [""]
                    marks = ", ".join("?" * len(frequencies))
                    sql += f" AND frequency_fingerprint IN ({marks})"
                    args_v.extend(frequencies)
                row = db.execute(
                    f"SELECT * FROM fragment WHERE {sql} {_PREFER_THERMAL} LIMIT 1",
                    args_v,
                ).fetchone()
                if row is not None:
                    return self._with_flags(db, "fragment", [self._record(row)])[0]
            if model_chemistry:
                sql = f"SELECT * FROM fragment WHERE {where} AND verified = 0"
                args_u = list(args)
                if version:
                    sql += " AND version = ?"
                    args_u.append(version)
                rows = [
                    r
                    for r in db.execute(f"{sql} {_PREFER_THERMAL}", args_u).fetchall()
                    if same_model_chemistry(
                        model_chemistry, r["model_chemistry"], None, r["program"]
                    )
                ]
                if rows:
                    return self._with_flags(db, "fragment", [self._record(rows[0])])[0]
            return None
        except sqlite3.Error as e:
            logger.warning(f"The fragment store {self.path} could not be read: {e}")
            return None

    def records(self, species=None):
        """All records, or those of one species, newest first."""
        try:
            db = self._connect()
        except FileNotFoundError:
            return []
        if species is None:
            rows = db.execute("SELECT * FROM fragment ORDER BY id DESC").fetchall()
        else:
            rows = db.execute(
                "SELECT * FROM fragment WHERE species = ? ORDER BY id DESC", (species,)
            ).fetchall()
        return self._with_flags(db, "fragment", [self._record(r) for r in rows])

    def duplicates(self):
        """The duplicate log, with the stored record's species and level."""
        try:
            db = self._connect()
        except FileNotFoundError:
            return []
        rows = db.execute(
            "SELECT d.*, f.species, f.model_chemistry, f.E AS stored_E, "
            "f.ZPE AS stored_ZPE, f.H AS stored_H FROM duplicate_log d "
            "JOIN fragment f ON f.id = d.fragment ORDER BY d.id DESC"
        ).fetchall()
        return [dict(r) for r in rows]

    @staticmethod
    def _record(row):
        record = FragmentRecord(dict(row))
        record["verified"] = bool(record["verified"])
        return record


# -- harvesting --------------------------------------------------------------


def _to_kj(value, units):
    factor = _TO_KJ.get(units)
    if factor is None:
        try:
            from seamm_util import Q_

            return Q_(float(value), units).m_as("kJ/mol")
        except Exception:
            raise ValueError(f"Cannot convert energy units '{units}' to kJ/mol")
    return float(value) * factor


def _property(properties, pattern):
    """(name, value in kJ/mol) of the one property matching the glob, or None."""
    if not pattern:
        return None
    values = properties.get(pattern=pattern, match="glob")
    if not values:
        return None
    if len(values) > 1:
        raise ValueError(f"Several properties match '{pattern}': {sorted(values)}")
    (name, value), *_ = values.items()
    if isinstance(value, dict):
        value = value["value"]
    units = properties.units(name)
    return name, _to_kj(value, units)


def _float_property(properties, pattern):
    """The value of the one property matching the glob, as a plain float, or None
    (for dimensionless numbers such as a scale factor)."""
    if not pattern:
        return None
    values = properties.get(pattern=pattern, match="glob")
    if not values:
        return None
    if len(values) > 1:
        raise ValueError(f"Several properties match '{pattern}': {sorted(values)}")
    (name, value), *_ = values.items()
    if isinstance(value, dict):
        value = value["value"]
    return float(value)


def _unscale_zpe(properties, suffix, ZPE, H, correction):
    """The unscaled ZPE and H of a species whose ZPE was scaled, or an error.

    The thermochemistry step stores the ZPE as used: ``ZPE`` is s x 1/2 sum(h nu)
    (or, for a level with a per-frequency correction, the corrected ZPE with
    s = 1), and H(T) is built on it; only the ZPE term is scaled. It marks such a
    row with ``ZPE scale factor``. A row without one is older, and its ZPE and H
    are unscaled already. The store keeps ZPEs unscaled, so each preset can apply
    its own factor: ZPE / s, and H - ZPE + ZPE / s. ``ZPE uncorrected`` cannot tell
    the two kinds apart, because a corrected level carries it in both (the raw
    frequencies' ZPE).

    Returns ((ZPE, H) as (name, value) or None, problem): problem is None, or why
    the row cannot be stored.
    """
    scale = _float_property(properties, "ZPE scale factor" + suffix if suffix else None)
    if scale is None:
        return (ZPE, H), None
    if not scale > 0:
        return (ZPE, H), f"its ZPE scale factor {scale} is not positive"
    if ZPE is None:
        return (ZPE, H), "it has a ZPE scale factor but no ZPE"
    if not (isinstance(correction, str) and correction):
        raw = _property(properties, "ZPE uncorrected" + suffix)
        if raw is not None and abs(raw[1] * scale - ZPE[1]) > ZPE_SCALE_TOLERANCE:
            return (ZPE, H), (
                f"its ZPE {ZPE[1]:.6f} kJ/mol is not the scale factor {scale} times "
                f"the uncorrected ZPE {raw[1]:.6f} kJ/mol"
            )
    unscaled = ZPE[1] / scale
    if H is not None:
        H = (H[0], H[1] - ZPE[1] + unscaled)
    return ((ZPE[0], unscaled), H), None


def _text_property(properties, pattern):
    if not pattern:
        return None
    values = properties.get(pattern=pattern, match="glob", types=["str"])
    if not values:
        return None
    (name, value), *_ = values.items()
    if isinstance(value, dict):
        value = value["value"]
    return str(value)


def load_species_map(path):
    """A species map from a CSV file: {(job, system name): row}.

    The columns are ``job`` (the job id, or empty for any job), ``system name``
    and ``species`` (the store key: the canonical SMILES, with the stereo of the
    structure), and optionally ``configuration name`` (the configuration to use,
    default the system's current one), ``charge``, ``multiplicity`` and
    ``conformer label``, and the thermal corrections ``E (kJ/mol)``, ``ZPE
    (kJ/mol)``, ``H298 (kJ/mol)`` and ``symmetry number`` (see
    :func:`harvest_job`). Other columns are ignored.
    """
    import csv

    out = {}
    with open(Path(path).expanduser(), newline="") as fd:
        for row in csv.DictReader(fd):
            name = (row.get("system name") or "").strip()
            species = (row.get("species") or "").strip()
            if not name or not species:
                continue
            job = (row.get("job") or "").strip() or None
            key = (job, name)
            if key in out:
                raise ValueError(f"{path}: '{name}' of job {job} is listed twice")
            out[key] = {k: (v or "").strip() for k, v in row.items() if k}
    return out


def harvest_job(
    job_directory,
    store,
    *,
    energy="total energy#*#*",
    zpe="ZPE#*#*",
    enthalpy="H(298.15 K)#*#*",
    fingerprint="settings fingerprint#*#*",
    frequency_fingerprint="frequency fingerprint#*#*",
    name_prefix="CBH:",
    all_systems=False,
    database="seamm.db",
    supersede=None,
    force=False,
    species_map=None,
    tables="all",
    structure_check=True,
    species=None,
    require_converged=False,
):
    """Promote the species energies of one job into the store.

    Every system whose name starts with `name_prefix` (``CBH:<SMILES>``: the
    SMILES is the species identity), or every system when `all_systems`
    (the name, less the prefix if present, canonicalized, is the species, as
    for systems that Read Structure named by SMILES), contributes one record
    per energy
    property found on its current configuration, with the ZPE and enthalpy
    of the same level when present, the fingerprints if the QC step stored
    them, and the provenance (job directory, configuration id, geometry
    hash, date). The model chemistry is the third ``#`` field of the energy
    property's name.

    With a `species_map` ({(job, system name): row}, see
    :func:`load_species_map`) the systems are found by their names in the map
    instead of by the prefix: the map gives each one's species (the store key,
    with the stereo of its structure), and optionally its configuration,
    charge, multiplicity and conformer label. Systems the map does not list are
    skipped. `tables` is "all" (the fragment table too) or "geometry" (only the
    geometry and energy tables, e.g. for several conformers of a species, which
    the fragment table cannot hold).

    The species map may also carry the thermal corrections of the structures
    whose jobs did not store them as properties: ``E (kJ/mol)``, ``ZPE
    (kJ/mol)`` (unscaled), ``H298 (kJ/mol)`` (H at 298.15 K) and ``symmetry
    number``. They are used only for an energy with no ZPE or enthalpy of its
    own level, as H - E added to the job's energy, and only when the map's E
    agrees with the job's within 0.1 kJ/mol (otherwise the system is reported
    and gets no geometry row).

    With `supersede` (the reason, e.g. "lowest conformer from B2PLYP
    geometries"), a record whose key is already stored with different values
    replaces them, the old values kept in the ``superseded`` table, instead of
    being logged as a differing duplicate.
    With `force` as well, values within the duplicate tolerance are replaced too
    (see :meth:`FragmentStore.supersede`).

    The same properties also fill the geometry and energy tables
    (:mod:`.geometry_store`): an energy property with a ZPE or enthalpy of the
    same level makes a geometry row at that level (the configuration's
    coordinates, its energy, ZPE and H, and the frequencies, symmetry number
    and moments of inertia when stored as ``frequencies``, ``symmetry
    number`` and ``moments of inertia`` properties of the same level), and
    every energy property makes an energy row on the configuration's geometry.
    An energy whose ``calculation`` record names a different geometry is
    refused (the pairing guard) and reported in "skipped".

    With `structure_check` (the default) a structure whose bonds, perceived
    again from its coordinates, are not those of its species, or that has atoms
    too close together, is refused (see :func:`check_structure`). A species
    whose optimization did not converge is refused, and one with no record of
    it is refused only with `require_converged` (see
    :func:`harvest_configuration`).

    With `species` (SMILES, e.g. the job's own list of the species it could not
    write itself) only those species are harvested; the others are reported in
    "skipped". A system without the prefix is then harvested if its structure
    is one of the listed species (by canonical SMILES, whatever its name): a
    species the step computed in place keeps its system's name, as the
    species-only path and a CBH target do. Such a structure is as the job
    computed it, not necessarily the lowest conformer: unless the species
    :func:`is_rigid`, it is stored as the conformer ``as given: <job>/<system
    name>``, in the geometry and energy tables only, never at the default key.

    Every system that is not harvested is reported in "skipped", with the
    reason.

    Returns {"inserted": n, "duplicate": n, "logged": n, "superseded": n,
    "skipped": [reasons], "geometry": {outcome: n}, "energy": {outcome: n}},
    the first four counting the fragment rows.
    """
    job_directory = Path(job_directory).expanduser().resolve()
    path = job_directory / database
    if not path.exists():
        raise FileNotFoundError(f"No {database} in {job_directory}")
    try:
        from molsystem import SystemDB
    except ImportError:  # pragma: no cover
        raise ImportError(
            "Harvesting a job needs molsystem (pip install molsystem), which reads "
            "the job's database."
        )
    job_id = None
    try:
        text = (job_directory / "job_data.json").read_text()
        if text.startswith("!"):  # SEAMM's header line, "!MolSSI job_data 1.0"
            text = text.split("\n", 1)[1] if "\n" in text else ""
        job_id = json.loads(text).get("job id")
    except (OSError, ValueError, AttributeError):
        pass
    job = f"{job_id}:{job_directory}" if job_id is not None else str(job_directory)

    counts = new_counts()
    wanted = None
    if species is not None:
        wanted = set()
        for smiles in species:
            try:
                from .atct import canonical_smiles

                wanted.add(canonical_smiles(smiles))
            except Exception:
                wanted.add(smiles)
    if tables not in ("all", "geometry"):
        raise ValueError(f"tables must be 'all' or 'geometry', not '{tables}'")

    db = SystemDB(filename=f"file:{path}?mode=ro")
    try:
        for system in db.get_systems():
            mapped = None
            as_given = False
            if species_map is not None:
                mapped = species_map.get((str(job_id), system.name)) or (
                    species_map.get((None, system.name))
                )
                if mapped is None:
                    counts["skipped"].append(f"{system.name}: not in the species map")
                    continue
                species = mapped["species"]
            elif system.name.startswith(name_prefix):
                species = system.name[len(name_prefix) :].strip()
            elif all_systems:
                species = system.name.strip()
            elif wanted is not None:
                # A species the job computed in place keeps its system's name
                # (the species-only path, a CBH target): it is the listed species
                # whose SMILES its structure has
                species, why = _listed_species_of(system, wanted)
                if species is None:
                    counts["skipped"].append(f"{system.name}: {why}")
                    continue
                as_given = True
            else:
                counts["skipped"].append(
                    f"{system.name}: not a CBH species (no '{name_prefix}' prefix) "
                    "and no list of species to match it against"
                )
                continue
            if mapped is None:
                try:  # the store is keyed on RDKit's canonical SMILES
                    from .atct import canonical_smiles

                    species = canonical_smiles(species)
                except Exception:
                    pass
            if wanted is not None and species not in wanted:
                counts["skipped"].append(
                    f"{system.name}: not in the job's list of species to harvest"
                )
                continue
            configuration = system.configuration
            if mapped is not None and mapped.get("configuration name"):
                try:
                    cid = system.get_configuration_id(mapped["configuration name"])
                    configuration = system.get_configuration(cid)
                except Exception:
                    counts["skipped"].append(
                        f"{system.name}: no configuration named "
                        f"'{mapped['configuration name']}'"
                    )
                    continue
            charge = configuration.charge
            multiplicity = configuration.spin_multiplicity or 1
            conformer = ""
            if mapped is not None:
                if mapped.get("charge"):
                    charge = int(mapped["charge"])
                if mapped.get("multiplicity"):
                    multiplicity = int(mapped["multiplicity"])
                conformer = mapped.get("conformer label") or ""
            system_tables = tables
            provenance = None
            if as_given and not is_rigid(species):
                # Computed as given, not as its lowest conformer: never the
                # default key, which would pre-empt the lowest for every later
                # CBH (Paul 2026-12-02, option B). The fragment table has no
                # conformer, so only the geometry and energy tables
                where = job_id if job_id is not None else job_directory.name
                conformer = f"{AS_GIVEN}{where}/{system.name}"
                system_tables = "geometry"
                provenance = (
                    AS_GIVEN_MINIMUM
                    if _optimized_and_converged(configuration.properties)
                    else AS_GIVEN_NOT_A_MINIMUM
                )
            harvest_configuration(
                store,
                configuration,
                species,
                charge=charge,
                multiplicity=multiplicity,
                conformer=conformer,
                job=job,
                mapped=mapped,
                label=system.name,
                energy=energy,
                zpe=zpe,
                enthalpy=enthalpy,
                fingerprint=fingerprint,
                frequency_fingerprint=frequency_fingerprint,
                supersede=supersede,
                force=force,
                tables=system_tables,
                structure_check=structure_check,
                require_converged=require_converged,
                conformer_provenance=provenance,
                counts=counts,
            )
    finally:
        db.close()
    return counts


def _geometry_hash_of_row(store, row):
    """The geometry hash of a geometry row of the store (the local layer of a
    two-layer store, where harvests write), or None if it cannot be read."""
    if row is None:
        return None
    try:
        db = getattr(store, "local", store)._connect(create=True)
        found = db.execute(
            "SELECT geometry_hash FROM geometry WHERE id = ?", (int(row),)
        ).fetchone()
    except (AttributeError, TypeError, ValueError, sqlite3.Error):
        return None
    return found[0] if found is not None else None


def structure_smiles(configuration):
    """(canonical SMILES, SMILES) of a configuration's structure, found from its
    bonds; the canonical one is None if RDKit cannot read it. Raises if molsystem
    cannot make the SMILES."""
    from .atct import canonical_smiles

    if configuration.n_atoms == 1 and not _has_bondset(configuration):
        # An atom has no bond set, and molsystem would add one, which a job
        # database opened read-only refuses: its SMILES is the element's
        (symbol,) = configuration.atoms.symbols
        charge = configuration.charge or 0
        sign = "" if charge == 0 else ("+" if charge > 0 else "-")
        count = "" if abs(charge) < 2 else str(abs(charge))
        smiles = f"[{symbol}{sign}{count}]"
    else:
        smiles = configuration.to_smiles(canonical=True, isomeric=True)
    return canonical_smiles(smiles), smiles


def _listed_species_of(system, wanted):
    """(species, None) for a system whose name is not its species: the one of
    the `wanted` canonical SMILES that its current configuration's structure
    has, or (None, why). Without stereo when the structure's own stereo matches
    none of them, but only if exactly one matches then."""
    from .atct import canonical_smiles

    try:
        perceived, smiles = structure_smiles(system.configuration)
    except Exception as e:
        return None, f"not a CBH species, and its SMILES could not be found ({e})"
    if perceived is None:
        return None, f"not a CBH species, and RDKit cannot read its SMILES {smiles}"
    if perceived in wanted:
        return perceived, None
    flat = canonical_smiles(perceived, stereo=False)
    matches = [w for w in wanted if canonical_smiles(w, stereo=False) == flat]
    if len(matches) == 1:
        return matches[0], None
    return None, (
        f"not a CBH species, and its structure ({perceived}) is not in the job's "
        "list of species to harvest"
    )


def _has_bondset(configuration):
    """Whether the configuration has a bond set, found without creating one."""
    cursor = configuration.system_db.db.cursor()
    cursor.execute(
        "SELECT bondset FROM configuration WHERE id = ?", (configuration.id,)
    )
    row = cursor.fetchone()
    return row is not None and row[0] is not None


def new_counts():
    """The tallies of a harvest (see :func:`harvest_job`)."""
    return {
        "inserted": 0,
        "duplicate": 0,
        "logged": 0,
        "superseded": 0,
        "quarantined": 0,
        "no convergence record": 0,
        "skipped": [],
        "geometry": {},
        "energy": {},
    }


def _thermal_from_map(mapped, E):
    """(ZPE, H, symmetry number) from a species map's row, or None; raises
    ValueError if the map's energy is not the job's."""
    if mapped is None:
        return None
    try:
        zpe = float(mapped["ZPE (kJ/mol)"])
        h = float(mapped["H298 (kJ/mol)"])
        e = float(mapped["E (kJ/mol)"])
    except (KeyError, TypeError, ValueError):
        return None
    if abs(e - E) > DUPLICATE_TOLERANCE:
        raise ValueError(
            f"the species map's E ({e:.3f} kJ/mol) is not the job's ({E:.3f})"
        )
    try:
        symmetry = int(mapped["symmetry number"])
    except (KeyError, TypeError, ValueError):
        symmetry = None
    return zpe, E + (h - e), symmetry


def _imaginary_modes(properties, pattern="frequencies#*#*"):
    """The largest imaginary mode (cm^-1, as a positive number) among the
    frequencies stored on a configuration, or 0.0."""
    try:
        values = properties.get(pattern=pattern, match="glob")
    except Exception:  # pragma: no cover
        return 0.0
    worst = 0.0
    for value in (values or {}).values():
        if isinstance(value, dict):
            value = value.get("value")
        if isinstance(value, str):
            try:
                value = json.loads(value)
            except ValueError:
                continue
        for f in value or []:
            try:
                worst = max(worst, -float(f))
            except (TypeError, ValueError):
                continue
    return worst


#: The property in which the Thermochemistry step records whether a species'
#: optimization converged: "yes", "no" or "not optimized"
CONVERGED_PROPERTY = "optimization converged"


#: The values of an "optimization converged" record that mean it did not: the
#: Thermochemistry step's "no", and the 0 or False of a code's own record (ORCA
#: stores an integer 0 or 1)
NOT_CONVERGED = {"no", "0", "0.0", "false"}
#: ... and those that mean an optimization ran and converged ("not optimized" is
#: neither)
CONVERGED = {"yes", "1", "1.0", "true"}


def _optimized_and_converged(properties, pattern=CONVERGED_PROPERTY + "#*#*"):
    """Whether a configuration's optimization ran and converged: a record says
    so ("yes", 1) and none says it did not."""
    try:
        values = properties.get(pattern=pattern, match="glob")
    except Exception:  # pragma: no cover
        return False
    found = False
    for value in (values or {}).values():
        if isinstance(value, dict):
            value = value.get("value")
        text = str(value).strip().lower()
        if text in NOT_CONVERGED:
            return False
        if text in CONVERGED:
            found = True
    return found


def _optimized_at_level_of(properties, energy_name):
    """Whether the structure was optimized, and converged, at the level of the
    energy `energy_name` (``total energy#<step>#<model>``): its ``optimization
    converged#<step>#<model>`` record says so."""
    parts = str(energy_name).split("#", 2)
    if len(parts) != 3:
        return False
    step, model = (glob.escape(part) for part in parts[1:])
    return _optimized_and_converged(
        properties, pattern=f"{CONVERGED_PROPERTY}#{step}#{model}"
    )


def _converged(properties, pattern=CONVERGED_PROPERTY + "#*#*"):
    """Whether the optimization of a configuration converged: False if any
    record says it did not ("no", 0 or False, see NOT_CONVERGED), True if one
    says "yes", 1 or "not optimized", None when there is no record (results from
    before it was recorded)."""
    try:
        values = properties.get(pattern=pattern, match="glob")
    except Exception:  # pragma: no cover
        return None
    if not values:
        return None
    result = True
    for value in values.values():
        if isinstance(value, dict):
            value = value.get("value")
        if str(value).strip().lower() in NOT_CONVERGED:
            result = False
    return result


def harvest_configuration(
    store,
    configuration,
    species,
    *,
    charge=None,
    multiplicity=None,
    conformer="",
    job=None,
    mapped=None,
    label=None,
    energy="total energy#*#*",
    zpe="ZPE#*#*",
    enthalpy="H(298.15 K)#*#*",
    fingerprint="settings fingerprint#*#*",
    frequency_fingerprint="frequency fingerprint#*#*",
    supersede=None,
    force=False,
    tables="all",
    structure_check=True,
    write_back=False,
    require_converged=False,
    conformer_provenance=None,
    counts=None,
):
    """Put one configuration's species into the store: what :func:`harvest_job`
    does for each system of a job, and what the Thermochemistry step does for
    each species it computes (write-back).

    Every energy property matching `energy` gives a fragment row (unless
    `tables` is "geometry") and an energy row on the configuration's geometry,
    and, with the ZPE or enthalpy of the same level, a geometry row. See
    :func:`harvest_job` for the properties read and the guards.

    A geometry with an imaginary mode beyond ``IMAGINARY_TOLERANCE`` is
    refused, with every energy on it, in a harvest as in a write-back, as is
    one whose optimization did not converge (the ``optimization converged``
    property is "no"). A configuration with no such record (results from
    before it was recorded) is taken and counted in "no convergence record",
    unless `require_converged`, when it is refused. A key
    held by a row quarantined by hand (``UNUSABLE: <reason>``) keeps it: the
    attempt is logged and reported, "quarantined" in the tallies, and only an
    explicit `supersede` (a person's decision, with a reason) replaces it.

    `write_back` adds the rule for results written by a running job:

    * a geometry lower in E + ZPE by more than 0.1 kJ/mol than every stored
      conformer of the species at its level, and structurally distinct from
      each (RMSD above ``CONFORMER_RMSD`` Å), is added as a new conformer
      ``auto:<geometry hash>`` instead of being only logged; lookups use the
      lowest.

    `conformer_provenance` is stored with the geometry row (for a structure as
    given, whether it is a known minimum; see :data:`AS_GIVEN_MINIMUM`).

    Returns the tallies, `counts` updated in place when given.
    """
    from .geometry_store import IMAGINARY_TOLERANCE

    if counts is None:
        counts = new_counts()
    name_for = label or species
    # What this call did with each row, for the store's writeback_log
    log = []

    def note(table, outcome, row=None, reason=None, which=None):
        log.append(
            {
                "job": job,
                "species": species,
                "charge": charge,
                "multiplicity": multiplicity,
                "conformer": conformer if which is None else which,
                "table_name": table,
                "row": row,
                "outcome": outcome,
                "reason": reason,
            }
        )

    def finish():
        try:
            store.log_writes(log, kind="write-back" if write_back else "harvest")
        except Exception as e:  # the log never fails the harvest
            logger.warning(f"Could not write the fragment store's log: {e}")
        return counts

    if charge is None:
        charge = configuration.charge
    if multiplicity is None:
        multiplicity = configuration.spin_multiplicity or 1

    def tally(table, outcome):
        counts[table][outcome] = counts[table].get(outcome, 0) + 1

    properties = configuration.properties
    try:
        energies = properties.get(pattern=energy, match="glob")
    except Exception as e:  # pragma: no cover
        counts["skipped"].append(f"{species}: {e}")
        return counts
    if not energies:
        counts["skipped"].append(f"{species}: no property matching '{energy}'")
        return counts
    symbols = configuration.atoms.symbols
    coordinates = configuration.atoms.get_coordinates(fractionals=False)
    ghash = geometry_hash(symbols, coordinates)
    try:
        atomic_numbers = configuration.atoms.atomic_numbers
    except Exception:  # pragma: no cover
        atomic_numbers = None
    fingerprint_hash = hash_geometry(symbols, coordinates, atomic_numbers)

    if structure_check:
        notes = []
        problem = check_structure(
            symbols, coordinates, species, charge, multiplicity, notes=notes
        )
        if problem is None and notes:
            # A hypervalent species (its SMILES needs RDKit's valence rules
            # relaxed) stays out of the store for now: its multiplicity comes
            # from the SMILES route, which was wrong for F[Cl]F before 2026.12.2
            # (science, 2026-12-02)
            problem = f"not stored: {notes[0]}"
        if problem:
            counts["skipped"].append(f"{name_for}: refused, {problem}")
            note(None, "refused", reason=problem)
            return finish()
    worst = _imaginary_modes(properties)
    if worst > IMAGINARY_TOLERANCE:
        reason = f"an imaginary mode of {worst:.0f}i cm^-1"
        counts["skipped"].append(f"{name_for}: refused, {reason}")
        note(None, "refused", reason=reason)
        return finish()
    converged = _converged(properties)
    if converged is False or (converged is None and require_converged):
        reason = (
            "its optimization did not converge"
            if converged is False
            else "no record of whether its optimization converged"
        )
        counts["skipped"].append(f"{name_for}: refused, {reason}")
        note(None, "refused", reason=reason)
        return finish()
    if converged is None:
        counts["no convergence record"] = counts.get("no convergence record", 0) + 1

    # The fragment-table rows wait until every level is read: an energy alone
    # is keyed on the level of the geometry it was computed on, the frequency
    # level of the configuration's thermal data
    fragment_rows = []
    # ... and the energy rows until the geometry rows are written
    energy_rows = []
    geometry_not_stored = []  # (row, its geometry hash, outcome)

    def put_fragments():
        thermal = {r["frequency_fingerprint"] for r, _ in fragment_rows}
        thermal.discard("")
        if len(thermal) == 1:
            level = next(iter(thermal))
        else:
            # none, or several: the geometry table's level for this geometry
            level = ""
            try:
                found = {
                    g["frequency_fingerprint"]
                    for g in store._connect(create=True).execute(
                        "SELECT frequency_fingerprint FROM geometry WHERE "
                        "geometry_hash = ?",
                        (fingerprint_hash,),
                    )
                }
            except sqlite3.Error:
                found = set()
            if len(found) == 1:
                level = next(iter(found))
        for record, name in fragment_rows:
            if not record["frequency_fingerprint"]:
                # No thermal data: the geometry table's or the thermal data's
                # level, or, for an energy at the level the structure was
                # optimized at (a run without thermal corrections), that
                # energy's own fingerprint
                own = _optimized_at_level_of(configuration.properties, name)
                record["geometry_level"] = level or (
                    record["energy_fingerprint"] if own else ""
                )
            if supersede:
                outcome = store.supersede(record, supersede, force=force)
                counts["duplicate" if outcome == "unchanged" else outcome] += 1
            else:
                outcome = store.put(record)
                counts[outcome] += 1
                note("fragment", outcome, reason=name)
                if outcome == "quarantined":
                    counts["skipped"].append(
                        f"{name_for} ({name}): the stored record is quarantined; "
                        "kept it (releasing it needs a person: supersede with a "
                        "reason)"
                    )

    for name, value in energies.items():
        if isinstance(value, dict):
            value = value["value"]
        fields = name.split("#")
        model = fields[2] if len(fields) > 2 else None
        suffix = "#" + "#".join(fields[1:]) if len(fields) > 1 else ""
        E = _to_kj(value, properties.units(name))
        zpe_name = zpe.split("#")[0] + suffix if suffix else zpe
        h_name = enthalpy.split("#")[0] + suffix if suffix else enthalpy
        ZPE = _property(properties, zpe_name)
        H = _property(properties, h_name)
        fp = _text_property(
            properties, fingerprint.split("#")[0] + suffix if suffix else None
        )
        mapped_symmetry = None
        from_map = False
        if ZPE is None and H is None:
            try:
                found = _thermal_from_map(mapped, E)
            except ValueError as e:
                counts["skipped"].append(f"{name_for}: {e}")
                found = None
            if found is not None:
                ZPE = (zpe_name, found[0])
                H = (h_name, found[1])
                mapped_symmetry = found[2]
                from_map = True
        ffp = _text_property(
            properties,
            (frequency_fingerprint.split("#")[0] + suffix if suffix else None),
        )

        # The calculation record: program, version, geometry
        def extra(base, kind="json"):
            if not suffix:
                return None
            full = base + suffix
            try:
                if not properties.exists(full):
                    return None
                value = properties.get(full)
            except Exception:
                return None
            if isinstance(value, dict) and full in value:
                value = value[full]  # {name: {"value": ...}}
            if isinstance(value, dict) and "value" in value:
                value = value["value"]
            if kind == "json" and isinstance(value, str):
                try:
                    value = json.loads(value)
                except ValueError:
                    return None
            return value

        calculation = extra("calculation")
        # The parts of the energy (HF, correlation, ...) as the program reported
        # them, kept with the energy row (its byproducts)
        byproducts = extra("energy parts")
        if not isinstance(byproducts, dict):
            byproducts = None
        calc_geometry = (
            calculation.get("geometry fingerprint")
            if isinstance(calculation, dict)
            else None
        )
        # The pairing guard, before any row is made: an energy computed on another
        # geometry (e.g. by an earlier optimization whose properties stayed with
        # the configuration) belongs in no table with this geometry -- neither
        # the energy table, nor the fragment table, nor as a geometry row
        if calc_geometry and calc_geometry != fingerprint_hash:
            reason = (
                "The energy was computed on a different geometry "
                f"({calc_geometry}) from the one it would be stored with "
                f"({fingerprint_hash})."
            )
            counts["skipped"].append(f"{species} ({name}): {reason}")
            note("energy", "refused", reason=reason)
            continue
        program = version = None
        if isinstance(calculation, dict):
            program = calculation.get("program")
            version = calculation.get("version")
        # A frequency correction (e.g. PM7's, seamm_thermochemistry
        # .frequency_corrections) changes the ZPE and H: its tag is part of the
        # frequency fingerprint, so corrected and uncorrected thermal data never
        # share a key -- also when the program gave no fingerprint
        correction = extra("frequency correction", kind="str")
        if (
            isinstance(correction, str)
            and correction
            and (ZPE or H)
            and not (ffp or "").endswith(f"+{correction}")
        ):
            ffp = f"{ffp or _unverified(model, version, program)}+{correction}"
        # A scaled ZPE (and the H built on it) is stored unscaled
        if (ZPE is not None or H is not None) and not from_map:
            (ZPE, H), problem = _unscale_zpe(properties, suffix, ZPE, H, correction)
            if problem is not None:
                counts["skipped"].append(f"{name_for}: refused, {problem}")
                note(None, "refused", reason=problem)
                continue
        record = FragmentRecord.make(
            species,
            charge=charge,
            multiplicity=multiplicity,
            E=E,
            ZPE=ZPE[1] if ZPE else None,
            H=H[1] if H else None,
            energy_fingerprint=fp,
            frequency_fingerprint=ffp,
            model_chemistry=model,
            program=program,
            version=version,
            geometry_hash=ghash,
            job=job,
            configuration=configuration.id,
            source=name,
        )
        if tables != "geometry":
            fragment_rows.append((record, name))

        if ZPE or H:
            symmetry = extra("symmetry number", kind="int")
            if symmetry is None:
                symmetry = mapped_symmetry
            try:
                geometry = GeometryRecord.make(
                    species,
                    symbols,
                    coordinates,
                    charge=charge,
                    multiplicity=multiplicity,
                    conformer=conformer,
                    # Thermal corrections from the map were computed with
                    # the energy's own calculation
                    frequency_fingerprint=ffp or (fp if from_map else None),
                    optimization_fingerprint=fp,
                    model_chemistry=model,
                    program=program,
                    version=version,
                    E=E,
                    ZPE=ZPE[1] if ZPE else None,
                    H=H[1] if H else None,
                    frequencies=extra("frequencies"),
                    symmetry_number=(int(symmetry) if symmetry is not None else None),
                    moments=extra("moments of inertia"),
                    conformer_provenance=conformer_provenance,
                    atomic_numbers=atomic_numbers,
                    geometry_hash=fingerprint_hash,
                    job=job,
                    configuration=configuration.id,
                    source=name,
                )
                if supersede:
                    outcome, row = store.supersede_geometry(
                        geometry, supersede, force=force
                    )
                elif write_back:
                    outcome, row = store.put_geometry_conformer(geometry)
                else:
                    outcome, row = store.put_geometry(geometry)
                tally("geometry", outcome)
                note("geometry", outcome, row, name, which=geometry["conformer"])
                kept = _geometry_hash_of_row(store, row)
                if kept is not None and kept != fingerprint_hash:
                    geometry_not_stored.append((row, kept, outcome))
            except PairingError as e:
                counts["skipped"].append(f"{species}: {e}")
                note("geometry", "refused", reason=str(e))
        try:
            energy_row = EnergyRecord.make(
                fingerprint_hash,
                E,
                energy_fingerprint=fp,
                calculation_geometry=calc_geometry,
                model_chemistry=model,
                program=program,
                version=version,
                byproducts=byproducts,
                job=job,
                configuration=configuration.id,
                source=name,
            )
        except PairingError as e:
            counts["skipped"].append(f"{species} ({name}): {e}")
            note("energy", "refused", reason=str(e))
            continue
        energy_rows.append((energy_row, name))

    # The energy rows wait for the geometry rows, so that each links to its
    # geometry whatever the order of the properties. When the configuration's
    # geometry was not stored -- the store kept another structure at its key
    # (the same minimum again, or a structure it already had values for) --
    # its energies are on a geometry the store does not hold, where no lookup
    # finds them: they are left out, and reported.
    if geometry_not_stored:
        row, kept, outcome = geometry_not_stored[0]
        reason = (
            f"its geometry ({fingerprint_hash}) was not stored: the store kept "
            f"geometry row {row} ({kept}) at its key ({outcome}), so its "
            "energies, computed on another structure, are not stored either"
        )
        for energy_row, name in energy_rows:
            counts["skipped"].append(f"{species} ({name}): {reason}")
            note("energy", "refused", reason=reason)
        energy_rows = []
    for energy_row, name in energy_rows:
        if supersede:
            outcome, row = store.supersede_energy(energy_row, supersede, force=force)
        else:
            outcome, row = store.put_energy(energy_row)
        tally("energy", outcome)
        note("energy", outcome, row, name)
    put_fragments()
    return finish()


# -- the structure guard and conformers ---------------------------------------

#: Two geometries of a species closer than this (Å, symmetry-aware RMSD after
#: alignment) are the same minimum, not two conformers
CONFORMER_RMSD = 0.05


#: The covalent-radius factors at which bonds are perceived, after RDKit's default
#: (see :func:`check_structure`): the tighter ones keep the diagonals of strained
#: four-membered rings and cages (1.8-2.1 Å) from reading as bonds, the looser
#: ones keep long real bonds (N-N 1.75 Å, Cl-O 1.9 Å)
COVALENT_FACTORS = (1.15, 1.2, 1.25, 1.3, 1.4, 1.5)


def _perceive(symbols, coordinates, cov_factor=None):
    """An RDKit molecule with the bonds perceived from the coordinates
    (connectivity only): RDKit's default, or from covalent radii times
    `cov_factor`. None if the coordinates cannot be read."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    lines = [str(len(symbols)), ""]
    for s, (x, y, z) in zip(symbols, coordinates):
        lines.append(f"{s} {float(x):.6f} {float(y):.6f} {float(z):.6f}")
    mol = Chem.MolFromXYZBlock("\n".join(lines) + "\n")
    if mol is None:
        return None
    if mol.GetNumAtoms() > 1:
        if cov_factor is None:
            rdDetermineBonds.DetermineConnectivity(mol)
        else:
            rdDetermineBonds.DetermineConnectivity(
                mol, useVdw=True, covFactor=float(cov_factor)
            )
    return mol


def _skeleton(mol):
    """A canonical text of a molecule's graph: elements and connections only,
    no bond orders, charges or hydrogen counts beyond the explicit atoms."""
    from rdkit import Chem

    m = Chem.RWMol()
    for atom in mol.GetAtoms():
        a = Chem.Atom(atom.GetAtomicNum())
        a.SetNoImplicit(True)
        m.AddAtom(a)
    for bond in mol.GetBonds():
        m.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
    m = m.GetMol()
    m.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(m)
    return Chem.MolToSmiles(m, canonical=True)


def electron_count(mol):
    """The electrons of an RDKit molecule: its atomic numbers, hydrogens
    (explicit or implicit) included, less its formal charge."""
    from rdkit import Chem

    n = sum(a.GetAtomicNum() + a.GetTotalNumHs() for a in mol.GetAtoms())
    return n - Chem.GetFormalCharge(mol)


def check_structure(
    symbols, coordinates, species, charge=None, multiplicity=None, notes=None
):
    """Why a structure is not one of its species, or None if it is.

    The bonds are perceived again from the coordinates, not taken from the
    structure's own (which came from the SMILES it was built from), so a
    species that rearranged while it was optimized is caught. The graph
    (elements and connections) must be that of `species`, whose formal charge
    must be `charge` and whose radical electrons must have the parity of the
    unpaired electrons of `multiplicity`; and no atoms may be
    too close together (:func:`molsystem.vsepr.check_contacts`, which also
    catches ligands of a hypervalent centre on top of each other). Without RDKit
    nothing is checked.

    A SMILES that RDKit's valence rules refuse because of a hypervalent centre
    (FBr(F)F, FCl(F)(F)(F)(F)(F)F, Cl[Cl-]Cl, F[Cl]F) is read with them relaxed
    (:func:`.smiles.mol_from_smiles`) and checked in the same way. The
    multiplicity is judged by the parity of the electrons, which needs no
    radical perception. That it was read so is said in `notes` (a list, if
    given) and logged; it is not a problem. Only a SMILES that cannot be read
    at all is.
    """
    try:
        from rdkit import Chem
    except ImportError:  # pragma: no cover
        return None
    from .smiles import mol_from_smiles

    try:
        reference = Chem.MolFromSmiles(species)
    except Exception:
        reference = None
    if reference is None:
        # RDKit's valence rules refuse hypervalent centres: read it with them
        # relaxed, as the CBH does
        try:
            reference = mol_from_smiles(species)
        except Exception:
            reference = None
        if reference is None:
            return f"the species {species} is not a SMILES RDKit can read"
        note = (
            f"RDKit's valence rules do not accept {species} (a hypervalent "
            "centre), so it was checked with them relaxed"
        )
        logger.info(note)
        if notes is not None:
            notes.append(note)
    if charge is not None and Chem.GetFormalCharge(reference) != int(charge):
        return (
            f"the charge {charge} is not that of {species} "
            f"({Chem.GetFormalCharge(reference)})"
        )
    if multiplicity is not None:
        # Only the parity is fixed by the species: unpaired electrons may pair (a
        # singlet carbene or silylene, BH, singlet O2) or not, but an odd number
        # of electrons always leaves one unpaired. Which spin state is the ground
        # state is another check (store_tools.ground_state_multiplicity). The
        # parity comes from the electrons, not from RDKit's radicals, which it
        # does not perceive on a hypervalent centre (F[Cl]F)
        electrons = electron_count(reference)
        unpaired = int(multiplicity) - 1
        if unpaired < 0 or (unpaired - electrons) % 2:
            return (
                f"the multiplicity {multiplicity} does not fit {species} "
                f"({electrons} electrons)"
            )
    reference = Chem.AddHs(reference)
    symbols = [str(s).rstrip(":").strip().capitalize() for s in symbols]
    if sorted(symbols) != sorted(a.GetSymbol() for a in reference.GetAtoms()):
        return f"the atoms are not those of {species}"
    # The bonds must be the species' at RDKit's default or at one of the
    # covalent-radius factors: strained rings and cages, or long bonds, can be
    # misread at any one, but a rearranged structure is wrong at all of them
    wanted = _skeleton(reference)
    mol = None
    for factor in (None,) + COVALENT_FACTORS:
        try:
            trial = _perceive(symbols, coordinates, factor)
        except Exception:  # pragma: no cover
            continue
        if trial is not None and _skeleton(trial) == wanted:
            mol = trial
            break
    if mol is None:
        return (
            f"its bonds, perceived from the coordinates, are not those of {species} "
            "(it may have rearranged while it was optimized)"
        )
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    return _contacts(symbols, coordinates, bonds)


#: The least distance (Å) between two fluorines on the same atom. Real ones are
#: 2.12 Å or more apart (CF4 2.16, NF3 2.13, CF2= 2.17, PF6- 2.27); molsystem's
#: 2.2 Å for fluorines applies to those that do not share an atom.
GEMINAL_F_F = 2.0


def _contacts(symbols, coordinates, bonds):
    """Atoms too close together, as molsystem.vsepr.check_contacts judges them
    (its limits for atoms more than two bonds apart, and for fluorines), except
    that two fluorines on the same atom need only ``GEMINAL_F_F``. Returns why,
    or None."""
    try:
        from molsystem.vsepr import MIN_F_F, MIN_HEAVY, MIN_WITH_H
    except ImportError:  # pragma: no cover - an older molsystem
        MIN_F_F, MIN_HEAVY, MIN_WITH_H = 2.2, 1.8, 1.2
    import numpy as np

    n = len(symbols)
    neighbors = [set() for _ in range(n)]
    for i, j in bonds:
        neighbors[i].add(j)
        neighbors[j].add(i)
    xyz = np.asarray(coordinates, dtype=float)
    problems = []
    for i in range(n):
        for j in range(i + 1, n):
            if j in neighbors[i]:
                continue
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            shared = bool(neighbors[i] & neighbors[j])
            if symbols[i] == "F" and symbols[j] == "F":
                limit = GEMINAL_F_F if shared else MIN_F_F
            elif shared:
                continue  # 1-3 pairs are set by the bond angle
            else:
                limit = MIN_WITH_H if "H" in (symbols[i], symbols[j]) else MIN_HEAVY
            if d < limit:
                problems.append((i, j, d, limit))
    if not problems:
        return None
    return "atoms too close together: " + ", ".join(
        f"{symbols[i]}{i + 1}-{symbols[j]}{j + 1} {d:.2f} Å (< {limit})"
        for i, j, d, limit in problems[:5]
    )


def conformer_rmsd(symbols_a, coordinates_a, symbols_b, coordinates_b):
    """The symmetry-aware RMSD (Å) of two geometries of a species after the best
    alignment, or None if it cannot be found.

    Only atoms equivalent by the molecule's graph are swapped. RDKit's option to
    treat the terminal atoms of conjugated groups as equivalent (the two O of an
    acid group) is off, so two rotamers of a COOH are different conformers."""
    try:
        from rdkit.Chem import rdMolAlign

        a = _perceive(symbols_a, coordinates_a)
        b = _perceive(symbols_b, coordinates_b)
        if a is None or b is None:
            return None
        return float(
            rdMolAlign.GetBestRMS(
                a, b, maxMatches=10000, symmetrizeConjugatedTerminalGroups=False
            )
        )
    except Exception:
        return None


#: The embeddings :func:`is_rigid` makes, their random seed, and the RMSD (Å,
#: hydrogens included, after MMFF) within which they are one minimum. Fixed, so
#: the classification is reproducible (Science, 2026-12-02)
RIGID_EMBEDDINGS = 20
RIGID_SEED = 0xF00D
RIGID_RMSD = 0.1

#: A rotor that makes no conformers: a symmetric top, an atom with three identical
#: terminal neighbours (CH3, CF3, NH3+, SiH3, CCl3)
_SYMMETRIC_TOP = (
    "[$([X4](-[#1])(-[#1])-[#1]),$([X4](-[F])(-[F])-[F]),$([X4](-[Cl])(-[Cl])-[Cl]),"
    "$([X4](-[Br])(-[Br])-[Br]),$([X4](-[I])(-[I])-[I])]"
)


def rigid_reasons(smiles):
    """Why a species is not rigid: it has more than one conformer, so a
    structure of it taken as given need not be its lowest (see :func:`is_rigid`).
    Empty if it is rigid.

    Not rigid is a species with a rotatable bond (RDKit's non-strict count with
    the hydrogens explicit, so OH, NH and COOH rotors count; a bond to a
    symmetric top such as CH3 or CF3 makes no conformers and does not), a
    non-aromatic ring of four atoms or more, or embeddings (``RIGID_EMBEDDINGS``
    ETKDG embeddings with seed ``RIGID_SEED``, optimized with MMFF or else UFF)
    that are not all one minimum (:func:`conformer_rmsd` within ``RIGID_RMSD``
    Å, hydrogens included). Atoms and diatomics are rigid. A species of more than
    one molecule or ion (a cluster, an ion pair of more than two atoms) is not:
    the arrangement of its parts has many minima, and comparing its embeddings
    would mean trying every way of swapping its identical parts. A species that
    cannot be read or embedded is not."""
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError:  # pragma: no cover
        return ["RDKit is not available to check it"]
    from .smiles import mol_from_smiles

    mol = mol_from_smiles(smiles)
    if mol is None:
        return [f"RDKit cannot read {smiles}"]
    try:
        mol = Chem.AddHs(mol)
    except Exception:
        mol = Chem.AddHs(mol, addCoords=False)
    if mol.GetNumAtoms() <= 2:
        return []
    parts = len(Chem.GetMolFrags(mol))
    if parts > 1:
        # Never embedded and compared: GetBestRMS over 7 identical MeCN and a Br-
        # ran for hours (job 6129's harvest, 2026-12-03)
        return [f"{parts} separate molecules or ions"]
    reasons = []
    rotor = Chem.MolFromSmarts("[!D1&!$(*#*)]-&!@[!D1&!$(*#*)]")
    top = Chem.MolFromSmarts(_SYMMETRIC_TOP)
    tops = {m[0] for m in mol.GetSubstructMatches(top)}
    rotors = [
        (i, j)
        for i, j in mol.GetSubstructMatches(rotor)
        if i not in tops and j not in tops
    ]
    if rotors:
        reasons.append(f"{len(set(map(frozenset, rotors)))} rotatable bond(s)")
    rings = mol.GetRingInfo()
    flexible = [
        ring
        for ring in rings.AtomRings()
        if len(ring) >= 4
        and not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring)
    ]
    if flexible:
        reasons.append(f"{len(flexible)} non-aromatic ring(s) of 4 atoms or more")
    if reasons:
        return reasons
    # The backstop: the embeddings must all be one minimum
    try:
        ids = list(
            AllChem.EmbedMultipleConfs(
                mol, numConfs=RIGID_EMBEDDINGS, randomSeed=RIGID_SEED
            )
        )
        if not ids:
            return ["it cannot be embedded"]
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
        else:
            AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=2000)
    except Exception as e:
        return [f"it cannot be embedded ({e})"]
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    first = mol.GetConformer(ids[0]).GetPositions().tolist()
    for i in ids[1:]:
        d = conformer_rmsd(
            symbols, first, symbols, mol.GetConformer(i).GetPositions().tolist()
        )
        if d is None or d > RIGID_RMSD:
            return ["its embeddings are not all one minimum"]
    return []


def is_rigid(smiles):
    """Whether a species has a single conformer (see :func:`rigid_reasons`): only
    then is a structure of it taken as given its lowest, and may it take the
    store's default (unlabelled) key."""
    return not rigid_reasons(smiles)


# -- where the store may be written --------------------------------------------

#: Filesystems on which SQLite's locking is reliable
LOCAL_FILESYSTEMS = {
    "apfs",
    "hfs",
    "zfs",
    "ext2",
    "ext3",
    "ext4",
    "xfs",
    "btrfs",
    "f2fs",
    "jfs",
    "tmpfs",
}


def filesystem_type(path):
    """(filesystem type, mount point) of the filesystem holding `path`, or
    (None, None) if it cannot be found."""
    import os
    import subprocess

    path = Path(path).expanduser()
    while not path.exists() and path != path.parent:
        path = path.parent
    real = os.path.realpath(path)
    mounts = []
    try:
        with open("/proc/mounts") as fd:
            for line in fd:
                fields = line.split()
                if len(fields) >= 3:
                    mounts.append((fields[1].replace("\\040", " "), fields[2]))
    except OSError:
        try:
            text = subprocess.run(
                ["mount"], capture_output=True, text=True, timeout=10
            ).stdout
        except Exception:
            return None, None
        for line in text.splitlines():
            # /dev/disk3s5 on /System/Volumes/Data (apfs, local, journaled)
            if " on " not in line or " (" not in line:
                continue
            rest = line.split(" on ", 1)[1]
            point, options = rest.rsplit(" (", 1)
            mounts.append((point, options.split(",")[0].strip()))
    best = None
    for point, kind in mounts:
        prefix = point.rstrip("/") + "/"
        if real == point or real.startswith(prefix) or point == "/":
            if best is None or len(point) > len(best[0]):
                best = (point, kind)
    if best is None:
        return None, None
    return best[1], best[0]


def store_is_writable(path=None):
    """(bool, reason): whether a running job may write the fragment store.

    Only on a local filesystem: SQLite's locking is unreliable on network and
    parallel filesystems (NFS, GPFS, Lustre). seamm.ini's ``[thermochemistry]``
    ``fragment-store-writable = auto | yes | no`` overrides the check.
    """
    import configparser

    from .db import _SEAMM_INI_PATH

    setting = "auto"
    try:
        if _SEAMM_INI_PATH.exists():
            parser = configparser.ConfigParser(interpolation=None)
            parser.read(_SEAMM_INI_PATH)
            setting = parser.get(
                "thermochemistry", "fragment-store-writable", fallback="auto"
            )
    except Exception:  # pragma: no cover
        pass
    setting = (setting or "auto").strip().lower()
    # Never a store from newer code, whatever the setting
    target = fragment_store_path(path)
    if target.exists():
        version = file_schema_version(target)
        if version is not None and version > SCHEMA_VERSION:
            return False, (
                f"at schema version {version}, newer than this "
                f"seamm-thermochemistry understands ({SCHEMA_VERSION}); update "
                "seamm-thermochemistry to write it"
            )
    if setting in ("yes", "true", "1"):
        return True, "fragment-store-writable = yes in seamm.ini"
    if setting in ("no", "false", "0"):
        return False, "fragment-store-writable = no in seamm.ini"
    kind, point = filesystem_type(fragment_store_path(path).parent)
    if kind is None:
        return False, "its filesystem could not be identified"
    if kind.lower() in LOCAL_FILESYSTEMS:
        return True, f"on a local {kind} filesystem"
    return False, f"on a {kind} filesystem ({point}), where SQLite is not safe"

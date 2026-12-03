# -*- coding: utf-8 -*-

"""Geometries and energies in the fragment store: a species' energy at one
level of theory on a geometry from another.

The ``fragment`` table holds E, ZPE and H of a species at one level of theory,
or at an energy level and a frequency level, with no geometry. Thermochemistry
often wants the energy at a costlier level (e.g. revDSD-PBEP86 or
CCSD(T)-F12) on the geometry and frequencies of a cheaper one (e.g.
r2SCAN-3c), and the same geometry serves several energy levels. Two tables hold
that:

``geometry``
    One row per conformer of a species at a geometry/frequency level. The key
    is (species, charge, multiplicity, frequency fingerprint, conformer
    label). The row holds the coordinates and their hash
    (:func:`seamm_util.fingerprint.geometry_fingerprint`), the energy, the
    unscaled ZPE and H(T) at that level, and when known the harmonic
    frequencies, the number of imaginary modes, the rotational symmetry number
    and the moments of inertia, so that H(T) at other temperatures (and later
    S and G) can be recomputed. ZPEs are stored unscaled; factors are applied
    at use.

``energy``
    One row per single-point energy on a geometry, keyed by the geometry's
    hash and the calculation's settings fingerprint. The hash, not the row id,
    is the key, so copies of the store on other hosts keep working; the row id
    of the geometry is kept as a convenience. Other results of the same
    calculation (e.g. the MP2 energy of a CCSD(T) run, or the (T) correction)
    go in ``byproducts``.

A composite energy (a recipe of several components) is never stored, only its
components; it is combined at use, as ZPE factors are applied at use, so a
corrected recipe or factor needs no recomputation.

Guards, applied when rows are written:

* An energy whose calculation recorded the geometry it ran on (its geometry
  fingerprint) must be on the geometry of the row it is attached to; otherwise
  it is refused.
* A geometry row is optimized and has its frequencies at one level: when the
  optimization's model chemistry is given it must be the frequency level's.
  (The settings fingerprints of the two may differ legitimately, e.g. a
  Hessian by finite differences converges the SCF more tightly, so the model
  chemistry and program are compared, and both fingerprints are kept.)
* A harvest or write-back refuses a geometry with an imaginary mode beyond
  ``IMAGINARY_TOLERANCE`` (cm⁻¹; smaller ones are taken as numerical noise).
  Rows with imaginary modes stored earlier stay, and :meth:`geometries` does
  not return them for reuse unless asked.

Writes follow the ``fragment`` table's rules: insert-or-ignore, a differing
duplicate (by more than 0.1 kJ/mol) logged in ``row_history`` and never
overwritten, and an explicit ``supersede`` with a reason that keeps the old
values in ``row_history``. A row quarantined by hand (``UNUSABLE: <reason>``)
is never replaced by a put: the attempt is logged in ``row_history`` (kind
"quarantined"), and only an explicit ``supersede`` releases it. A row can also
be *flagged* by hand (:meth:`GeometryEnergyMixin.flag`, an entry in
``row_history``): it keeps its values and lookups still return it, with the
flags in ``record["flags"]`` (e.g. "unverified source: ..." for a row whose
source configuration is gone); superseding its values clears the flags.

Model chemistries are stored as the bare model and the program, e.g.
``CMP@R2SCAN-3C`` and ``ORCA``, however they are given
(:func:`split_model_chemistry`): the ORCA sub-steps name a level
``CMP@R2SCAN-3C`` and the Model Chemistry step ``ORCA:CMP@R2SCAN-3C``. Lookups by
model chemistry accept either spelling and also match rows written before the
names were normalized.

The fingerprint arguments of the readers take one fingerprint or several (any
iterable): a code may give a species one of a few fingerprints at the same level
(e.g. ORCA with or without ``NoCOSX``, chosen by the species' elements), and the
caller passes those it expects.
"""

import datetime
import json
import logging
import sqlite3

logger = logging.getLogger(__name__)

__all__ = [
    "GeometryRecord",
    "EnergyRecord",
    "GeometryEnergyMixin",
    "PairingError",
    "IMAGINARY_TOLERANCE",
    "SCHEMA_VERSION",
    "split_model_chemistry",
    "same_model_chemistry",
    "is_unusable",
    "quarantine_reason",
]

#: The store's schema version (``PRAGMA user_version``): 5 adds the geometry
#: level to the fragment table's key (``geometry_level``), 4 the
#: ``writeback_log`` table (what each job added or refused), 3 the ``meta``
#: table (the layer: local, official or contribution; an official store's
#: version), 2 the geometry, energy and row_history tables; 0 or 1 is the
#: fragment table alone.
SCHEMA_VERSION = 5
#: Imaginary modes at or below this (cm⁻¹, magnitude) are numerical noise
IMAGINARY_TOLERANCE = 20.0
DUPLICATE_TOLERANCE = 0.1  # kJ/mol, as for the fragment table

#: The conformer label of a structure harvested as the job computed it, not as
#: its lowest conformer (a species-only record, a CBH target): "as given:
#: <job>/<system name>", with its provenance saying whether it is an optimized,
#: converged minimum, which alone lets it be a species' lowest conformer
AS_GIVEN = "as given: "
AS_GIVEN_MINIMUM = "as given: an optimized, converged minimum"
AS_GIVEN_NOT_A_MINIMUM = "as given: not known to be an optimized, converged minimum"


def usable_as_lowest(row):
    """Whether a geometry row may be a species' lowest conformer: any row but an
    "as given" one that is not known to be an optimized, converged minimum
    without imaginary modes (Paul 2026-12-02). Rows reach here at one level,
    charge and multiplicity already."""
    if not str(row.get("conformer") or "").startswith(AS_GIVEN):
        return True
    return (
        row.get("conformer_provenance") == AS_GIVEN_MINIMUM
        and row.get("n_imaginary") == 0
    )


def lowest_row(rows):
    """The lowest conformer (E + ZPE) of geometry rows, or None if none has E and
    ZPE: a tie within ``DUPLICATE_TOLERANCE`` goes to the local layer when the
    rows carry their ``layer``. An "as given" row is a candidate only if
    :func:`usable_as_lowest`; when one is chosen over a species' unlabelled row
    it is said, in the row's ``note`` and the log, so that a value never changes
    silently because another job ran."""
    usable = [
        r
        for r in rows
        if r.get("E") is not None and r.get("ZPE") and usable_as_lowest(r)
    ]
    if not usable:
        return None

    def total(r):
        return r["E"] + r["ZPE"]

    best = min(usable, key=total)
    local = [r for r in usable if r.get("layer", "local") == "local"]
    if best.get("layer", "local") != "local" and local:
        candidate = min(local, key=total)
        if total(candidate) - total(best) <= DUPLICATE_TOLERANCE:
            best = candidate
    if str(best.get("conformer") or "").startswith(AS_GIVEN):
        default = [r for r in usable if not r.get("conformer")]
        if default:
            below = total(min(default, key=total)) - total(best)
            best["note"] = (
                f"{best['species']}: the lowest conformer is the structure "
                f"'{best['conformer']}', {below:.2f} kJ/mol below the default "
                "one; it is used."
            )
            logger.warning(best["note"])
    return best


GEOMETRY_SCHEMA = """
CREATE TABLE IF NOT EXISTS geometry (
    id INTEGER PRIMARY KEY,
    species TEXT NOT NULL,
    charge INTEGER NOT NULL DEFAULT 0,
    multiplicity INTEGER NOT NULL DEFAULT 1,
    frequency_fingerprint TEXT NOT NULL,
    conformer TEXT NOT NULL DEFAULT '',
    verified INTEGER NOT NULL DEFAULT 1,
    geometry_hash TEXT NOT NULL,
    optimization_fingerprint TEXT,
    model_chemistry TEXT,
    program TEXT,
    version TEXT,
    symbols TEXT NOT NULL,
    coordinates TEXT NOT NULL,
    E REAL,
    ZPE REAL,
    H REAL,
    T REAL,
    frequencies TEXT,
    n_imaginary INTEGER,
    max_imaginary REAL,
    symmetry_number INTEGER,
    moments TEXT,
    conformer_provenance TEXT,
    job TEXT,
    configuration TEXT,
    source TEXT,
    date TEXT,
    UNIQUE (species, charge, multiplicity, frequency_fingerprint, conformer)
);
CREATE INDEX IF NOT EXISTS geometry_species ON geometry (species, charge, multiplicity);
CREATE INDEX IF NOT EXISTS geometry_hash_index ON geometry (geometry_hash);
CREATE TABLE IF NOT EXISTS energy (
    id INTEGER PRIMARY KEY,
    geometry_hash TEXT NOT NULL,
    energy_fingerprint TEXT NOT NULL,
    geometry INTEGER REFERENCES geometry (id),
    verified INTEGER NOT NULL DEFAULT 1,
    model_chemistry TEXT,
    program TEXT,
    version TEXT,
    E REAL NOT NULL,
    byproducts TEXT,
    job TEXT,
    configuration TEXT,
    source TEXT,
    date TEXT,
    UNIQUE (geometry_hash, energy_fingerprint)
);
CREATE TABLE IF NOT EXISTS writeback_log (
    id INTEGER PRIMARY KEY,
    date TEXT NOT NULL,
    kind TEXT NOT NULL,
    job TEXT,
    species TEXT,
    charge INTEGER,
    multiplicity INTEGER,
    conformer TEXT,
    table_name TEXT,
    row INTEGER,
    outcome TEXT NOT NULL,
    reason TEXT
);
CREATE INDEX IF NOT EXISTS writeback_log_job ON writeback_log (job);
CREATE TABLE IF NOT EXISTS meta (
    key TEXT PRIMARY KEY,
    value TEXT
);
CREATE TABLE IF NOT EXISTS row_history (
    id INTEGER PRIMARY KEY,
    table_name TEXT NOT NULL,
    row INTEGER NOT NULL,
    kind TEXT NOT NULL,
    old TEXT,
    new TEXT,
    difference REAL,
    reason TEXT,
    date TEXT
);
"""

_JSON_COLUMNS = ("symbols", "coordinates", "frequencies", "moments", "byproducts")


class PairingError(ValueError):
    """An energy that is not on the geometry it would be attached to, or a
    geometry optimized at one level with frequencies from another."""


def _now():
    return datetime.datetime.now().isoformat(timespec="seconds")


def split_model_chemistry(text, program=None):
    """The bare model chemistry and the program of a model chemistry string.

    ``ORCA:CMP@R2SCAN-3C`` gives ("CMP@R2SCAN-3C", "ORCA"); a bare
    ``CMP@R2SCAN-3C`` gives ("CMP@R2SCAN-3C", `program`). Only a prefix before
    the first ``@`` is a program, so ``ORCA:DFT@B3LYP/bse:def2-SVP`` gives
    ("DFT@B3LYP/bse:def2-SVP", "ORCA"), and a string without ``@`` (e.g. a
    fingerprint, ``sha256:...``) is returned as it is. A `program` given
    explicitly wins over a different prefix, which is logged.

    Parameters
    ----------
    text : str or None
        The model chemistry.
    program : str, optional
        The program, if known otherwise.

    Returns
    -------
    (str or None, str or None)
    """
    if text is None:
        return None, program
    text = str(text).strip()
    if is_unusable(text):  # a quarantined row: its text is a reason, not a level
        return text, program
    colon = text.find(":")
    at = text.find("@")
    if 0 < colon < at:
        prefix = text[:colon].strip()
        model = text[colon + 1 :].strip()
        if program and str(program).lower() != prefix.lower():
            logger.warning(
                f"The model chemistry {text} names the program {prefix}, but the "
                f"calculation was run with {program}; keeping {program}."
            )
            return model, program
        return model, program or prefix
    return text, program


#: A row quarantined by hand has the model chemistry "UNUSABLE: <reason>" (and is
#: unverified), so no lookup matches it; the tools leave such rows alone, and an
#: official build leaves them out
UNUSABLE = "UNUSABLE:"


def is_unusable(model_chemistry):
    """Whether a row's model chemistry marks it quarantined ("UNUSABLE: ...")."""
    return str(model_chemistry or "").strip().upper().startswith(UNUSABLE)


#: Quarantined rows already warned about in this process: (store, table, row)
_WARNED = set()


def quarantine_reason(model_chemistry):
    """The reason of a quarantined row: its model chemistry after "UNUSABLE:"."""
    return str(model_chemistry or "").split(":", 1)[-1].strip()


#: A row flagged by hand keeps its values and its key, and lookups still return
#: it, with its flags (a list of texts) in ``record["flags"]`` so that the caller
#: can see and report them; an unflagged record has no "flags". A flag is an
#: entry in ``row_history`` (kind "flagged", the text in its reason), and
#: "flag cleared" clears a row's flags, so flags need no column and work in a
#: store of any schema. Code from before flags ignores them.
FLAGGED = "flagged"
FLAG_CLEARED = "flag cleared"
#: The flag of a row whose source configuration is gone, so its provenance can
#: no longer be checked
UNVERIFIED_SOURCE = "unverified source"


def flags_of(db, table, ids):
    """{row id: [flag texts]} of the rows `ids` of `table` that are flagged now:
    the "flagged" entries in ``row_history`` after the row's last "flag
    cleared". A store without ``row_history`` has no flags."""
    ids = sorted({i for i in ids if i is not None})
    out = {}
    try:
        for start in range(0, len(ids), 500):
            part = ids[start : start + 500]
            rows = db.execute(
                "SELECT row, kind, reason FROM row_history WHERE table_name = ? "
                f"AND kind IN (?, ?) AND row IN ({', '.join('?' * len(part))}) "
                "ORDER BY id",
                [table, FLAGGED, FLAG_CLEARED] + part,
            ).fetchall()
            for row, kind, reason in rows:
                if kind == FLAG_CLEARED:
                    out.pop(row, None)
                elif reason not in out.setdefault(row, []):
                    out[row].append(reason)
    except sqlite3.OperationalError:  # a store from before row_history
        return {}
    return out


def same_model_chemistry(a, b, program_a=None, program_b=None):
    """Whether two model chemistries are the same level: the same bare model,
    and the same program when both are known (case-insensitive)."""
    model_a, program_a = split_model_chemistry(a, program_a)
    model_b, program_b = split_model_chemistry(b, program_b)
    if model_a != model_b:
        return False
    if program_a and program_b:
        return str(program_a).lower() == str(program_b).lower()
    return True


def _as_list(fingerprints):
    """A fingerprint argument as a list: None or "" gives [], a string gives
    [it], an iterable gives its non-empty members in order."""
    if not fingerprints:
        return []
    if isinstance(fingerprints, str):
        return [fingerprints]
    return [f for f in fingerprints if f]


def _unverified(level, version, program=None):
    """The key of a row without a fingerprint: unverified:<program>:<model>@
    <version>, the same text as before the names were normalized when the
    program is known."""
    model, program = split_model_chemistry(level, program)
    name = f"{program}:{model}" if program else model
    return f"unverified:{name}@{version or '?'}"


class GeometryRecord(dict):
    """A row of the ``geometry`` table (a dict; JSON columns as Python values)."""

    @property
    def key(self):
        return (
            self["species"],
            self["charge"],
            self["multiplicity"],
            self["frequency_fingerprint"],
            self["conformer"],
        )

    @staticmethod
    def make(
        species,
        symbols,
        coordinates,
        *,
        charge=0,
        multiplicity=1,
        conformer="",
        frequency_fingerprint=None,
        optimization_fingerprint=None,
        model_chemistry=None,
        optimization_model_chemistry=None,
        program=None,
        version=None,
        E=None,
        ZPE=None,
        H=None,
        T=298.15,
        frequencies=None,
        symmetry_number=None,
        moments=None,
        conformer_provenance=None,
        atomic_numbers=None,
        geometry_hash=None,
        job=None,
        configuration=None,
        source=None,
        date=None,
    ):
        """Build a geometry row.

        Without a frequency fingerprint the row is keyed on the model chemistry
        and code version and flagged unverified. The geometry hash is computed
        from the atomic numbers (or symbols) and coordinates unless given.
        ``optimization_model_chemistry``, when given, must be the frequency
        level's (``model_chemistry``). The model chemistry is stored bare, with
        its program in ``program`` (:func:`split_model_chemistry`).
        """
        if (
            optimization_model_chemistry
            and model_chemistry
            and not same_model_chemistry(
                optimization_model_chemistry, model_chemistry, program, program
            )
        ):
            raise PairingError(
                f"{species}: optimized at {optimization_model_chemistry} but the "
                f"frequencies are at {model_chemistry}. A geometry row has its "
                "geometry and frequencies at one level."
            )
        verified = bool(frequency_fingerprint)
        if not frequency_fingerprint:
            if not model_chemistry:
                raise ValueError(
                    "A geometry needs a frequency fingerprint or a model chemistry."
                )
            frequency_fingerprint = _unverified(model_chemistry, version, program)
        model_chemistry, program = split_model_chemistry(model_chemistry, program)
        symbols = [str(s) for s in symbols]
        coordinates = [[float(x) for x in xyz] for xyz in coordinates]
        if geometry_hash is None:
            geometry_hash = hash_geometry(symbols, coordinates, atomic_numbers)
        n_imaginary = max_imaginary = None
        if frequencies is not None:
            frequencies = [float(f) for f in frequencies]
            imaginary = [-f for f in frequencies if f < 0]
            n_imaginary = sum(1 for f in imaginary if f > IMAGINARY_TOLERANCE)
            max_imaginary = max(imaginary) if imaginary else 0.0
        return GeometryRecord(
            species=species,
            charge=int(charge),
            multiplicity=int(multiplicity),
            frequency_fingerprint=frequency_fingerprint,
            conformer=conformer or "",
            verified=verified,
            geometry_hash=geometry_hash,
            optimization_fingerprint=optimization_fingerprint,
            model_chemistry=model_chemistry,
            program=program,
            version=version,
            symbols=symbols,
            coordinates=coordinates,
            E=E,
            ZPE=ZPE,
            H=H,
            T=T if H is not None else None,
            frequencies=frequencies,
            n_imaginary=n_imaginary,
            max_imaginary=max_imaginary,
            symmetry_number=symmetry_number,
            moments=[float(m) for m in moments] if moments is not None else None,
            conformer_provenance=conformer_provenance,
            job=str(job) if job is not None else None,
            configuration=str(configuration) if configuration is not None else None,
            source=source,
            date=date or _now(),
        )


#: Parts are added to a stored row only when its energy agrees with the new one
#: within 1e-10 E_h (in kJ/mol, the store's unit)
PARTS_TOLERANCE_KJ = 1e-10 * 2625.4996394798254


class EnergyRecord(dict):
    """A row of the ``energy`` table."""

    @property
    def key(self):
        return (self["geometry_hash"], self["energy_fingerprint"])

    @staticmethod
    def make(
        geometry_hash,
        E,
        *,
        energy_fingerprint=None,
        calculation_geometry=None,
        model_chemistry=None,
        program=None,
        version=None,
        byproducts=None,
        job=None,
        configuration=None,
        source=None,
        date=None,
    ):
        """Build an energy row for the geometry with hash `geometry_hash`.

        `calculation_geometry` is the geometry fingerprint the calculation
        recorded, if any; it must equal `geometry_hash` (the pairing guard).
        Without an energy fingerprint the row is keyed on the model chemistry
        and code version and flagged unverified.
        """
        if calculation_geometry and calculation_geometry != geometry_hash:
            raise PairingError(
                "The energy was computed on a different geometry "
                f"({calculation_geometry}) from the one it would be stored with "
                f"({geometry_hash})."
            )
        verified = bool(energy_fingerprint)
        if not energy_fingerprint:
            if not model_chemistry:
                raise ValueError(
                    "An energy needs an energy fingerprint or a model chemistry."
                )
            energy_fingerprint = _unverified(model_chemistry, version, program)
        model_chemistry, program = split_model_chemistry(model_chemistry, program)
        return EnergyRecord(
            geometry_hash=geometry_hash,
            energy_fingerprint=energy_fingerprint,
            verified=verified,
            model_chemistry=model_chemistry,
            program=program,
            version=version,
            E=float(E),
            byproducts=byproducts,
            job=str(job) if job is not None else None,
            configuration=str(configuration) if configuration is not None else None,
            source=source,
            date=date or _now(),
        )


def hash_geometry(symbols, coordinates, atomic_numbers=None):
    """The geometry's fingerprint, as QC steps record it
    (:func:`seamm_util.fingerprint.geometry_fingerprint`, 4 decimals in Å)."""
    from seamm_util.fingerprint import geometry_fingerprint

    if atomic_numbers is None:
        from seamm_util import element_data

        atomic_numbers = [
            element_data[s.rstrip(":").strip().capitalize()]["atomic number"]
            for s in symbols
        ]
    return geometry_fingerprint(atomic_numbers, coordinates)


def _encode(record, columns):
    values = []
    for c in columns:
        v = record.get(c)
        if c in _JSON_COLUMNS and v is not None:
            v = json.dumps(v)
        elif c == "verified":
            v = 1 if v is None or v else 0
        values.append(v)
    return values


def _decode(row, cls):
    record = cls(dict(row))
    for c in _JSON_COLUMNS:
        if c in record and record[c] is not None:
            record[c] = json.loads(record[c])
    if "verified" in record:
        record["verified"] = bool(record["verified"])
    return record


_GEOMETRY_COLUMNS = (
    "species",
    "charge",
    "multiplicity",
    "frequency_fingerprint",
    "conformer",
    "verified",
    "geometry_hash",
    "optimization_fingerprint",
    "model_chemistry",
    "program",
    "version",
    "symbols",
    "coordinates",
    "E",
    "ZPE",
    "H",
    "T",
    "frequencies",
    "n_imaginary",
    "max_imaginary",
    "symmetry_number",
    "moments",
    "conformer_provenance",
    "job",
    "configuration",
    "source",
    "date",
)
_GEOMETRY_KEY = 5
_GEOMETRY_VALUES = ("E", "ZPE", "H")

_ENERGY_COLUMNS = (
    "geometry_hash",
    "energy_fingerprint",
    "geometry",
    "verified",
    "model_chemistry",
    "program",
    "version",
    "E",
    "byproducts",
    "job",
    "configuration",
    "source",
    "date",
)
_ENERGY_VALUES = ("E",)


class GeometryEnergyMixin:
    """The geometry and energy tables of :class:`FragmentStore` (see the
    module docstring). The store provides ``_connect``, ``_readonly`` and
    ``path``."""

    #: The lowest conformer of geometry rows (see :func:`lowest_row`)
    lowest = staticmethod(lowest_row)

    # -- writing ----------------------------------------------------------------

    def _writer(self):
        if self._readonly:
            raise PermissionError("The fragment store was opened read-only.")
        return self._connect(create=True)

    def _history(self, db, table, row, kind, old, new, difference=None, reason=None):
        db.execute(
            "INSERT INTO row_history (table_name, row, kind, old, new, difference, "
            "reason, date) VALUES (?,?,?,?,?,?,?,?)",
            (
                table,
                row,
                kind,
                json.dumps(old, default=str),
                json.dumps(new, default=str),
                difference,
                reason,
                _now(),
            ),
        )

    # -- flags ------------------------------------------------------------------

    def flag(self, table, ids, text, *, dry_run=False):
        """Flag rows of `table` ("fragment", "geometry" or "energy") with `text`
        (e.g. f"{UNVERIFIED_SOURCE}: ..."): their values and keys stay, and
        lookups return them with the flags in ``record["flags"]``. A row already
        carrying `text` is left alone. Returns the ids flagged (with `dry_run`,
        that would be)."""
        return self._set_flags(table, ids, text, FLAGGED, dry_run)

    def clear_flags(self, table, ids, reason, *, dry_run=False):
        """Clear the flags of rows of `table`, with `reason` (a person's).
        Returns the ids cleared (with `dry_run`, that would be)."""
        return self._set_flags(table, ids, reason, FLAG_CLEARED, dry_run)

    def _set_flags(self, table, ids, text, kind, dry_run):
        if table not in ("fragment", "geometry", "energy"):
            raise ValueError(f"No table '{table}' to flag rows of.")
        if not text:
            raise ValueError("A flag, or clearing one, needs a text.")
        db = self._reader() if dry_run else self._writer()
        if db is None:
            raise FileNotFoundError(f"No fragment store at {self.path}")
        ids = sorted(set(ids))
        found = {
            r[0]
            for start in range(0, len(ids), 500)
            for r in db.execute(
                f"SELECT id FROM {table} WHERE id IN "
                f"({', '.join('?' * len(ids[start : start + 500]))})",
                ids[start : start + 500],
            )
        }
        missing = [i for i in ids if i not in found]
        if missing:
            raise ValueError(f"No {table} rows {missing}.")
        current = flags_of(db, table, ids)
        if kind == FLAGGED:
            todo = [i for i in ids if text not in current.get(i, [])]
        else:
            todo = [i for i in ids if i in current]
        if dry_run or not todo:
            return todo
        for i in todo:
            self._history(db, table, i, kind, current.get(i), None, reason=text)
        db.commit()
        logger.info(f"{kind.capitalize()} {table} rows {todo}: {text}")
        return todo

    def flagged(self, table=None):
        """The rows flagged now: [{table, row, species, flags}] by table and id."""
        db = self._reader()
        if db is None:
            return []
        out = []
        for name in (table,) if table else ("fragment", "geometry", "energy"):
            try:
                ids = [
                    r[0]
                    for r in db.execute(
                        "SELECT DISTINCT row FROM row_history WHERE table_name = ? "
                        "AND kind = ?",
                        (name, FLAGGED),
                    )
                ]
            except sqlite3.OperationalError:
                return []
            for row, flags in sorted(flags_of(db, name, ids).items()):
                if name == "energy":
                    species = db.execute(
                        "SELECT g.species FROM energy e LEFT JOIN geometry g ON "
                        "g.geometry_hash = e.geometry_hash WHERE e.id = ?",
                        (row,),
                    ).fetchone()
                else:
                    species = db.execute(
                        f"SELECT species FROM {name} WHERE id = ?", (row,)
                    ).fetchone()
                if species is None:  # the row is gone
                    continue
                out.append(
                    {
                        "table": name,
                        "row": row,
                        "species": species[0],
                        "flags": flags,
                    }
                )
        return out

    def _with_flags(self, db, table, records):
        """Put the flags of `records` (of `table`) in their ``"flags"``, warning
        once per process for each flagged row. Returns `records`."""
        flags = flags_of(db, table, [r.get("id") for r in records])
        for record in records:
            mine = flags.get(record.get("id"))
            if not mine:
                continue
            record["flags"] = list(mine)
            key = (str(self.path), table, record["id"], FLAGGED)
            if key not in _WARNED:
                _WARNED.add(key)
                logger.warning(
                    f"The fragment store's {table} row {record['id']} "
                    f"({record.get('species', record.get('geometry_hash'))}) is "
                    f"flagged: {'; '.join(mine)}"
                )
        return records

    def _clear_flags_on_supersede(self, db, table, row, reason):
        """A row whose values are superseded loses its flags (the values they
        were about are gone), with the reason in ``row_history``."""
        current = flags_of(db, table, [row]).get(row)
        if current:
            self._history(
                db,
                table,
                row,
                FLAG_CLEARED,
                current,
                None,
                reason=f"values superseded: {reason}",
            )

    @staticmethod
    def _difference(existing, record, fields):
        difference = 0.0
        for field in fields:
            a, b = existing[field], record.get(field)
            if a is None or b is None:
                continue
            difference = max(difference, abs(float(a) - float(b)))
        return difference

    def _put(self, table, columns, nkey, fields, record):
        db = self._writer()
        values = _encode(record, columns)
        cursor = db.execute(
            f"INSERT OR IGNORE INTO {table} ({', '.join(columns)}) VALUES "
            f"({', '.join('?' * len(columns))})",
            values,
        )
        if cursor.rowcount == 1:
            db.commit()
            return "inserted", cursor.lastrowid
        where = " AND ".join(f"{c} = ?" for c in columns[:nkey])
        existing = db.execute(
            f"SELECT * FROM {table} WHERE {where}", values[:nkey]
        ).fetchone()
        if is_unusable(existing["model_chemistry"]):
            return self._keep_quarantined(db, table, fields, record, existing)
        difference = self._difference(existing, record, fields)
        if difference <= DUPLICATE_TOLERANCE:
            return "duplicate", existing["id"]
        self._history(
            db,
            table,
            existing["id"],
            "duplicate",
            dict(existing),
            dict(record),
            difference=difference,
        )
        db.commit()
        logger.warning(
            f"The fragment store's {table} table already has this row with values "
            f"differing by {difference:.3f} kJ/mol (job {record.get('job')}); kept "
            "the stored ones and logged the attempt."
        )
        return "logged", existing["id"]

    def _keep_quarantined(self, db, table, fields, record, existing):
        """A row quarantined by hand ("UNUSABLE: <reason>") holds the key of a
        new row. Nothing replaces a quarantine automatically: the attempt is
        logged in ``row_history`` (kind "quarantined") and the quarantined row
        stays. Releasing it is a person's decision, made explicitly with a
        reason (:meth:`supersede_geometry`, :meth:`supersede_energy`,
        :meth:`FragmentStore.supersede`, or a harvest with ``supersede``),
        and the new values still pass every check of the harvest first."""
        reason = quarantine_reason(existing["model_chemistry"])
        self._history(
            db,
            table,
            existing["id"],
            "quarantined",
            dict(existing),
            dict(record),
            difference=self._difference(existing, record, fields),
            reason=f"kept the quarantine: {reason}",
        )
        db.commit()
        # Every run recomputes a quarantined species, so say it once per row
        first = (str(self.path), table, existing["id"]) not in _WARNED
        _WARNED.add((str(self.path), table, existing["id"]))
        (logger.warning if first else logger.debug)(
            f"The fragment store's {table} row {existing['id']} is quarantined "
            f"({reason}); kept it, and logged the new values (job "
            f"{record.get('job')}). Releasing it needs a person: supersede it "
            "with a reason."
        )
        return "quarantined", existing["id"]

    def put_geometry(self, record):
        """Insert a geometry row unless its key exists.

        Returns ("inserted" | "duplicate" | "logged", row id), as
        :meth:`FragmentStore.put` does for the fragment table.
        """
        return self._put(
            "geometry", _GEOMETRY_COLUMNS, _GEOMETRY_KEY, _GEOMETRY_VALUES, record
        )

    def put_geometry_conformer(self, record, rmsd=None):
        """Insert a geometry row, as a new conformer when it is one.

        When the species already has geometries at this frequency level, a row
        whose E + ZPE is lower than all of theirs by more than 0.1 kJ/mol, and
        whose structure differs from each of theirs (symmetry-aware RMSD above
        `rmsd` Å, by default ``fragment_store.CONFORMER_RMSD``), is stored as
        the conformer ``auto:<geometry hash>`` instead of being only logged
        against the existing row. Lookups take the lowest conformer. Anything
        else -- the same minimum again, a higher conformer -- is put as by
        :meth:`put_geometry` (inserted, a duplicate, or logged).

        Returns (outcome, row id) as :meth:`put_geometry`.
        """
        from .fragment_store import CONFORMER_RMSD, conformer_rmsd

        if rmsd is None:
            rmsd = CONFORMER_RMSD
        record = GeometryRecord(record)
        db = self._writer()
        rows = db.execute(
            "SELECT * FROM geometry WHERE species = ? AND charge = ? AND "
            "multiplicity = ? AND frequency_fingerprint = ?",
            record.key[:4],
        ).fetchall()
        # Rows quarantined by hand are neither conformers nor the lowest, nor
        # is a structure as given that is not known to be a minimum
        rows = [
            _decode(r, GeometryRecord)
            for r in rows
            if not is_unusable(r["model_chemistry"])
        ]
        rows = [r for r in rows if usable_as_lowest(r)]
        if (
            rows
            and record.get("E") is not None
            and record.get("ZPE") is not None
            and all(r["geometry_hash"] != record["geometry_hash"] for r in rows)
        ):
            energy = record["E"] + record["ZPE"]
            lowest = min(
                (r["E"] + r["ZPE"] for r in rows if r["E"] is not None and r["ZPE"]),
                default=None,
            )
            if lowest is not None and energy < lowest - DUPLICATE_TOLERANCE:
                distinct = True
                for r in rows:
                    d = conformer_rmsd(
                        r["symbols"],
                        r["coordinates"],
                        record["symbols"],
                        record["coordinates"],
                    )
                    if d is None or d <= rmsd:
                        distinct = False
                        break
                if distinct:
                    label = record["geometry_hash"].split(":")[-1][:12]
                    record["conformer"] = f"auto:{label}"
                    logger.info(
                        f"{record['species']}: a lower conformer, by "
                        f"{lowest - energy:.2f} kJ/mol, stored as "
                        f"'{record['conformer']}'."
                    )
        return self.put_geometry(record)

    def put_energy(self, record):
        """Insert an energy row unless its key exists.

        The row is linked to the geometry row with the same hash when there is
        one. A duplicate (the same key and energy within the tolerance) that
        brings the energy's parts (``byproducts``) when the stored row has none
        adds them to it: a calculation recomputed because its row lacked the
        parts a recipe needs then need not be recomputed again. Returns
        ("inserted" | "duplicate" | "parts added" | "logged", row id).
        """
        record = EnergyRecord(record)
        if record.get("geometry") is None:
            db = self._writer()
            row = db.execute(
                "SELECT id FROM geometry WHERE geometry_hash = ? ORDER BY id LIMIT 1",
                (record["geometry_hash"],),
            ).fetchone()
            record["geometry"] = row["id"] if row is not None else None
        outcome, row_id = self._put(
            "energy", _ENERGY_COLUMNS, 2, _ENERGY_VALUES, record
        )
        if outcome == "duplicate" and record.get("byproducts"):
            db = self._writer()
            existing = db.execute(
                "SELECT byproducts, E FROM energy WHERE id = ?", (row_id,)
            ).fetchone()
            if existing["byproducts"] in (None, "", "null"):
                # Only for the same calculation: the key (geometry, settings
                # fingerprint) matched, and the energy must agree to round-off
                difference = abs(float(existing["E"]) - float(record["E"]))
                if difference > PARTS_TOLERANCE_KJ:
                    self._history(
                        db,
                        "energy",
                        row_id,
                        "parts refused",
                        {"E": existing["E"]},
                        {"E": record["E"], "job": record.get("job")},
                        difference=difference,
                        reason="the energy differs by more than 1e-10 E_h",
                    )
                    db.commit()
                    logger.warning(
                        f"Energy parts not added to row {row_id}: its energy differs "
                        f"from the new one by {difference:.2e} kJ/mol (more than "
                        "1e-10 E_h); the row is left as it is."
                    )
                    return "duplicate", row_id
                db.execute(
                    "UPDATE energy SET byproducts = ? WHERE id = ?",
                    (json.dumps(record["byproducts"]), row_id),
                )
                self._history(
                    db,
                    "energy",
                    row_id,
                    "parts added",
                    {"byproducts": None},
                    {"byproducts": record["byproducts"], "job": record.get("job")},
                    difference=0.0,
                )
                db.commit()
                return "parts added", row_id
        return outcome, row_id

    def _supersede(self, table, columns, nkey, fields, record, reason, force, put):
        if not reason:
            raise ValueError("Superseding a row needs a reason.")
        db = self._writer()
        values = _encode(record, columns)
        where = " AND ".join(f"{c} = ?" for c in columns[:nkey])
        existing = db.execute(
            f"SELECT * FROM {table} WHERE {where}", values[:nkey]
        ).fetchone()
        if existing is None:
            return put(record)
        if is_unusable(record.get("model_chemistry")):
            raise ValueError("A quarantined row cannot supersede another row.")
        if is_unusable(existing["model_chemistry"]):
            reason = (
                f"{reason} (released the quarantine: "
                f"{quarantine_reason(existing['model_chemistry'])})"
            )
        difference = 0.0
        for field in fields:
            a, b = existing[field], record.get(field)
            if b is None:
                continue
            if a is None:
                difference = float("inf")
            else:
                difference = max(difference, abs(float(a) - float(b)))
        if not is_unusable(existing["model_chemistry"]) and (
            difference == 0.0 or (difference <= DUPLICATE_TOLERANCE and not force)
        ):
            return "unchanged", existing["id"]
        self._history(
            db,
            table,
            existing["id"],
            "superseded",
            dict(existing),
            dict(record),
            difference=difference,
            reason=reason,
        )
        value_columns = columns[nkey:]
        new = dict(zip(columns, values))
        for c in fields:
            if new[c] is None:
                new[c] = existing[c]
        if table == "energy" and new.get("geometry") is None:
            new["geometry"] = existing["geometry"]
        db.execute(
            f"UPDATE {table} SET {', '.join(f'{c} = ?' for c in value_columns)} "
            "WHERE id = ?",
            [new[c] for c in value_columns] + [existing["id"]],
        )
        self._clear_flags_on_supersede(db, table, existing["id"], reason)
        db.commit()
        logger.info(f"Superseded {table} row {existing['id']}: {reason}")
        return "superseded", existing["id"]

    def supersede_geometry(self, record, reason, force=False):
        """Replace a geometry row's values, keeping the old ones in
        ``row_history``. A geometry with new coordinates gets a new hash, so
        its energy rows (keyed on the old hash) no longer attach to it; they
        stay in the store for the old geometry. Returns (outcome, row id)."""
        return self._supersede(
            "geometry",
            _GEOMETRY_COLUMNS,
            _GEOMETRY_KEY,
            _GEOMETRY_VALUES,
            record,
            reason,
            force,
            self.put_geometry,
        )

    def supersede_energy(self, record, reason, force=False):
        """Replace an energy row's value, keeping the old one in
        ``row_history``. Returns (outcome, row id)."""
        return self._supersede(
            "energy",
            _ENERGY_COLUMNS,
            2,
            _ENERGY_VALUES,
            EnergyRecord(record),
            reason,
            force,
            self.put_energy,
        )

    # -- reading ----------------------------------------------------------------

    def _reader(self):
        try:
            return self._connect()
        except FileNotFoundError:
            return None
        except sqlite3.Error as e:
            logger.warning(f"The fragment store {self.path} could not be read: {e}")
            return None

    def n_geometries(self):
        """The number of geometry rows (0 for an old or missing store)."""
        db = self._reader()
        if db is None:
            return 0
        try:
            return db.execute("SELECT COUNT(*) FROM geometry").fetchone()[0]
        except sqlite3.Error:
            return 0

    def schema_version(self):
        """The store's ``PRAGMA user_version`` (0 for a new or old store)."""
        db = self._reader()
        if db is None:
            return 0
        return db.execute("PRAGMA user_version").fetchone()[0]

    def geometries(
        self,
        species,
        *,
        charge=0,
        multiplicity=1,
        frequency_fingerprint=None,
        model_chemistry=None,
        version=None,
        include_imaginary=False,
    ):
        """The geometry rows of a species at a frequency level, by conformer.

        With frequency fingerprints (one, or several the caller expects), the
        verified rows with any of them; without, or when there are none, the
        unverified rows of the model chemistry (either spelling, see
        :func:`split_model_chemistry`; and the code version if given). Rows with
        imaginary modes beyond the tolerance are left out unless
        `include_imaginary`. Any error reading the store gives [] and a log
        message.
        """
        db = self._reader()
        if db is None:
            return []
        where = "species = ? AND charge = ? AND multiplicity = ?"
        args = [species, int(charge), int(multiplicity)]
        if not include_imaginary:
            where += " AND (n_imaginary IS NULL OR n_imaginary = 0)"
        fingerprints = _as_list(frequency_fingerprint)
        try:
            rows = []
            if fingerprints:
                marks = ", ".join("?" * len(fingerprints))
                rows = db.execute(
                    f"SELECT * FROM geometry WHERE {where} AND verified = 1 AND "
                    f"frequency_fingerprint IN ({marks}) ORDER BY conformer, id",
                    args + fingerprints,
                ).fetchall()
            if not rows and model_chemistry:
                rows = self._unverified_rows(
                    db, "geometry", where, args, model_chemistry, version
                )
                rows.sort(key=lambda r: (r["conformer"], r["id"]))
        except sqlite3.OperationalError:  # a store from before the table existed
            return []
        except sqlite3.Error as e:
            logger.warning(f"The fragment store {self.path} could not be read: {e}")
            return []
        return self._with_flags(
            db, "geometry", [_decode(r, GeometryRecord) for r in rows]
        )

    def energy(
        self,
        geometry_hash,
        *,
        energy_fingerprint=None,
        model_chemistry=None,
        version=None,
    ):
        """The energy row on a geometry at a level, or None.

        As :meth:`geometries`: the verified row with the fingerprint (or with
        any of several, the first in the order given), else an unverified row of
        the model chemistry (and code version if given).
        """
        db = self._reader()
        if db is None:
            return None
        try:
            for fingerprint in _as_list(energy_fingerprint):
                row = db.execute(
                    "SELECT * FROM energy WHERE geometry_hash = ? AND "
                    "energy_fingerprint = ? AND verified = 1",
                    (geometry_hash, fingerprint),
                ).fetchone()
                if row is not None:
                    return self._with_flags(db, "energy", [_decode(row, EnergyRecord)])[
                        0
                    ]
            if model_chemistry:
                rows = self._unverified_rows(
                    db,
                    "energy",
                    "geometry_hash = ?",
                    [geometry_hash],
                    model_chemistry,
                    version,
                )
                if rows:
                    best = _decode(min(rows, key=lambda r: r["id"]), EnergyRecord)
                    return self._with_flags(db, "energy", [best])[0]
        except sqlite3.OperationalError:
            return None
        except sqlite3.Error as e:
            logger.warning(f"The fragment store {self.path} could not be read: {e}")
            return None
        return None

    @staticmethod
    def _unverified_rows(db, table, where, args, model_chemistry, version=None):
        """The unverified rows of `table` matching `where` at the model
        chemistry, in either spelling (bare + program column, or prefixed as
        written before the names were normalized), and the version if given.
        The names are compared in Python: a SQL LIKE would treat the '_' in
        names such as REVDSD-PBEP86-D4_2021 as a wildcard."""
        sql = f"SELECT * FROM {table} WHERE {where} AND verified = 0"
        args = list(args)
        if version:
            sql += " AND version = ?"
            args.append(version)
        return [
            r
            for r in db.execute(sql, args).fetchall()
            if same_model_chemistry(
                model_chemistry, r["model_chemistry"], None, r["program"]
            )
        ]

    def all_geometries(self, species):
        """Every geometry row of a species, at any charge, multiplicity or
        level, quarantined rows included, by id: for people browsing the store
        (``seamm-thermochemistry-fragments geometries``). Calculations use
        :meth:`geometries`, which matches one level."""
        db = self._reader()
        if db is None:
            return []
        try:
            rows = db.execute(
                "SELECT * FROM geometry WHERE species = ? ORDER BY id", (species,)
            ).fetchall()
        except sqlite3.Error:
            return []
        return self._with_flags(
            db, "geometry", [_decode(r, GeometryRecord) for r in rows]
        )

    def energies(self, geometry_hash):
        """Every energy row on a geometry."""
        db = self._reader()
        if db is None:
            return []
        try:
            rows = db.execute(
                "SELECT * FROM energy WHERE geometry_hash = ? ORDER BY id",
                (geometry_hash,),
            ).fetchall()
        except sqlite3.Error:
            return []
        return self._with_flags(db, "energy", [_decode(r, EnergyRecord) for r in rows])

    def species_at(
        self,
        species,
        *,
        charge=0,
        multiplicity=1,
        frequency_fingerprint=None,
        frequency_model_chemistry=None,
        energy_fingerprint=None,
        energy_model_chemistry=None,
    ):
        """The species at an energy level on a frequency level's geometry.

        Returns a list, one entry per conformer that has both, of
        {"geometry": GeometryRecord, "energy": EnergyRecord, "E": kJ/mol,
        "ZPE": unscaled kJ/mol, "H - E": kJ/mol at the geometry's T}. The
        energy level may be the frequency level itself (its E is then in the
        geometry row, and an energy row is used when there is one). Each
        fingerprint may be one or several (see :meth:`geometries`).
        """
        energy_fingerprints = _as_list(energy_fingerprint)
        out = []
        for g in self.geometries(
            species,
            charge=charge,
            multiplicity=multiplicity,
            frequency_fingerprint=frequency_fingerprint,
            model_chemistry=frequency_model_chemistry,
        ):
            e = self.energy(
                g["geometry_hash"],
                energy_fingerprint=energy_fingerprint,
                model_chemistry=energy_model_chemistry,
            )
            if e is None:
                same = (
                    energy_fingerprints
                    and g.get("optimization_fingerprint") in energy_fingerprints
                ) or (
                    not energy_fingerprints
                    and energy_model_chemistry
                    and g.get("model_chemistry")
                    and same_model_chemistry(
                        energy_model_chemistry,
                        g["model_chemistry"],
                        None,
                        g.get("program"),
                    )
                )
                if not same or g["E"] is None:
                    continue
                E = g["E"]
            else:
                E = e["E"]
            out.append(
                {
                    "geometry": g,
                    "energy": e,
                    "E": E,
                    "ZPE": g["ZPE"],
                    "H - E": (
                        g["H"] - g["E"]
                        if g["H"] is not None and g["E"] is not None
                        else None
                    ),
                }
            )
        return out

    def superseded_rows(self, species=None):
        """The superseded values of geometry and energy rows (``row_history``),
        newest first: [{table, row, species, conformer, date, reason, old, new}],
        old and new each with E (and ZPE, H, model chemistry, job, geometry hash).
        With `species`, only its rows; an energy row belongs to the species of the
        geometry with its geometry hash, before or after the change."""
        db = self._reader()
        if db is None:
            return []
        try:
            history = db.execute(
                "SELECT * FROM row_history WHERE kind = 'superseded' AND "
                "table_name IN ('geometry', 'energy') ORDER BY id DESC"
            ).fetchall()
        except sqlite3.OperationalError:
            return []
        keep = ("E", "ZPE", "H", "model_chemistry", "job", "geometry_hash")
        species_of = {}
        for r in db.execute("SELECT geometry_hash, species FROM geometry"):
            species_of[r[0]] = r[1]
        out = []
        for h in history:
            old = json.loads(h["old"]) if h["old"] else {}
            new = json.loads(h["new"]) if h["new"] else {}
            for d in (old, new):  # geometry rows' old hashes, from their history
                if d.get("species") and d.get("geometry_hash"):
                    species_of.setdefault(d["geometry_hash"], d["species"])
            who = old.get("species") or new.get("species")
            if who is None:
                who = species_of.get(old.get("geometry_hash")) or species_of.get(
                    new.get("geometry_hash")
                )
            out.append(
                {
                    "table": h["table_name"],
                    "row": h["row"],
                    "species": who,
                    "conformer": old.get("conformer") or new.get("conformer"),
                    "date": h["date"],
                    "reason": h["reason"],
                    "old": {k: old.get(k) for k in keep},
                    "new": {k: new.get(k) for k in keep},
                }
            )
        if species is not None:
            out = [d for d in out if d["species"] == species]
        return out

    def log_writes(self, entries, kind="write-back"):
        """Record what a harvest or a job's write-back did with each row:
        `entries` are dicts with job, species, charge, multiplicity, conformer,
        table_name, row, outcome and reason (any may be missing)."""
        if not entries:
            return
        db = self._writer()
        now = _now()
        db.executemany(
            "INSERT INTO writeback_log (date, kind, job, species, charge, "
            "multiplicity, conformer, table_name, row, outcome, reason) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?)",
            [
                (
                    now,
                    kind,
                    e.get("job"),
                    e.get("species"),
                    e.get("charge"),
                    e.get("multiplicity"),
                    e.get("conformer"),
                    e.get("table_name"),
                    e.get("row"),
                    e.get("outcome"),
                    e.get("reason"),
                )
                for e in entries
            ],
        )
        db.commit()

    def write_log(self, job=None, species=None):
        """The write-back and harvest log, newest first; of one job (its label
        contains `job`) or species if given."""
        db = self._reader()
        if db is None:
            return []
        sql = "SELECT * FROM writeback_log"
        where, args = [], []
        if job is not None:
            where.append("job LIKE ?")
            args.append(f"%{job}%")
        if species is not None:
            where.append("species = ?")
            args.append(species)
        if where:
            sql += " WHERE " + " AND ".join(where)
        try:
            return [dict(r) for r in db.execute(sql + " ORDER BY id DESC", args)]
        except sqlite3.OperationalError:  # a store from before the table
            return []

    def history(self, table=None):
        """The row history (duplicates and superseded values), newest first."""
        db = self._reader()
        if db is None:
            return []
        try:
            sql = "SELECT * FROM row_history"
            args = ()
            if table is not None:
                sql += " WHERE table_name = ?"
                args = (table,)
            rows = db.execute(sql + " ORDER BY id DESC", args).fetchall()
        except sqlite3.Error:
            return []
        out = []
        for r in rows:
            d = dict(r)
            for c in ("old", "new"):
                d[c] = json.loads(d[c]) if d[c] else None
            out.append(d)
        return out

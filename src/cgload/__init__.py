"""cgload: relational loading of genome annotations.

From Python, ``cgload.open("cgload.db")`` reads a loaded database (D-128); see
``cgload.api`` and ``docs/python.md``.
"""

__all__ = ["__version__", "open"]

__version__ = "0.15.0.dev0"


def open(location, *, data_dir=None):  # noqa: A001 - like gzip.open and tarfile.open
    """Open a cgload database for reading from Python: a SQLite file, or a
    SQLAlchemy URL. See ``cgload.api``."""
    from cgload.api import open as open_database

    return open_database(location, data_dir=data_dir)

"""The database half of the completeness check.

Kept out of ``cgload.verify`` on purpose. That module must not import parser
code, and a test enforces it by scanning the source text for the strings
``tokenize`` and ``normalise`` — so anything needing the schema lives here
instead, and the naive counting pass stays provably free of cgload's own
reading logic.

The division is not cosmetic. ``verify.py`` answers *what does the file say*.
This module answers *what did we store*. Neither can see the other's method,
which is the property D-008 is built on.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

from sqlalchemy import Connection, and_, func, or_, select

from cgload.db.counts import feature_count_expression
from cgload.db.export_source import features_where
from cgload.db.schema import (
    assembly,
    feature,
    feature_attribute,
    sequence_region,
    source_file,
)
from cgload.storage import sha256_of
from cgload.verify import LINKED_TYPES, Outcome, TierResult, check_parent_edges

#: Types the naive pass counts but the loader deliberately does not store as
#: features. Empty today and kept as the place to record any such divergence,
#: because an undocumented one would look identical to a lost feature.
NOT_STORED: frozenset[str] = frozenset()


def count_database(connection: Connection, assembly_id: int) -> Counter:
    """Features per verbatim source type, for one assembly.

    Groups by ``source_type`` rather than ``feature_type`` (D-017): the naive
    pass reads column 3 as written, so comparing against the canonical column
    would make every synonym look like a discrepancy. Counts features rather
    than rows, so a six-segment CDS is one (D-008, D-024).
    """
    rows = connection.execute(
        select(feature.c.source_type, feature_count_expression())
        .where(feature.c.assembly_id == assembly_id)
        .group_by(feature.c.source_type)
    ).all()
    return Counter({row[0]: row[1] for row in rows})


def count_database_for_file(
    connection: Connection, assembly_id: int, source_file_id: int
) -> Counter:
    """As above, restricted to one input file.

    Needed because an assembly may be built from several annotation files
    (D-014), and comparing one file's naive count against the whole assembly's
    stored count would report every other file's features as surplus.
    """
    rows = connection.execute(
        select(feature.c.source_type, feature_count_expression())
        .where(
            feature.c.assembly_id == assembly_id,
            feature.c.source_file_id == source_file_id,
        )
        .group_by(feature.c.source_type)
    ).all()
    return Counter({row[0]: row[1] for row in rows})


def count_database_rows_for_file(
    connection: Connection, assembly_id: int, source_file_id: int
) -> Counter:
    """Stored rows per verbatim source type for one file: one per segment (D-093)."""
    rows = connection.execute(
        select(feature.c.source_type, func.count())
        .where(
            feature.c.assembly_id == assembly_id,
            feature.c.source_file_id == source_file_id,
        )
        .group_by(feature.c.source_type)
    ).all()
    return Counter({row[0]: row[1] for row in rows})


def compare_with_database(
    source_counts: Counter,
    database_counts: Counter,
    *,
    label: str = "source count",
    source_rows: Counter | None = None,
    database_rows: Counter | None = None,
) -> TierResult:
    """The primary check: what the file says against what was stored.

    Disagreement is always a failure. Unlike the reference comparison there is
    no innocent explanation: both numbers describe the same file, so a
    difference means something was lost or invented between reading and saving.
    """
    expected = {
        name: count for name, count in source_counts.items() if name not in NOT_STORED
    }
    actual = dict(database_counts)
    differing = {
        name
        for name in set(expected) | set(actual)
        if expected.get(name, 0) != actual.get(name, 0)
    }

    total_source = sum(
        count for name, count in source_counts.items() if name not in NOT_STORED
    )
    total_database = sum(database_counts.values())

    if differing:
        return TierResult(
            name=label,
            outcome=Outcome.FAIL,
            detail=(
                f"{len(differing)} feature type(s) differ between the file and the "
                f"database; features were lost or invented during loading"
            ),
            expected=expected,
            actual=actual,
        )

    # Every feature is there; are all of its rows? A CDS written on six rows that
    # lost one is still one CDS, so only a count of rows can see it (D-093).
    if source_rows is not None and database_rows is not None:
        wanted = {name: count for name, count in source_rows.items() if name not in NOT_STORED}
        found = dict(database_rows)
        short = sorted(
            name for name in set(wanted) | set(found) if wanted.get(name, 0) != found.get(name, 0)
        )
        if short:
            return TierResult(
                name=label,
                outcome=Outcome.FAIL,
                detail=(
                    f"every feature is stored, but the rows of {len(short)} feature "
                    f"type(s) differ between the file and the database; part of a "
                    f"feature written on several rows was lost or invented during loading"
                ),
                expected={f"{name} (rows)": wanted.get(name, 0) for name in short},
                actual={f"{name} (rows)": found.get(name, 0) for name in short},
            )
        return TierResult(
            name=label,
            outcome=Outcome.PASS,
            detail=(
                f"{total_source:,} features in the file, {total_database:,} in the "
                f"database, across {len(source_counts)} type(s); "
                f"{sum(wanted.values()):,} rows in each"
            ),
        )

    return TierResult(
        name=label,
        outcome=Outcome.PASS,
        detail=(
            f"{total_source:,} features in the file, {total_database:,} in the "
            f"database, across {len(source_counts)} type(s)"
        ),
    )


def annotation_files(connection: Connection, assembly_id: int) -> list[tuple[int, str]]:
    """Every annotation input for an assembly, as (source_file_id, path)."""
    rows = connection.execute(
        select(source_file.c.source_file_id, source_file.c.path).where(
            source_file.c.assembly_id == assembly_id,
            source_file.c.file_format != "fasta",
        )
    ).all()
    return [(row[0], row[1]) for row in rows]


def sequences_loaded(connection: Connection, assembly_id: int) -> int:
    return connection.execute(
        select(func.count()).select_from(sequence_region).where(
            sequence_region.c.assembly_id == assembly_id
        )
    ).scalar_one()


def annotation_files_with_format(
    connection: Connection, assembly_id: int
) -> list[tuple[int, str, str, str | None]]:
    """As ``annotation_files``, plus each file's format and detected dialect."""
    rows = connection.execute(
        select(
            source_file.c.source_file_id,
            source_file.c.path,
            source_file.c.file_format,
            source_file.c.detected_dialect,
        ).where(
            source_file.c.assembly_id == assembly_id,
            source_file.c.file_format != "fasta",
        )
    ).all()
    return [(row[0], row[1], row[2], row[3]) for row in rows]


def count_parent_edges(
    connection: Connection,
    assembly_id: int,
    source_file_id: int,
    *,
    computed_edges: bool,
) -> tuple[dict[str | None, int], int]:
    """Edges per linkage method for one file, and the features stating none.

    Counts features, not rows: each feature has exactly one row with
    ``segment_index`` 0.

    Where the file states its own parents (GFF3), every feature the file gave a
    parent must be linked, whatever its type; the loader records that statement
    as ``linkage_method``. That includes the anonymous intron and codon rows
    whose parents were silently dropped before AUDIT-2. A feature the file left
    parentless is top-level by the file's own statement (D-069); those of a type
    that usually takes a parent are returned separately, for the report.

    Where every edge is computed (GenBank), every feature of a type in
    ``LINKED_TYPES`` is expected to have one (D-074).

    A feature that should be linked and is not is counted under ``None``; one
    that is linked although the file named no parent, under ``"unrecorded"``.
    """
    conditions = [
        feature.c.assembly_id == assembly_id,
        feature.c.source_file_id == source_file_id,
        feature.c.segment_index == 0,
    ]
    if computed_edges:
        conditions.append(feature.c.feature_type.in_(sorted(LINKED_TYPES)))
    rows = connection.execute(
        select(feature.c.parent_id, feature.c.linkage_method, feature.c.feature_type)
        .where(*conditions)
    ).all()
    per_method: Counter = Counter()
    top_level = 0
    for parent_id, method, feature_type in rows:
        if not computed_edges and method is None:
            if parent_id is not None:
                per_method["unrecorded"] += 1
            elif feature_type in LINKED_TYPES:
                top_level += 1
            continue
        per_method[method if parent_id is not None else None] += 1
    return dict(per_method), top_level


def count_stated_links(
    connection: Connection, assembly_id: int, source_file_id: int
) -> Counter:
    """Features per verbatim source type that are linked to a parent the file stated.

    The database side of D-092, counted the way the naive pass counts the file:
    one per feature (its row with ``segment_index`` 0), grouped by ``source_type``.
    """
    rows = connection.execute(
        select(feature.c.source_type, func.count())
        .where(
            feature.c.assembly_id == assembly_id,
            feature.c.source_file_id == source_file_id,
            feature.c.segment_index == 0,
            feature.c.linkage_method == "explicit_parent",
            feature.c.parent_id.is_not(None),
        )
        .group_by(feature.c.source_type)
    ).all()
    return Counter({row[0]: row[1] for row in rows})


def parent_edge_tier(
    connection: Connection,
    assembly_id: int,
    source_file_id: int,
    *,
    file_format: str,
    dialect: str | None,
    stated: Counter | None = None,
    label: str = "parent edges",
) -> TierResult:
    """The parent-edge tier for one stored file (AUDIT-1).

    ``stated`` is the naive pass's count of features per type that the file gives
    a parent. With it, the stored links are compared with the file itself rather
    than with what the parser recorded about the file (D-092). Without it (a
    GenBank file, or a GFF3 file that is missing or has changed), only the
    database's own consistency is checked, and the detail says so.
    """
    computed = file_format == "genbank"
    per_method, top_level = count_parent_edges(
        connection, assembly_id, source_file_id, computed_edges=computed
    )
    result = check_parent_edges(
        per_method, dialect="genbank" if computed else (dialect or file_format)
    )
    if per_method.get("unrecorded"):
        result = TierResult(
            label,
            Outcome.FAIL,
            f"{per_method['unrecorded']:,} feature(s) are linked although the file "
            "named no parent for them; an edge was invented during loading",
            {"unrecorded": 0},
            {"unrecorded": per_method["unrecorded"]},
        )
    if result.outcome is not Outcome.FAIL and stated is not None and not computed:
        linked = count_stated_links(connection, assembly_id, source_file_id)
        differing = sorted(
            name
            for name in set(stated) | set(linked)
            if stated.get(name, 0) != linked.get(name, 0)
        )
        if differing:
            shown = "; ".join(
                f"{name}: the file gives {stated.get(name, 0):,} a parent, the "
                f"database links {linked.get(name, 0):,}"
                for name in differing[:5]
            )
            more = f"; and {len(differing) - 5} more type(s)" if len(differing) > 5 else ""
            return TierResult(
                label,
                Outcome.FAIL,
                f"the parents the file states and the links stored differ for "
                f"{len(differing)} feature type(s): {shown}{more}",
                dict(stated),
                dict(linked),
            )
        result = TierResult(
            result.name,
            result.outcome,
            result.detail + f"; the file states {sum(stated.values()):,}",
            result.expected,
            result.actual,
        )
    detail = result.detail
    if top_level:
        detail += f"; {top_level:,} more named no parent and are top-level (D-069)"
    return TierResult(label, result.outcome, detail, result.expected, result.actual)


def _stored_fasta(connection: Connection, assembly_id: int,
                  data_dir: Path | None) -> tuple[Path | None, str | None]:
    """Where the stored assembly should be, or None and why it cannot be said."""
    row = connection.execute(
        select(assembly.c.fasta_path, assembly.c.data_root).where(
            assembly.c.assembly_id == assembly_id
        )
    ).one_or_none()
    if row is None or row.fasta_path is None:
        return None, "no stored assembly is recorded"
    root = data_dir if data_dir is not None else (Path(row.data_root) if row.data_root else None)
    if root is None:
        return None, "the database does not record where the data directory is; pass --data-dir"
    return Path(root) / row.fasta_path, None


def sequence_tiers(
    connection: Connection, assembly_id: int, *, data_dir: Path | None = None,
    stored_tier: TierResult | None = None,
) -> list[TierResult]:
    """Do the stored genes fit the stored assembly? One tier per annotation file.

    Worked out from the stored rows and the stored FASTA, by the same code as
    the check ``load`` makes (``cgload.sequence_check``), so the two give the
    same figures for the same genome; nothing is read from the manifest, so it
    works on a database loaded before the check existed (D-134). An abnormal
    result is a WARN: it says the files are probably wrong, not cgload.
    """
    from cgload.portal.sequence import AssemblySequence
    from cgload.sequence_check import (
        NOT_CHECKED,
        PASSED,
        TOO_FEW,
        Annotation,
        check_annotation,
        indexed_sequences,
    )

    files = annotation_files_with_format(connection, assembly_id)
    if not files:
        return []

    def label(path: str) -> str:
        return "sequence check" if len(files) == 1 else f"sequence check [{Path(path).name}]"

    stored, why = _stored_fasta(connection, assembly_id, data_dir)
    if stored_tier is not None and stored_tier.outcome is not Outcome.PASS and why is None:
        # Missing, changed or unindexed: its bases are not the ones the genes
        # were loaded against, so reading them would say nothing.
        why = f"see the stored assembly tier ({stored_tier.detail})"
    elif stored is not None and not stored.is_file():
        why = f"the stored assembly is missing: {stored}"
    elif stored is not None and not stored.with_name(stored.name + ".fai").is_file():
        why = f"the assembly index is missing: {stored.with_name(stored.name + '.fai')}"
    if why is not None:
        return [TierResult(label(path), Outcome.SKIPPED, f"the assembly cannot be read: {why}")
                for _id, path, _format, _dialect in files]

    regions = connection.execute(
        select(sequence_region.c.source_id, sequence_region.c.circular)
        .where(sequence_region.c.assembly_id == assembly_id)
        .order_by(sequence_region.c.sequence_region_id)
    ).all()
    circular = {row.source_id for row in regions if row.circular}
    annotations = []
    for source_file_id, path, _format, _dialect in files:
        features, is_pseudo = stored_coding(connection, assembly_id, source_file_id)
        annotations.append(Annotation(Path(path).name, features, is_pseudo))
    reader = AssemblySequence(stored, circular=circular)
    try:
        checks = check_annotation(annotations, indexed_sequences(
            reader, [row.source_id for row in regions]), circular=circular)
    except (OSError, ValueError, KeyError) as exc:
        return [TierResult(label(path), Outcome.SKIPPED,
                           f"the assembly cannot be read: {stored}: {exc}")
                for _id, path, _format, _dialect in files]
    finally:
        reader.close()

    results = []
    for (_id, path, _format, _dialect), check in zip(files, checks, strict=True):
        if check.status == NOT_CHECKED:
            results.append(TierResult(label(path), Outcome.SKIPPED,
                                      f"does not apply: {check.figures()}", applies=False))
        elif check.status == TOO_FEW:
            results.append(TierResult(label(path), Outcome.SKIPPED, check.figures(),
                                      applies=False))
        elif check.status == PASSED:
            results.append(TierResult(label(path), Outcome.PASS, check.figures()))
        else:
            detail = check.headline() + " " + check.figures()
            if check.contigs:
                detail += ". Most failures on " + ", ".join(
                    f"{name} ({failing:,} of {tested:,})"
                    for name, failing, tested in check.contigs[:3])
            if check.examples:
                detail += ". For example " + check.examples[0].text()
            results.append(TierResult(label(path), Outcome.WARN, detail))
    return results


def stored_coding(connection: Connection, assembly_id: int, source_file_id: int):
    """One file's stored CDS, start_codon and stop_codon rows, shaped as the
    sequence check reads them, and a rule saying which lie in a pseudogene.

    Each row's line in the input file replaces its row id as ``line_number``,
    because the order of a trans-spliced CDS's rows is the file's (D-068).
    Ancestors are read a level at a time, not the whole file.
    """
    condition = and_(
        feature.c.assembly_id == assembly_id,
        feature.c.source_file_id == source_file_id,
        or_(feature.c.feature_type == "CDS",
            feature.c.source_type.in_(("start_codon", "stop_codon"))),
    )
    features = features_where(connection, condition)
    lines = dict(connection.execute(
        select(feature.c.feature_id, feature.c.source_line).where(condition)).all())
    for item in features:
        for segment in item.segments:
            segment.line_number = lines.get(segment.line_number, segment.line_number)

    parent_of: dict[int, int | None] = {}
    marked: set[int] = set()
    wanted = {item.parent_row_id for item in features if item.parent_row_id is not None}
    while wanted:
        batch_ids = sorted(wanted)
        for begin in range(0, len(batch_ids), 400):
            batch = batch_ids[begin : begin + 400]
            for row in connection.execute(
                select(feature.c.feature_id, feature.c.parent_id, feature.c.source_type)
                .where(feature.c.feature_id.in_(batch))
            ):
                parent_of[row.feature_id] = row.parent_id
                if "pseudo" in row.source_type.lower():
                    marked.add(row.feature_id)
            for row in connection.execute(
                select(feature_attribute.c.feature_id, feature_attribute.c.key,
                       feature_attribute.c.value)
                .where(feature_attribute.c.feature_id.in_(batch),
                       feature_attribute.c.key.in_(("pseudo", "pseudogene")))
            ):
                if row.key == "pseudogene" or row.value.lower() not in ("false", "0", "no"):
                    marked.add(row.feature_id)
        for row_id in batch_ids:
            parent_of.setdefault(row_id, None)
        wanted = {parent for parent in parent_of.values()
                  if parent is not None and parent not in parent_of}

    def is_pseudo(item) -> bool:
        if "pseudo" in item.source_type.lower():
            return True
        node, seen = item.parent_row_id, set()
        while node is not None and node not in seen:
            if node in marked:
                return True
            seen.add(node)
            node = parent_of.get(node)
        return False

    return features, is_pseudo


def stored_assembly_tier(
    connection: Connection, assembly_id: int, *, data_dir: Path | None = None
) -> TierResult:
    """Is the stored assembly still there, and still the file that was loaded?

    Every coordinate in the database refers to it. Its SHA-256 was recorded at
    load time and never checked again, so a deleted or replaced FASTA left a
    database that verified PASS (AUDIT-4, D-079). This tier needs the data
    directory: the one given with ``--data-dir``, or the one recorded at load.
    """
    name = "stored assembly"
    row = connection.execute(
        select(assembly.c.fasta_path, assembly.c.fasta_sha256, assembly.c.data_root).where(
            assembly.c.assembly_id == assembly_id
        )
    ).one_or_none()
    if row is None or row.fasta_path is None:
        return TierResult(name, Outcome.SKIPPED, "no stored assembly is recorded",
                          applies=False)
    root = data_dir if data_dir is not None else (Path(row.data_root) if row.data_root else None)
    if root is None:
        return TierResult(
            name,
            Outcome.SKIPPED,
            "the database does not record where the data directory is; pass --data-dir",
        )
    stored = Path(root) / row.fasta_path
    if not stored.is_file():
        return TierResult(
            name,
            Outcome.FAIL,
            f"the stored assembly is missing: {stored}. Every coordinate in the "
            f"database refers to it. If the data directory moved, pass --data-dir.",
        )
    index = stored.with_name(stored.name + ".fai")
    if not index.is_file():
        return TierResult(name, Outcome.FAIL, f"the assembly index is missing: {index}")
    digest = sha256_of(stored)
    if row.fasta_sha256 and digest != row.fasta_sha256:
        return TierResult(
            name,
            Outcome.FAIL,
            f"{stored} has changed since it was loaded: SHA-256 {digest[:12]}..., "
            f"recorded {row.fasta_sha256[:12]}...",
        )
    return TierResult(
        name, Outcome.PASS, f"{stored} and its index are present; SHA-256 matches the load"
    )

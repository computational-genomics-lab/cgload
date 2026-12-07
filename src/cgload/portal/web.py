"""The portal's web application: pages for people, JSON for programs (D-111).

Read-only by construction. Every route answers GET (and HEAD); nothing takes a
form that changes state, so there is no session, no cookie and nothing for a
cross-site request to forge. What a request may say is bounded before it is
used: a search is at most ``MAX_QUERY_LENGTH`` characters, a region at most
``MAX_REGION_TEXT``, a page number at most ``MAX_PAGE``, and a file is served
only if it is one of the four files of an assembly's directory that a genome
browser reads. Values from the database reach a page through Jinja's
autoescaping, and the one drawing made in Python escapes its labels.

Every response carries a Content-Security-Policy that allows scripts from the
portal itself and nowhere else, and no inline script, so text a file put in an
attribute cannot run in a reader's browser even if it got past the escaping.
"""

from __future__ import annotations

import logging
import re
import threading
from urllib.parse import quote

from flask import (
    Flask,
    Response,
    abort,
    jsonify,
    make_response,
    redirect,
    render_template,
    request,
    send_file,
    url_for,
)
from flask.json.provider import DefaultJSONProvider
from markupsafe import Markup
from werkzeug.exceptions import HTTPException

from cgload import __version__
from cgload.db.export_source import StoredFeature, load_context
from cgload.export import export_gff3
from cgload.portal import blast as blasting
from cgload.portal import summary as genome_summary
from cgload.portal.data import (
    ANNOTATION_FILENAME,
    FILTER_BASE_LIMIT,
    FILTER_LOOK_LIMIT,
    REGION_LIMIT,
    SHOWN_GC_BASES,
    FamilyView,
    FeatureFilter,
    Genome,
    PortalData,
    case_forms,
    display_name,
    exceptions,
    genetic_code,
)
from cgload.portal.model import gene_model_svg
from cgload.portal.search import MAX_QUERY_LENGTH, RANK_LABELS
from cgload.portal.sequence import GENETIC_CODES, fasta_text
from cgload.query import QueryError, resolve_region

log = logging.getLogger("cgload.portal")

MAX_REGION_TEXT = 300
MAX_PAGE = 1000
PER_PAGE = 50
#: Features of one type a page lists (D-125); with MAX_PAGE, the first 100,000.
TYPE_PER_PAGE = 100
#: The longest feature type a page is asked for: SO's names are far shorter.
MAX_TYPE_LENGTH = 128
#: The largest length a filter takes, in bases: past any chromosome.
MAX_LENGTH_BOUND = 10_000_000_000
#: The longest GO text a filter takes: an ID, or a few words of a name.
MAX_GO_TEXT = 100
#: The most GO texts one filter takes: terms ticked, and one typed (D-127).
MAX_GO_ASKED = 60
#: The most digits a row number has: far past any database's rows.
MAX_ROW_DIGITS = 18
#: Bases either side of a feature in its browser view.
FLANK = 0.15

CONTENT_SECURITY_POLICY = "; ".join([
    "default-src 'self'",
    "script-src 'self'",
    # igv.js sets styles from script; no stylesheet comes from anywhere else.
    "style-src 'self' 'unsafe-inline'",
    "img-src 'self' data: blob:",
    "connect-src 'self'",
    "font-src 'self' data:",
    "worker-src 'self' blob:",
    "object-src 'none'",
    "base-uri 'none'",
    "form-action 'self'",
    "frame-ancestors 'none'",
])
SECURITY_HEADERS = {
    "Content-Security-Policy": CONTENT_SECURITY_POLICY,
    "X-Content-Type-Options": "nosniff",
    "X-Frame-Options": "DENY",
    "Referrer-Policy": "same-origin",
    "Cross-Origin-Opener-Policy": "same-origin",
    "Cross-Origin-Resource-Policy": "same-origin",
    "Permissions-Policy": "camera=(), microphone=(), geolocation=(), interest-cohort=()",
}

#: How much of a sequence a page shows, to read and to copy; its FASTA download
#: has all of it (D-124). Whole proteins and most coding sequences fit.
SEQUENCE_SHOWN = 10_000

#: The sequences of a feature, in the order its page lists them, with their names.
SEQUENCE_KINDS = (("genomic", "Genomic span"), ("spliced", "Spliced (exons joined)"),
                  ("cds", "Coding sequence"), ("protein", "Protein"))


def shown_sequence(header: str, sequence: str, unit: str, total: int | None = None) -> dict:
    """What a page shows of one sequence: FASTA of at most ``SEQUENCE_SHOWN``
    letters, whose header says so when the sequence is longer (D-124).
    ``total`` is the whole length when only the start of it was read."""
    total = len(sequence) if total is None else total
    cut = total > SEQUENCE_SHOWN
    if cut:
        header += f" (first {SEQUENCE_SHOWN:,} of {total:,} {unit})"
    return {"fasta": fasta_text(header, sequence[:SEQUENCE_SHOWN]), "cut": cut,
            "length": total, "unit": unit, "shown": SEQUENCE_SHOWN}


def feature_header(genome: Genome, item, kind: str) -> str:
    """The FASTA header of a feature's sequence, on its page and in its download."""
    name = item.source_id or f"row{item.row_id}"
    return (f"{name} {kind} {item.seqid}:{item.start}-{item.end}({item.strand}) "
            f"{genome.organism}")


def region_header(genome: Genome, region) -> str:
    """The FASTA header of a region, on its page and in its download."""
    return f"{region.seqid}:{region.start}-{region.end} {genome.organism}"

#: cgload's documentation, which a page links to where it says what whoever runs
#: the portal can add (D-123).
DOCS_URL = "https://github.com/computational-genomics-lab/cgload/blob/main/docs"

#: Where a cross-reference prefix leads. Only accessions of the expected form
#: become links, and each is quoted into the URL.
XREF_LINKS: dict[str, tuple[str, str]] = {
    "GeneID": (r"\d+", "https://www.ncbi.nlm.nih.gov/gene/{}"),
    "Genbank": (r"[A-Z]{1,6}_?\d+(?:\.\d+)?", "https://www.ncbi.nlm.nih.gov/nuccore/{}"),
    "GenBank": (r"[A-Z]{1,6}_?\d+(?:\.\d+)?", "https://www.ncbi.nlm.nih.gov/nuccore/{}"),
    "HGNC": (r"HGNC:\d+", "https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/{}"),
    "MIM": (r"\d+", "https://www.omim.org/entry/{}"),
    "UniProtKB/Swiss-Prot": (r"[A-Z0-9]{6,10}", "https://www.uniprot.org/uniprotkb/{}"),
    "UniProtKB/TrEMBL": (r"[A-Z0-9]{6,10}", "https://www.uniprot.org/uniprotkb/{}"),
    "FLYBASE": (r"FBgn\d+", "https://flybase.org/reports/{}"),
    "FlyBase": (r"FBgn\d+", "https://flybase.org/reports/{}"),
    "SGD": (r"S\d+", "https://www.yeastgenome.org/locus/{}"),
    "MGI": (r"MGI:\d+", "https://www.informatics.jax.org/marker/{}"),
    "ZFIN": (r"ZDB-GENE-[\d-]+", "https://zfin.org/{}"),
    "WormBase": (r"WBGene\d+", "https://wormbase.org/species/c_elegans/gene/{}"),
    "Ensembl": (r"ENS[A-Z]*\d+(?:\.\d+)?", "https://www.ensembl.org/id/{}"),
    "miRBase": (r"MI\d+", "https://www.mirbase.org/hairpin/{}"),
    "taxon": (r"\d+", "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={}"),
    "GO": (r"GO:\d{7}", "https://www.ebi.ac.uk/QuickGO/term/{}"),
    "InterPro": (r"IPR\d{6}", "https://www.ebi.ac.uk/interpro/entry/InterPro/{}"),
}
#: Functional annotation: analysis -> (accession form, URL).
TERM_LINKS: dict[str, tuple[str, str]] = {
    "GO": (r"GO:\d{7}", "https://www.ebi.ac.uk/QuickGO/term/{}"),
    # NCBI's gene2go, stored with the term's aspect (D-121)
    "GO_function": (r"GO:\d{7}", "https://www.ebi.ac.uk/QuickGO/term/{}"),
    "GO_process": (r"GO:\d{7}", "https://www.ebi.ac.uk/QuickGO/term/{}"),
    "GO_component": (r"GO:\d{7}", "https://www.ebi.ac.uk/QuickGO/term/{}"),
    "Pfam": (r"PF\d{5}", "https://www.ebi.ac.uk/interpro/entry/pfam/{}"),
    "InterPro": (r"IPR\d{6}", "https://www.ebi.ac.uk/interpro/entry/InterPro/{}"),
    "KEGG_ko": (r"(?:ko:)?(?P<acc>K\d{5})", "https://www.kegg.jp/entry/{}"),
    "KEGG_Pathway": (r"(?:ko|map)\d{5}", "https://www.kegg.jp/pathway/{}"),
    "KEGG_Module": (r"M\d{5}", "https://www.kegg.jp/module/{}"),
    "KEGG_Reaction": (r"R\d{5}", "https://www.kegg.jp/entry/{}"),
    "EC": (r"\d+\.\d+\.\d+\.\d+", "https://enzyme.expasy.org/EC/{}"),
    "PANTHER": (r"PTHR\d+(?::SF\d+)?",
                "https://www.pantherdb.org/panther/family.do?clsAccession={}"),
}


def _link(form: str, template: str, value: str) -> str | None:
    match = re.fullmatch(form, value)
    if match is None:
        return None
    accession = match.groupdict().get("acc") or value
    return template.format(quote(accession, safe=":"))


def xref_link(value: str) -> str | None:
    prefix, _, accession = value.partition(":")
    rule = XREF_LINKS.get(prefix)
    if rule is None:
        return None
    if prefix == "GO":  # GO:0005524 is the accession whole
        accession = value
    return _link(rule[0], rule[1], accession)


def term_link(analysis: str, accession: str) -> str | None:
    rule = TERM_LINKS.get(analysis)
    return None if rule is None else _link(rule[0], rule[1], accession)


feature_name = display_name


def feature_note(item: StoredFeature) -> str:
    for key in ("product", "description", "Note"):
        values = item.attributes.get(key)
        if values:
            return values[0]
    return ""


def feature_json(item: StoredFeature) -> dict:
    return {
        "row": item.row_id,
        "id": item.source_id,
        "name": feature_name(item),
        "type": item.feature_type,
        "source_type": item.source_type,
        "seqid": item.seqid,
        "start": item.start,
        "end": item.end,
        "strand": item.strand,
        "segments": [[segment.start, segment.end, segment.phase] for segment in item.segments],
        "parent": item.parent_source_id,
        "attributes": item.attributes,
    }


def genome_json(genome: Genome) -> dict:
    return {
        "id": genome.assembly_id,
        "organism": genome.organism,
        "strain": genome.strain,
        "name": genome.full_name,
        "summary": url_for("api_summary", assembly_id=genome.assembly_id),
        "assembly": genome.name,
        "accession": genome.accession,
        "sequences": genome.sequences,
        "features": genome.features,
        "rows": genome.rows,
        "loaded_by": genome.cgload_version,
        "loaded_at": genome.loaded_at.isoformat() if genome.loaded_at else None,
        "searchable": genome.indexed is not None,
        "files": {name: url_for("data_file", assembly_id=genome.assembly_id, name=name)
                  for name in ("assembly.fa", "assembly.fa.fai", ANNOTATION_FILENAME,
                               ANNOTATION_FILENAME + ".tbi")
                  if genome.path(name) is not None},
    }


class SafeJSONProvider(DefaultJSONProvider):
    """JSON with <, >, & and ' written as escapes, so a value from a file is
    inert even where a browser is made to read JSON as HTML."""

    sort_keys = False

    def dumps(self, obj, **kwargs) -> str:
        text = super().dumps(obj, **kwargs)
        return (text.replace("<", "\\u003c").replace(">", "\\u003e")
                .replace("&", "\\u0026").replace("'", "\\u0027"))


#: Row and assembly ids are 32-bit integers in the schema; a larger number in a
#: URL names nothing, and must not reach the driver as an overflowing value.
MAX_ID = 2**31 - 1


def create_app(portal: PortalData, *, title: str = "cgload portal",
               count_in_background: bool = True, blast: blasting.Blast | None = None) -> Flask:
    """The Flask application serving ``portal``, and BLAST through ``blast``."""
    app = Flask(__name__)
    app.json_provider_class = SafeJSONProvider
    app.json = SafeJSONProvider(app)
    app.config.update(
        # Only a BLAST search sends a body: one query of at most 10,000 letters.
        MAX_CONTENT_LENGTH=64 * 1024,
        JSON_SORT_KEYS=False,
        SEND_FILE_MAX_AGE_DEFAULT=3600,
        TEMPLATES_AUTO_RELOAD=False,
    )
    app.extensions["cgload_portal"] = portal
    app.extensions["cgload_blast"] = blast

    def blast_on() -> bool:
        return blast is not None and blast.ready

    if count_in_background:
        threading.Thread(target=_count, args=(portal,), daemon=True,
                         name="cgload-portal-count").start()

    @app.context_processor
    def _globals():
        return {"portal_title": title, "version": __version__, "feature_name": feature_name,
                "feature_note": feature_note, "xref_link": xref_link, "term_link": term_link,
                "rank_labels": RANK_LABELS, "max_query": MAX_QUERY_LENGTH,
                "genomes_all": portal.genomes, "blast_on": blast_on(), "bp": genome_summary.bp,
                "percent": genome_summary.percent,
                "source_words": genome_summary.source_words,
                "top_terms": genome_summary.TOP_TERMS, "docs_url": DOCS_URL}

    @app.after_request
    def _headers(response: Response) -> Response:
        for name, value in SECURITY_HEADERS.items():
            response.headers.setdefault(name, value)
        if request.path.startswith(("/g/", "/api/")) and "/files/" not in request.path:
            response.headers.setdefault("Cache-Control", "no-store")
        return response

    # -- arguments -----------------------------------------------------------

    def text_arg(name: str, limit: int) -> str:
        value = request.args.get(name, "")
        if len(value) > limit:
            abort(400, description=f"'{name}' is at most {limit} characters")
        return value.strip()

    def page_arg() -> int:
        raw = request.args.get("page", "1")
        if not (raw.isascii() and raw.isdigit()) or not 1 <= int(raw) <= MAX_PAGE:
            abort(400, description=f"'page' is a number from 1 to {MAX_PAGE}")
        return int(raw)

    def genome_or_404(assembly_id: int) -> Genome:
        try:
            return portal.genome(assembly_id)
        except LookupError as exc:
            abort(404, description=str(exc))

    def family_or_404(genome: Genome, row: int) -> FamilyView:
        if row > MAX_ID:
            abort(404, description=f"no feature {row} in {genome.label}")
        try:
            return portal.family(genome, row)
        except LookupError as exc:
            abort(404, description=str(exc))

    def feature_url(genome: Genome, item: StoredFeature) -> str:
        return url_for("feature_page", assembly_id=genome.assembly_id, row=item.row_id)

    def browser_view(genome: Genome, seqid: str, start: int, end: int) -> dict | None:
        files = {name: genome.path(name) for name in
                 ("assembly.fa", "assembly.fa.fai", ANNOTATION_FILENAME,
                  ANNOTATION_FILENAME + ".tbi")}
        if files["assembly.fa"] is None or files["assembly.fa.fai"] is None:
            return None
        pad = max(int((end - start + 1) * FLANK), 50)
        view = {
            "name": genome.label,
            "fasta": url_for("data_file", assembly_id=genome.assembly_id, name="assembly.fa"),
            "fai": url_for("data_file", assembly_id=genome.assembly_id,
                           name="assembly.fa.fai"),
            "locus": f"{seqid}:{max(start - pad, 1)}-{end + pad}",
            "seqid": seqid,
            "locate": url_for("locate", assembly_id=genome.assembly_id) + "?q=$FEATURE$",
        }
        if files[ANNOTATION_FILENAME] and files[ANNOTATION_FILENAME + ".tbi"]:
            view["gff"] = url_for("data_file", assembly_id=genome.assembly_id,
                                  name=ANNOTATION_FILENAME)
            view["tbi"] = url_for("data_file", assembly_id=genome.assembly_id,
                                  name=ANNOTATION_FILENAME + ".tbi")
        # Other names of the genome's sequences, for a visitor's own tracks and
        # the browser's box (D-125), with two of this sequence's to show.
        names = portal.aliases(genome)
        if names:
            view["aliases"] = url_for("aliases_file", assembly_id=genome.assembly_id)
        here = names.get(seqid, [])
        view["also"] = ([name for name in here if name.startswith("chr")][:1]
                        + [name for name in here if not name.lower().startswith("chr")][:1])
        return view

    # -- pages -----------------------------------------------------------------

    @app.get("/")
    def index():
        return render_template("index.html", genomes=portal.genomes())

    @app.get("/about")
    def about():
        return render_template("about.html")

    @app.get("/search")
    def search_all():
        query = text_arg("q", MAX_QUERY_LENGTH)
        groups = []
        if query:
            for genome in portal.genomes():
                try:
                    result, rows, total = portal.search(genome, query, per_page=5, limit=200)
                except QueryError as exc:
                    abort(400, description=str(exc))
                if rows:
                    groups.append((genome, rows, total, result.truncated))
        return render_template("search_all.html", query=query, groups=groups)

    def go_link(genome: Genome):
        """Where a GO term of a genome's summary leads: the genes that carry it,
        the very genes the chart counts (D-126)."""
        def link(term: dict) -> str:
            return url_for("features_page", assembly_id=genome.assembly_id, type="gene",
                           go=term["id"])
        return link

    @app.get("/g/<int:assembly_id>/")
    def genome_page(assembly_id: int):
        genome = genome_or_404(assembly_id)
        summary = portal.summary(genome, compute=not count_in_background)
        charts = {}
        if summary and "error" not in summary:
            # Each chart escapes every label itself (summary.py), and a test
            # feeds it a GO term whose name is a script.
            charts = {name: Markup(drawing)  # noqa: S704  # nosec B704
                      for name, drawing in (
                          ("sequences", genome_summary.sequence_chart(summary)),
                          ("genes", genome_summary.gene_chart(summary)),
                          ("go", genome_summary.go_chart(summary, go_link(genome))))}
        return render_template(
            "genome.html", genome=genome, types=portal.counts_by_type(assembly_id),
            sequences=portal.longest_sequences(assembly_id), aliases=portal.aliases(genome),
            analyses=portal.analyses(assembly_id), files=portal.source_files(assembly_id),
            receipt=genome.receipt(), summary=summary, charts=charts,
            **filter_choices(genome))

    def offers_go(genome: Genome) -> bool:
        """Whether the filter offers a GO term: the genome's genes carry some,
        as its summary counts them. Until the summary is made it does, and a GO
        filter finds out (D-126)."""
        summary = portal.summary(genome, compute=False)
        if summary and "error" not in summary:
            return bool(summary["go"]["genes_with_terms"])
        return True

    def filter_choices(genome: Genome) -> dict:
        """What the filter's form offers beyond typing (D-127), from the genome's
        summary once it is made: each type's shortest and longest feature, for
        the length's slider, and the GO terms most genes carry, to tick."""
        summary = portal.summary(genome, compute=False)
        ready = bool(summary) and "error" not in summary
        return {"has_go": offers_go(genome),
                "lengths": summary.get("lengths", {}) if ready else {},
                "go_choices": summary["go"]["top"] if ready else []}

    def number_arg(name: str, *, low: float, high: float, whole: bool):
        """An optional bound of the filter: None when absent or empty."""
        raw = request.args.get(name, "").strip()
        if not raw:
            return None
        try:
            value = int(raw) if whole else float(raw)
        except ValueError:
            abort(400, description=f"'{name}' is a {'whole ' if whole else ''}number")
        if not low <= value <= high:
            abort(400, description=f"'{name}' is from {low:g} to {high:g}")
        return value

    def filter_args(genome: Genome) -> tuple[FeatureFilter, str | None]:
        """The filter a genome page's form asks for (D-126), and the type asked
        for when a GO term made it genes instead."""
        asked = text_arg("type", MAX_TYPE_LENGTH) or "gene"
        go = go_args()
        wanted = FeatureFilter(
            # GO terms are counted per gene (the summary's), so a GO term lists genes.
            type_name="gene" if go else asked,
            min_length=number_arg("min_length", low=0, high=MAX_LENGTH_BOUND, whole=True),
            max_length=number_arg("max_length", low=0, high=MAX_LENGTH_BOUND, whole=True),
            min_gc=number_arg("min_gc", low=0, high=100, whole=False),
            max_gc=number_arg("max_gc", low=0, high=100, whole=False),
            go=go)
        for low, high, what in ((wanted.min_length, wanted.max_length, "length"),
                                (wanted.min_gc, wanted.max_gc, "GC content")):
            if low is not None and high is not None and low > high:
                abort(400, description=f"the least {what} asked for is more than the most")
        if not portal.features_of_type(genome, wanted.type_name, per_page=1)[1]:
            abort(404, description=f"{genome.label} has no feature of type "
                                   f"{wanted.type_name!r}")
        return wanted, (asked if go and asked != "gene" else None)

    def go_args() -> tuple[str, ...]:
        """The filter's GO texts: the terms ticked and the one typed, each once,
        blanks left out (D-127)."""
        texts = request.args.getlist("go")
        if len(texts) > MAX_GO_ASKED:
            abort(400, description=f"a filter takes at most {MAX_GO_ASKED} GO terms")
        if any(len(text) > MAX_GO_TEXT for text in texts):
            abort(400, description=f"'go' is at most {MAX_GO_TEXT} characters")
        return tuple(dict.fromkeys(text.strip() for text in texts if text.strip()))

    def filter_url(genome: Genome, wanted: FeatureFilter, **more) -> str:
        """A features page's address for this filter, with ``more`` arguments."""
        args = {"type": wanted.type_name, "min_length": wanted.min_length,
                "max_length": wanted.max_length, "min_gc": wanted.min_gc,
                "max_gc": wanted.max_gc, "go": list(wanted.go), **more}
        return url_for("features_page", assembly_id=genome.assembly_id,
                       **{name: value for name, value in args.items()
                          if value is not None and value != []})

    def listing(genome: Genome) -> dict:
        """One page of a type's features, filtered or not, for the page and the
        API alike (D-125, D-126)."""
        wanted, switched = filter_args(genome)
        if not wanted.narrows:
            page = page_arg()
            items, total = portal.features_of_type(genome, wanted.type_name, page=page,
                                                   per_page=TYPE_PER_PAGE)
            pages = min(-(-total // TYPE_PER_PAGE), MAX_PAGE)
            if page > pages:
                abort(404, description=f"page {page} of {pages}")
            rows = list(zip(items, portal.gc_of(genome, items), strict=True))
            return {"wanted": wanted, "switched": switched, "rows": rows, "total": total,
                    "page": page, "pages": pages, "after": None, "looked": None,
                    "terms": [], "carriers": None, "unmatched": [], "start": 0,
                    "next_url": None}
        raw = request.args.get("after", "0")
        if not (raw.isascii() and raw.isdigit() and len(raw) <= MAX_ROW_DIGITS):
            abort(400, description="'after' is a row number")
        start = int(raw)
        try:
            found = portal.filter_features(genome, wanted, after=start,
                                           per_page=TYPE_PER_PAGE)
        except FileNotFoundError:
            abort(404, description="GC content needs the assembly file, which is not in "
                                   "the data directory the portal was given")
        rows = found.rows
        if not wanted.by_gc:
            items = [item for item, _ in rows]
            rows = list(zip(items, portal.gc_of(genome, items), strict=True))
        return {"wanted": wanted, "switched": switched, "rows": rows, "total": None,
                "page": None, "pages": None, "after": found.after, "looked": found.looked,
                "terms": found.terms, "carriers": found.carriers if wanted.go else None,
                "unmatched": found.unmatched,
                "start": start,
                "next_url": (filter_url(genome, wanted, after=found.after)
                             if found.after is not None else None)}

    @app.get("/g/<int:assembly_id>/features")
    def features_page(assembly_id: int):
        """A type's features, a page at a time (D-125), filtered by length, GC
        content and GO term if asked (D-126)."""
        genome = genome_or_404(assembly_id)
        listed = listing(genome)
        return render_template(
            "features.html", genome=genome, per_page=TYPE_PER_PAGE,
            look_limit=FILTER_LOOK_LIMIT, base_limit=FILTER_BASE_LIMIT,
            shown_limit=SHOWN_GC_BASES,
            types=portal.counts_by_type(assembly_id),
            first_url=filter_url(genome, listed["wanted"]),
            **dict(filter_choices(genome), **listed,
                   has_go=offers_go(genome) or bool(listed["wanted"].go)))

    @app.get("/g/<int:assembly_id>/aliases.tab")
    def aliases_file(assembly_id: int):
        """The genome's sequences' other names, in igv.js's alias format: one
        sequence a line, its own name first, then each alias in the forms of
        its letters' case that igv.js needs to match it whatever the case
        (D-125)."""
        genome = genome_or_404(assembly_id)
        lines = ["\t".join(dict.fromkeys([seqid, *(form for name in names
                                                   for form in case_forms(name))]))
                 for seqid, names in sorted(portal.aliases(genome).items())]
        return Response("".join(line + "\n" for line in lines),
                        mimetype="text/tab-separated-values")

    @app.get("/g/<int:assembly_id>/search")
    def search_page(assembly_id: int):
        genome = genome_or_404(assembly_id)
        query = text_arg("q", MAX_QUERY_LENGTH)
        page = page_arg()
        if not query:
            return redirect(url_for("genome_page", assembly_id=assembly_id))
        try:
            result, rows, total = portal.search(genome, query, page=page, per_page=PER_PAGE)
        except QueryError as exc:
            abort(400, description=str(exc))
        if total == 1 and page == 1 and rows:
            return redirect(feature_url(genome, rows[0][1]))
        pages = max((total + PER_PAGE - 1) // PER_PAGE, 1)
        return render_template("search.html", genome=genome, query=query, result=result,
                               rows=rows, total=total, page=page, pages=pages)

    @app.get("/g/<int:assembly_id>/id/<path:source_id>")
    def by_source_id(assembly_id: int, source_id: str):
        genome = genome_or_404(assembly_id)
        if len(source_id) > MAX_QUERY_LENGTH * 3:
            abort(400, description="that ID is too long")
        try:
            row = portal.row_of_id(genome, source_id)
        except LookupError as exc:
            abort(404, description=str(exc))
        return redirect(url_for("feature_page", assembly_id=assembly_id, row=row))

    @app.get("/g/<int:assembly_id>/f/<int:row>")
    def feature_page(assembly_id: int, row: int):
        genome = genome_or_404(assembly_id)
        family = family_or_404(genome, row)
        item = family.selected
        try:
            sequences = portal.sequences_of(family, item)
        except (FileNotFoundError, ValueError, KeyError) as exc:
            log.warning("no sequence for %s: %s", item.source_id, exc)
            sequences = {}
        # The drawing escapes every label itself (model.py), and a test feeds it
        # a name that is a script (tests/test_portal_security.py).
        drawing = gene_model_svg(family, lambda member: feature_url(genome, member))
        model = Markup(drawing)  # noqa: S704  # nosec B704
        code = genetic_code(item) if item.feature_type == "CDS" else None
        blast_links = []
        for kind, program in (("protein", "blastp"), ("cds", "blastn")):
            if kind not in sequences:
                continue
            accession = (item.attributes.get("protein_id") or [None])[0] \
                if kind == "protein" else None
            here = (url_for("blast_page", **{"from": f"{assembly_id}:{row}:{kind}"})
                    if blast_on() and len(sequences[kind]) <= blasting.MAX_QUERY else None)
            there = blasting.ncbi_url(program, sequences[kind].rstrip("*"), accession)
            if here or there:
                blast_links.append({"kind": kind, "program": program, "here": here,
                                    "ncbi": there})
        shown = [dict(shown_sequence(feature_header(genome, item, kind), sequences[kind],
                                     "aa" if kind == "protein" else "bp"),
                      kind=kind, label=label,
                      url=url_for("feature_fasta", assembly_id=assembly_id, row=row, kind=kind))
                 for kind, label in SEQUENCE_KINDS if kind in sequences]
        return render_template(
            "feature.html", genome=genome, family=family, item=item, model=model,
            sequences=sequences, shown=shown, notes=exceptions(item), blast_links=blast_links,
            code=(code, GENETIC_CODES[code][2]) if code else None,
            browser=browser_view(genome, family.top.seqid, family.top.start, family.top.end),
            members=family.depth_first(), feature_url=lambda m: feature_url(genome, m))

    @app.get("/g/<int:assembly_id>/region")
    def region_page(assembly_id: int):
        genome = genome_or_404(assembly_id)
        text = text_arg("r", MAX_REGION_TEXT)
        if not text:
            return redirect(url_for("genome_page", assembly_id=assembly_id))
        try:
            region, listed, more = portal.region(genome, text)
        except QueryError as exc:
            abort(400, description=str(exc))
        too_long = region.end - region.start + 1 > REGION_LIMIT
        shown = None
        if not too_long:
            # Only what the page shows is read; the download reads the rest.
            last = min(region.end, region.start + SEQUENCE_SHOWN - 1)
            try:
                bases = portal.sequence(genome).fetch(region.seqid, region.start, last)
            except (FileNotFoundError, ValueError, KeyError) as exc:
                log.warning("no sequence for %s: %s", text, exc)
            else:
                shown = shown_sequence(region_header(genome, region), bases, "bp",
                                       total=region.end - region.start + 1)
        return render_template(
            "region.html", genome=genome, region=region, listed=listed, more=more,
            shown=shown, too_long=too_long, region_limit=REGION_LIMIT,
            browser=browser_view(genome, region.seqid, region.start, region.end),
            feature_url=lambda m: feature_url(genome, m))

    # -- downloads -------------------------------------------------------------

    @app.get("/g/<int:assembly_id>/f/<int:row>/<kind>.fa")
    def feature_fasta(assembly_id: int, row: int, kind: str):
        genome = genome_or_404(assembly_id)
        family = family_or_404(genome, row)
        if kind not in ("genomic", "spliced", "cds", "protein"):
            abort(404, description=f"no {kind} sequence")
        try:
            sequences = portal.sequences_of(family, family.selected)
        except (FileNotFoundError, ValueError, KeyError) as exc:
            abort(404, description=f"the sequence cannot be read: {exc}")
        if kind not in sequences:
            abort(404, description=f"a {family.selected.feature_type} has no {kind} sequence")
        item = family.selected
        name = item.source_id or f"row{item.row_id}"
        return _download(fasta_text(feature_header(genome, item, kind), sequences[kind]),
                         f"{_safe(name)}.{kind}.fa")

    @app.get("/g/<int:assembly_id>/f/<int:row>/family.gff3")
    def family_gff3(assembly_id: int, row: int):
        genome = genome_or_404(assembly_id)
        family = family_or_404(genome, row)
        with portal.engine.connect() as connection:
            context = load_context(connection, assembly_id)
        text, _ = export_gff3(
            family.members, version=context.cgload_version,
            vocabulary_hash=context.vocabulary_hash,
            sequence_regions={family.top.seqid: context.sequence_regions[family.top.seqid]},
            comments=[f"cgload portal: the family of {family.top.source_id or 'a feature'}"])
        name = family.top.source_id or f"row{family.top.row_id}"
        return _download(text, f"{_safe(name)}.gff3")

    @app.get("/g/<int:assembly_id>/region.fa")
    def region_fasta(assembly_id: int):
        genome = genome_or_404(assembly_id)
        text = text_arg("r", MAX_REGION_TEXT)
        try:
            with portal.engine.connect() as connection:
                region = resolve_region(connection, assembly_id, portal.unalias(genome, text))
        except QueryError as exc:
            abort(400, description=str(exc))
        if region.end - region.start + 1 > REGION_LIMIT:
            abort(400, description=f"a region download is at most {REGION_LIMIT:,} bp; "
                                   "the whole assembly is a file of its own")
        try:
            bases = portal.sequence(genome).fetch(region.seqid, region.start, region.end)
        except (FileNotFoundError, ValueError, KeyError) as exc:
            abort(404, description=f"the sequence cannot be read: {exc}")
        return _download(fasta_text(region_header(genome, region), bases),
                         f"{_safe(region.seqid)}_{region.start}-{region.end}.fa")

    @app.get("/g/<int:assembly_id>/files/<name>")
    def data_file(assembly_id: int, name: str):
        genome = genome_or_404(assembly_id)
        path = genome.path(name)
        if path is None:
            abort(404, description="no such file")
        response = send_file(path, conditional=True, download_name=name,
                             mimetype="application/octet-stream")
        response.headers["Accept-Ranges"] = "bytes"
        return response

    # -- JSON ----------------------------------------------------------------

    @app.get("/healthz")
    def health():
        with portal.engine.connect() as connection:
            connection.exec_driver_sql("SELECT 1")
        return jsonify(status="ok", version=__version__, genomes=len(portal.genomes()))

    @app.get("/api/v1/genomes")
    def api_genomes():
        return jsonify(genomes=[genome_json(genome) for genome in portal.genomes()])

    @app.get("/api/v1/genomes/<int:assembly_id>/summary")
    def api_summary(assembly_id: int):
        genome = genome_or_404(assembly_id)
        summary = portal.summary(genome, compute=not count_in_background)
        if summary is None:
            response = jsonify(error="the portal is still computing this genome's summary",
                               status=503)
            response.status_code = 503
            response.headers["Retry-After"] = "30"
            return response
        if "error" in summary:
            return jsonify(error=summary["error"], status=500), 500
        return jsonify(genome=assembly_id, name=genome.full_name, **summary)

    @app.get("/api/v1/genomes/<int:assembly_id>/search")
    def api_search(assembly_id: int):
        genome = genome_or_404(assembly_id)
        query = text_arg("q", MAX_QUERY_LENGTH)
        page = page_arg()
        try:
            result, rows, total = portal.search(genome, query, page=page, per_page=PER_PAGE)
        except QueryError as exc:
            abort(400, description=str(exc))
        return jsonify(query=query, total=total, truncated=result.truncated,
                       searchable=result.indexed, page=page,
                       results=[{"matched_by": RANK_LABELS[match.rank], "field": match.field,
                                 "feature": feature_json(item),
                                 "top": None if top is None else feature_json(top)}
                                for match, item, top in rows])

    @app.get("/api/v1/genomes/<int:assembly_id>/features/<int:row>")
    def api_feature(assembly_id: int, row: int):
        genome = genome_or_404(assembly_id)
        family = family_or_404(genome, row)
        return jsonify(feature=feature_json(family.selected), top=feature_json(family.top),
                       family=[feature_json(item) for item in family.members],
                       annotations={str(key): value for key, value in
                                    family.annotations.items()})

    @app.get("/api/v1/genomes/<int:assembly_id>/features")
    def api_features(assembly_id: int):
        genome = genome_or_404(assembly_id)
        listed = listing(genome)
        wanted = listed["wanted"]
        return jsonify(
            type=wanted.type_name,
            filter={"min_length": wanted.min_length, "max_length": wanted.max_length,
                    "min_gc": wanted.min_gc, "max_gc": wanted.max_gc, "go": list(wanted.go)},
            asked_type=listed["switched"],
            total=listed["total"], page=listed["page"], pages=listed["pages"],
            looked=listed["looked"], after=listed["after"],
            go_terms=[{"id": go_id, "name": name} for go_id, name in listed["terms"]],
            go_genes=listed["carriers"], go_unmatched=listed["unmatched"],
            features=[dict(feature_json(item), gc=gc) for item, gc in listed["rows"]])

    @app.get("/api/v1/genomes/<int:assembly_id>/region")
    def api_region(assembly_id: int):
        genome = genome_or_404(assembly_id)
        text = text_arg("r", MAX_REGION_TEXT)
        try:
            region, listed, more = portal.region(genome, text)
        except QueryError as exc:
            abort(400, description=str(exc))
        return jsonify(region={"seqid": region.seqid, "start": region.start, "end": region.end},
                       features=[feature_json(item) for item in listed], truncated=more)

    @app.get("/g/<int:assembly_id>/locate")
    def locate(assembly_id: int):
        """For the genome browser's search box: where the best match lies."""
        genome = genome_or_404(assembly_id)
        query = text_arg("q", MAX_QUERY_LENGTH)
        if not query:
            return jsonify([])
        try:
            _, rows, _ = portal.search(genome, query, per_page=1, limit=50)
        except QueryError:
            return jsonify([])
        return jsonify([{"chromosome": item.seqid, "start": item.start, "end": item.end,
                         "name": feature_name(item)} for _, item, _ in rows])

    # -- BLAST -----------------------------------------------------------------

    def blast_form(values: dict | None = None) -> dict:
        form = {"query": "", "program": "blastp", "genome": "all", "task": blasting.TASKS[0],
                "evalue": blasting.DEFAULT_EVALUE, "max_hits": str(blasting.DEFAULT_HITS)}
        for name, value in (values or {}).items():
            if name in form:
                text = (value[0] if isinstance(value, list) and value else
                        value if isinstance(value, str) else form[name])
                form[name] = text[:3 * blasting.MAX_QUERY]
        return form

    def blast_view(form: dict, *, result=None, error: str | None = None, status: int = 200):
        ready = blast_on()
        genomes = [portal.genome(aid) for aid in sorted(blast.databases)] if ready else []
        hits = []
        if result is not None:
            for hit in result.hits:
                hits.append({"hit": hit, "genome": portal.genome(hit.assembly_id)
                             if hit.assembly_id in blast.databases else None,
                             "url": hit_url(hit)})
        ncbi = None
        if result is not None:
            ncbi = blasting.ncbi_url(result.request.program, result.request.query)
        page = render_template(
            "blast.html", ready=ready, form=form, result=result, hits=hits, error=error,
            genomes=genomes, programs=blast.programs if ready else [],
            describe=PROGRAM_NOTES, tasks=blasting.TASKS, evalues=blasting.EVALUES,
            hit_choices=blasting.HIT_CHOICES, max_blast_query=blasting.MAX_QUERY,
            jobs=blast.jobs if blast else 0, timeout=blast.timeout if blast else 0,
            ncbi=ncbi, installed=bool(blast and blast.programs))
        response = make_response(page, status)
        if status == 503:
            response.headers["Retry-After"] = "30"
        return response

    def hit_url(hit: blasting.Hit) -> str:
        """A protein hit opens its CDS; a genome hit, the region of its best
        HSP and of the others on its strand within 100 kb, as a gene's exons."""
        if hit.kind == "proteins":
            return url_for("feature_page", assembly_id=hit.assembly_id, row=int(hit.subject))
        low, high = blasting.span_of(hit, within=100_000)
        return url_for("region_page", assembly_id=hit.assembly_id,
                       r=f"{hit.subject}:{max(low - 500, 1)}-{min(high + 500, hit.length)}")

    def run_blast(values: dict):
        """A search, or the reason it was not run: (result, error, status)."""
        if not blast_on():
            return None, "BLAST is not set up on this portal.", 503
        try:
            return blast.search(blasting.make_request(values, blast.searchable)), None, 200
        except blasting.QueryError as exc:
            return None, str(exc), 400
        except blasting.BlastBusy:
            return None, (f"The portal is already running {blast.jobs} BLAST "
                          f"search{'' if blast.jobs == 1 else 'es'}, as many as it allows. "
                          "Try again in a minute."), 503
        except blasting.BlastFailed as exc:
            return None, str(exc), 503

    @app.get("/blast")
    def blast_page():
        source = request.args.get("from", "")
        values: dict = {}
        if source:
            match = re.fullmatch(r"(\d{1,10}):(\d{1,10}):(protein|cds)", source)
            if not match:
                abort(400, description="'from' is assembly:row:protein or assembly:row:cds")
            genome = genome_or_404(int(match.group(1)))
            family = family_or_404(genome, int(match.group(2)))
            try:
                sequence = portal.sequences_of(family, family.selected).get(match.group(3))
            except (FileNotFoundError, ValueError, KeyError):
                sequence = None
            if sequence is None:
                abort(404, description=f"that feature has no {match.group(3)} sequence")
            sequence = sequence.rstrip("*")
            name = family.selected.source_id or f"row{family.selected.row_id}"
            values = {"query": fasta_text(re.sub(r"\s+", "_", name)[:60], sequence)
                      if len(sequence) <= blasting.MAX_QUERY else "",
                      "program": "blastp" if match.group(3) == "protein" else "blastn"}
        return blast_view(blast_form(values))

    @app.post("/blast")
    def blast_run():
        values = request.form.to_dict(flat=False)
        result, error, status = run_blast(values)
        return blast_view(blast_form(values), result=result, error=error, status=status)

    @app.post("/api/v1/blast")
    def api_blast():
        body = request.get_json(silent=True)
        if body is None:
            body = request.form.to_dict(flat=False)
        if not isinstance(body, dict):
            abort(400, description="send a JSON object: query, program, genome, evalue, "
                                   "max_hits, task")
        result, error, status = run_blast(body)
        if result is None:
            response = jsonify(error=error, status=status)
            response.status_code = status
            if status == 503:
                response.headers["Retry-After"] = "30"
            return response
        return jsonify(blast_json(result, hit_url, portal))

    # -- errors --------------------------------------------------------------

    @app.errorhandler(HTTPException)
    def http_error(exc: HTTPException):
        if request.path.startswith("/api/") or request.path.endswith("/locate"):
            return jsonify(error=exc.description, status=exc.code), exc.code
        return render_template("error.html", code=exc.code, name=exc.name,
                               message=exc.description), exc.code

    @app.errorhandler(Exception)
    def server_error(exc: Exception):
        log.error("error serving %s", request.path, exc_info=exc)
        if request.path.startswith("/api/"):
            return jsonify(error="internal error", status=500), 500
        return render_template("error.html", code=500, name="Internal error",
                               message="Something went wrong; it has been logged."), 500

    return app


PROGRAM_NOTES = {
    "blastn": "nucleotide query against the genomes",
    "tblastn": "protein query against the genomes, translated",
    "blastp": "protein query against the proteins",
    "blastx": "nucleotide query, translated, against the proteins",
}


def blast_json(result: blasting.SearchResult, hit_url, portal: PortalData) -> dict:
    request_ = result.request
    return {
        "program": request_.program, "task": request_.task, "evalue": request_.evalue,
        "max_hits": request_.max_hits, "genomes": list(request_.assembly_ids),
        "query_length": len(request_.query), "seconds": round(result.seconds, 3),
        "hits": [{
            "genome": hit.assembly_id, "organism": _label(portal, hit.assembly_id),
            "database": hit.kind, "subject": hit.subject, "name": hit.name,
            "product": hit.product, "length": hit.length, "url": hit_url(hit),
            "hsps": [{"identity": hsp.pident, "length": hsp.length,
                      "mismatches": hsp.mismatches, "gap_opens": hsp.gap_opens,
                      "query_start": hsp.qstart, "query_end": hsp.qend,
                      "subject_start": hsp.sstart, "subject_end": hsp.send,
                      "strand": hsp.strand, "evalue": hsp.evalue, "bitscore": hsp.bitscore,
                      "query": hsp.qseq, "subject_sequence": hsp.sseq} for hsp in hit.hsps],
        } for hit in result.hits],
    }


def _label(portal: PortalData, assembly_id: int) -> str | None:
    try:
        return portal.genome(assembly_id).label
    except LookupError:
        return None


def _count(portal: PortalData) -> None:
    try:
        portal.count_features()
    except Exception:  # noqa: BLE001 - counting is a convenience; the pages work without it
        log.exception("counting features failed")
    try:
        portal.summarize_all()
    except Exception:  # noqa: BLE001 - likewise the summaries
        log.exception("summarizing the genomes failed")


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name)[:120] or "feature"


def _download(text: str, filename: str) -> Response:
    response = Response(text, mimetype="text/plain")
    response.headers["Content-Disposition"] = f'attachment; filename="{filename}"'
    return response

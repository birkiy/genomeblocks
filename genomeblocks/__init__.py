"""genomeblocks: a relational model for regulatory genomic data

Almost every regulatory genomics dataset is a projection onto the genome.
Peaks, signals, motifs, and variants land on the linear sequence in 1D. Loops
and contact maps land on pairs of positions in 3D. Gene records and expression
have no position of their own and reach the genome through a start site. A real
question crosses several of these projections, and underneath the formats it
always has the same shape. It selects some elements, follows how they relate to
elements of another dataset, and counts what it finds. Yet each dataset arrives
in its own format with its own tool, package, and table. As a result, this
shared genomic shape is buried in hand-written joins on names and coordinate
strings, rewritten for every analysis.

Genomeblocks makes that shape the interface. It first abstracts the data into
one row-based model. Each distinct interval is a row in a table along the
linear genome, and its row number is its key. A 1D dataset is a set of rows or
a matrix on those rows. A 3D dataset is a set of row pairs. Anything without a
position is a record that points to a row. Every object in the library follows
this rule, so a join is array indexing, and a new analysis is a few array
operations instead of a pipeline of files. It then abstracts the analysis.
Datasets become blocks. Blocks meet by overlap, by a shared key, or through
loops, and any other relation is declared once. Any question is then an
expression over blocks, written with three operators that keep the rows that
meet another block, drop them, or join the two, with filters and aggregates
beside them. The operators see only rows and relations, so the same expression
works whatever assay sits behind a block.

    import genomeblocks as gb

    cre   = gb.Loci.make("atac.narrowPeak")                # intervals
    genes = gb.Genes.make("genes.gtf")                     # gene records that point to intervals
    sites = gb.Loci.make("gwas.vcf", keep=["id", "P"])     # one-base rows
    loops = gb.Pairs.make("loops.bedpe")                   # pairs of rows

    cell = gb.Cell("LNCaP", genome="hg38")
    cell.add("cre", cre)
    cell.add("genes", genes)                               # gene records, and one promoter each
    cell.add("snps", sites, key="id")
    cell.add("loops", loops)
    cell.add("h3k27ac", "h3k27ac.bw")
    cell.measure("cre", "h3k27ac", stat="mean")

    cell.snps & (cell.cre & cell.genes["KLK3"] @ cell.loops)      # SNPs in a region that loops to KLK3
    (cell.genes @ cell.loops @ cell.cre).count()                  # regions per gene

The objects are :class:`Loci` (intervals, each once, the row number is the key),
:class:`Pairs` (pairs of rows of one ``Loci``), :class:`Genes` (records that
point to rows), :class:`Cell` (named blocks and the relations between their
rows) and :class:`Chain` (a path over them), on a shared :class:`Genome`.

Names are imported on first use, so ``import genomeblocks`` stays light.
"""
from importlib import import_module
from typing import Dict

__version__ = "3.0.0"

_EXPORTS: Dict[str, tuple] = {
    # tables
    "Genome": (".genome", "Genome"),
    "Locus": (".locus", "Locus"),
    "Loci": (".loci", "Loci"),
    "Genes": (".genes", "Genes"),
    "Pairs": (".bedpe", "Pairs"),
    "Cell": (".cell", "Cell"),
    "Chain": (".cell", "Chain"),
    # readers
    "read_fasta": (".backends.fasta", "read_fasta"),
}

__all__ = sorted(_EXPORTS)


def __getattr__(name: str):
    if name in _EXPORTS:
        module, attr = _EXPORTS[name]
        value = getattr(import_module(module, __name__), attr)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(list(globals()) + __all__)

"""genomeblocks: a relational model for regulatory genomic data

genomeblocks puts the datasets of regulatory genomics into one algebra. Each
dataset is one object that carries its assembly and every column it came with.
A Loci is a set of positions, a Pairs maps two sets of positions onto each
other, and a Genes is a gene model. Operators keep the rows of one object that
meet another, drop them, or join the two, directly or through pairs. Signal
tracks and contact maps are measured onto rows, and a join reduces to one value
per row, so every column can filter an answer or be summed over it.

    import genomeblocks as gb

    cre   = gb.Loci.read("atac.narrowPeak")                # positions, with any columns
    genes = gb.Genes.read("genes.gtf")                     # a gene model
    snps  = gb.Loci.read("gwas.vcf", keep=["id", "P"])     # positions again, one base each
    loops = gb.Pairs.read("loops.bedpe")                   # two positions per loop

    cre["ac"] = cre.measure(gb.Signal.read("h3k27ac.bw"))  # one value per row
    snps & (cre & genes["KLK3"] @ loops)                   # SNPs in a region that loops to KLK3
    (genes @ loops @ cre).count()                          # regions per gene, one value per gene
    (genes @ loops @ cre) @ cre["ac"]                      # summed activity of the looped regions

Several datasets of one kind sit in a plain dict, ``{"lncap": cre, "pc3": ...}``.

The objects are :class:`Loci` (positions, each once), :class:`Pairs` (two
positions per row), :class:`Genes` (a gene model), :class:`Block` (records that
stand at positions, :class:`Variants` for the alleles of a VCF) and
:class:`Table` (records without positions), on an :class:`Assembly`. A join of
them is a :class:`Chain`. :class:`Signal` and :class:`Contacts` are handles on
a bigWig and on a contact matrix or read pairs, read when measured.

Names are imported on first use, so ``import genomeblocks`` stays light.
"""
from importlib import import_module
from typing import Dict

__version__ = "3.0.0"

_EXPORTS: Dict[str, tuple] = {
    # tables
    "Assembly": (".assembly", "Assembly"),
    "Locus": (".locus", "Locus"),
    "Loci": (".loci", "Loci"),
    "Genes": (".genes", "Genes"),
    "Pairs": (".bedpe", "Pairs"),
    "Block": (".records", "Block"),
    "Variants": (".records", "Variants"),
    "Table": (".records", "Table"),
    "Chain": (".chain", "Chain"),
    "Signal": (".handles", "Signal"),
    "Contacts": (".handles", "Contacts"),
    # readers
    "read_fasta": (".backends.fasta", "read_fasta"),
}

_MODULES = ("enrich", "features", "motifs", "norm")        # optional modules, imported on first use: gb.norm.tmm(...)

__all__ = sorted(_EXPORTS)


def __getattr__(name: str):
    if name in _EXPORTS:
        module, attr = _EXPORTS[name]
        value = getattr(import_module(module, __name__), attr)
        globals()[name] = value
        return value
    if name in _MODULES:
        return import_module(f".{name}", __name__)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(list(globals()) + __all__)

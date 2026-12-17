"""genomeblocks: a relational model for regulatory genomic data

genomeblocks puts the datasets of regulatory genomics into one algebra. A
genomic block is any dataset that sits on the genome, together with whatever
else it holds. A Loci is a set of positions, a Pairs maps two sets of positions
onto each other, and a Genes is a gene model. A table without positions is a
block too, and it reaches the genome through a key. Blocks that are put in one
Genome work together. Three operators keep the rows that meet another block, drop
them, or join the two, and every column a block carries can filter the answer
or be summed over it.

    import genomeblocks as gb

    cre   = gb.Loci.read("atac.narrowPeak")                # positions, with any columns
    genes = gb.Genes.read("genes.gtf")                     # a gene model
    sites = gb.Loci.read("gwas.vcf", keep=["id", "P"])     # positions again, one base each
    loops = gb.Pairs.read("loops.bedpe")                   # two positions per loop

    genome = gb.Genome("LNCaP", assembly="hg38")
    genome.add("cre", cre)
    genome.add("genes", genes)                             # gene records, and one promoter each
    genome.add("snps", sites, key="id")
    genome.add("loops", loops)
    genome.add("h3k27ac", "h3k27ac.bw")
    genome.measure(genome.cre, genome.h3k27ac, stat="mean", name="lncap_ac")  # kept: genome.lncap_ac

    genome.snps & (genome.cre & genome.genes["KLK3"] @ genome.loops)  # SNPs in a region that loops to KLK3
    (genome.genes @ genome.loops @ genome.cre).count()                # regions per gene

The objects are :class:`Loci` (positions on the genome, each once), :class:`Pairs`
(two positions per row, a mapping between two sets of loci), :class:`Genes` (a
gene model), :class:`Genome` (named blocks and how they meet) and :class:`Chain`
(a question over them), on a shared :class:`Assembly`. Every block keeps the
columns it came with.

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
    "Genome": (".genome", "Genome"),
    "Block": (".genome", "Block"),
    "Variants": (".genome", "Variants"),
    "Table": (".genome", "Table"),
    "Chain": (".genome", "Chain"),
    "Signal": (".genome", "Signal"),
    "Contacts": (".genome", "Contacts"),
    # readers
    "read_fasta": (".backends.fasta", "read_fasta"),
}

_MODULES = ("enrich", "motifs", "norm")                    # optional modules, imported on first use: gb.norm.tmm(...)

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

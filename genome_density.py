import gzip
import numpy as np
import pandas as pd


def read_fasta(path):
    """Read a gzipped single-sequence FASTA file and return the sequence as one string."""
    with gzip.open(path, "rt") as f:
        lines = f.read().split("\n")
    return "". join(lines[1:])


def window_features(seq, window_size=1_000_000):
    """Compute N fraction, repeat fraction, GC and CpG features per window."""
    rows = []
    for start in range(0, len(seq), window_size):
        w = seq[start : start + window_size]
        n_count = w.count("N") + w.count("n")
        n_frac = n_count/len(w)
        repeat_frac = (w.count("a") + w.count("c") + w.count("t") + w.count("g"))/len(w)
        gc_count = w.count("G") + w.count("C") + w.count("g") + w.count("c")
        real = len(w) - n_count
        if real == 0:
            gc = np.nan
        else:
            gc = gc_count / real

        u = w.upper()
        cg = u.count("CG")
        c_count= u.count("C")
        g_count = u.count("G")
        if real == 0 or c_count == 0 or g_count == 0:
            cpg_density = np.nan
            cpg_oe= np.nan
        else:
            cpg_density = cg / real
            cpg_oe = (cg * real )/(c_count * g_count)
        
        rows.append({"start": start, "n_frac": n_frac,
                        "repeat_frac": repeat_frac, "gc": gc, "cpg_density":cpg_density, "cpg_oe":cpg_oe})
    return pd.DataFrame(rows)


def process_chromosome(c, genes_df, window_size=1_000_000):
    """Build the per-window feature + gene-count table for one chromosome."""
    seq = read_fasta(f"chr{c}.fa.gz")
    features = window_features(seq, window_size)
    chrc_genes = genes_df[(genes_df['Chromosome/scaffold name'] == c) & (genes_df['Gene type'] == "protein_coding")]
    chrc_genes = chrc_genes.copy()
    chrc_genes["start"] = (chrc_genes["Gene start (bp)"] // window_size) * window_size
    counts = chrc_genes.groupby("start")["Gene stable ID"].nunique().rename("gene_count")
    data = features.merge(counts, on="start", how= "left")
    data["gene_count"] = data["gene_count"].fillna(0)
    data["chromosome"] = c
    return data
    
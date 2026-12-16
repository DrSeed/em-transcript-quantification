"""Expectation-maximisation for transcript quantification: what kallisto,
salmon and RSEM actually do with a read that fits three isoforms.

A read that maps to several transcripts is not noise to be discarded. It still
carries information, because the transcripts it fits have different abundances
and the unambiguous reads say roughly what those are. EM turns that circular
statement into an algorithm.
"""
import numpy as np


def simulate_transcriptome(rng, n_genes=60, max_isoforms=4,
                           mean_length=1800, total_reads=400_000):
    """Simulate isoforms with known abundance and a per-gene ambiguity rate.

    Returns (truth, classes) where
      truth   is a dict of arrays: transcript id, gene, length, true TPM
      classes is {frozenset(compatible transcript ids): read count}
    """
    tx_gene, tx_len = [], []
    for g in range(n_genes):
        n_iso = int(rng.integers(1, max_isoforms + 1))
        for _ in range(n_iso):
            tx_gene.append(g)
            tx_len.append(int(rng.lognormal(np.log(mean_length), 0.45)))
    tx_gene = np.array(tx_gene)
    tx_len = np.array(tx_len)
    n_tx = len(tx_gene)

    # True abundance in TPM: heavy-tailed, as real expression is.
    tpm = rng.lognormal(0.0, 1.6, size=n_tx)
    tpm = tpm / tpm.sum() * 1e6

    # How often a read from this gene cannot be assigned to one isoform.
    # Single-isoform genes are never ambiguous.
    ambiguity = rng.uniform(0.0, 0.9, size=n_genes)
    iso_of = {g: np.flatnonzero(tx_gene == g) for g in range(n_genes)}
    ambiguity[[g for g in range(n_genes) if len(iso_of[g]) == 1]] = 0.0

    # Reads are drawn in proportion to abundance x effective length.
    eff_len = np.maximum(tx_len - 200, 1)
    weight = tpm * eff_len
    weight = weight / weight.sum()
    reads_per_tx = rng.multinomial(total_reads, weight)

    classes = {}
    for t in range(n_tx):
        n = int(reads_per_tx[t])
        if n == 0:
            continue
        q = ambiguity[tx_gene[t]]
        n_amb = int(rng.binomial(n, q))
        singleton = frozenset([t])
        classes[singleton] = classes.get(singleton, 0) + (n - n_amb)
        if n_amb:
            shared = frozenset(iso_of[tx_gene[t]].tolist())
            classes[shared] = classes.get(shared, 0) + n_amb
    classes = {c: n for c, n in classes.items() if n > 0}

    truth = dict(transcript=np.arange(n_tx), gene=tx_gene, length=tx_len,
                 eff_length=eff_len, true_tpm=tpm,
                 ambiguity=ambiguity[tx_gene],
                 n_isoforms=np.array([len(iso_of[g]) for g in tx_gene]))
    return truth, classes


def _to_tpm(counts, eff_len):
    rate = counts / eff_len
    total = rate.sum()
    return rate / total * 1e6 if total > 0 else rate


def unique_only(classes, n_tx, eff_len):
    """Throw away every multimapping read. Simple, and biased against exactly
    the transcripts that are hardest to tell apart."""
    counts = np.zeros(n_tx)
    for c, n in sorted(classes.items(), key=lambda kv: sorted(kv[0])):
        if len(c) == 1:
            counts[next(iter(c))] += n
    return _to_tpm(counts, eff_len)


def rescue_uniform(classes, n_tx, eff_len):
    """Split each multimapping read equally among its compatible transcripts.
    Uses every read, but assumes all isoforms are equally expressed."""
    counts = np.zeros(n_tx)
    for c, n in sorted(classes.items(), key=lambda kv: sorted(kv[0])):
        share = n / len(c)
        for t in sorted(c):
            counts[t] += share
    return _to_tpm(counts, eff_len)


def em_quantify(classes, n_tx, eff_len, max_iter=500, tol=1e-8):
    """The EM of RSEM/kallisto/salmon, over equivalence classes.

    E step: split each class's reads between its transcripts in proportion to
            the current abundance estimates.
    M step: re-estimate abundance from those split counts.
    Repeat. The fixed point maximises the likelihood of the observed classes.
    """
    items = sorted(classes.items(), key=lambda kv: sorted(kv[0]))
    class_idx = [np.array(sorted(c)) for c, _ in items]
    class_n = np.array([n for _, n in items], dtype=float)

    theta = np.full(n_tx, 1.0 / n_tx)        # abundance (reads per eff. base)
    history = []
    for it in range(max_iter):
        counts = np.zeros(n_tx)
        loglik = 0.0
        for idx, n in zip(class_idx, class_n):
            w = theta[idx] * eff_len[idx]
            s = w.sum()
            if s <= 0:
                continue
            counts[idx] += n * w / s
            loglik += n * np.log(s)
        new_theta = counts / eff_len
        tot = new_theta.sum()
        new_theta = new_theta / tot if tot > 0 else new_theta
        delta = float(np.abs(new_theta - theta).max())
        history.append(dict(iteration=it, loglik=loglik, max_change=delta))
        theta = new_theta
        if delta < tol:
            break
    return theta / theta.sum() * 1e6, history

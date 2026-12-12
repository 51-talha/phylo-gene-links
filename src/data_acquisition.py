"""
data_acquisition.py
====================
Builds the two real inputs the rest of the pipeline needs, entirely from
NCBI resources (chosen deliberately for transparency/authority -- every
step is traceable to a public accession number or a documented NCBI
tool, so a reviewer or interviewer can independently verify any part of
it):

  1. A species tree            -> from NCBI Taxonomy (via ete3.NCBITaxa)
  2. A gene presence/absence
     matrix for a chosen gene
     set across those species  -> from NCBI Datasets (RefSeq proteomes)
                                   + local reciprocal BLASTP

NOTE: this script needs internet access to NCBI and the command-line tools
listed below. It was run locally to build the presence/absence matrices in
data/ (the downloaded proteomes in data/proteomes/ are not stored in the
repository). Prerequisites:

    pip install biopython ete3
    # NCBI Datasets CLI (for bulk RefSeq protein downloads):
    #   https://www.ncbi.nlm.nih.gov/datasets/docs/v2/download-and-install/
    # BLAST+ command line tools (for reciprocal best hit orthology):
    #   https://www.ncbi.nlm.nih.gov/books/NBK569861/  (conda install -c bioconda blast)

Usage
-----
    python data_acquisition.py --step tree
    python data_acquisition.py --step proteomes
    python data_acquisition.py --step orthologs --gene-set ribosomal_large_subunit
    python data_acquisition.py --step orthologs --gene-set rnai_pathway --reference-species Schizosaccharomyces_pombe
"""
import zipfile
import argparse
import os
import subprocess
import sys
import json
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
DATA_DIR.mkdir(exist_ok=True)

# ---------------------------------------------------------------------
# Species list: same 15 eukaryotes as Barker & Pagel (2005), identified
# by NCBI Taxonomy ID (stable, citable identifiers -- see
# https://www.ncbi.nlm.nih.gov/taxonomy). Swap in your own species list
# here if you want to extend beyond the paper's original 15.
# ---------------------------------------------------------------------
SPECIES_TAXIDS = {
    "Caenorhabditis_elegans": 6239,
    "Drosophila_melanogaster": 7227,
    "Cryptococcus_neoformans": 5207,
    "Aspergillus_nidulans": 162425,
    "Magnaporthe_grisea": 148305,      # now Pyricularia oryzae
    "Neurospora_crassa": 5141,
    "Fusarium_graminearum": 5518,
    "Schizosaccharomyces_pombe": 4896,
    "Candida_albicans": 5476,
    "Saccharomyces_kluyveri": 4934,     # now Lachancea kluyveri
    "Saccharomyces_castellii": 27288,   # now Naumovozyma castellii
    "Saccharomyces_bayanus": 4931,
    "Saccharomyces_mikatae": 114525,
    "Saccharomyces_paradoxus": 27291,
    "Saccharomyces_cerevisiae": 4932,
}

# Example gene sets to test presence/absence for (SGD/UniProt gene
# symbols in S. cerevisiae, used as the BLAST query/reference set).
# Ribosomal large subunit proteins mirror the paper's own L9A/L42B/L30
# example, and are a clean, well-annotated test case.
GENE_SETS = {
    "ribosomal_large_subunit": ["RPL9A", "RPL42B", "RPL30", "RPL43A", "RPL43B"],
    "rnai_pathway": ["DCR1", "AGO1", "RDP1", "CLR4"],
}


def step_tree(outfile=None):
    """
    Build a species tree from NCBI Taxonomy using ete3's NCBITaxa
    (this downloads and caches the NCBI taxonomy dump on first use).
    NOTE: this is a TAXONOMIC tree (based on NCBI's classification),
    not a molecular ML phylogeny estimated from sequence data like the
    paper's own tree. That is a legitimate, clearly-flagged
    simplification -- see README "Limitations". For a closer match to
    the paper's approach, align a marker gene (e.g. 18S rRNA, EF-1a)
    across species and infer an ML tree (e.g. with IQ-TREE or RAxML)
    instead of using this function.
    """
    from ete3 import NCBITaxa

    ncbi = NCBITaxa()
    # ncbi.update_taxonomy_database()  # uncomment on first run to fetch latest NCBI taxdump

    taxids = list(SPECIES_TAXIDS.values())
    tree = ncbi.get_topology(taxids, intermediate_nodes=False)

    # relabel leaves with our readable species names instead of taxids
    taxid_to_name = {v: k for k, v in SPECIES_TAXIDS.items()}
    for leaf in tree.get_leaves():
        leaf.name = taxid_to_name.get(int(leaf.name), leaf.name)

    outfile = outfile or (DATA_DIR / "species_tree_ncbi_taxonomy.nwk")
    tree.write(outfile=str(outfile), format=1)
    print(f"Wrote NCBI-taxonomy-based species tree to {outfile}")
    return str(outfile)


def step_proteomes():
    """
    Download RefSeq protein FASTA files for each species using the
    NCBI Datasets command-line tool. Requires `datasets` to be
    installed and on PATH.
    """
    proteome_dir = DATA_DIR / "proteomes"
    proteome_dir.mkdir(exist_ok=True)

    for species, taxid in SPECIES_TAXIDS.items():
        out_zip = proteome_dir / f"{species}.zip"
        cmd = [
            "datasets", "download", "genome", "taxon", str(taxid),
            "--reference", "--include", "protein",
            "--filename", str(out_zip),
        ]
        print(f"PROCESSING: {species} | taxid={taxid}")
        print("Running:", " ".join(cmd))
        try:
            subprocess.run(cmd, check=True)
            with zipfile.ZipFile(out_zip, "r") as zip_ref:
                zip_ref.extractall(proteome_dir / species)
        except FileNotFoundError:
            print("ERROR: `datasets` CLI not found. Install from "
                  "https://www.ncbi.nlm.nih.gov/datasets/docs/v2/download-and-install/")
            sys.exit(1)
        except subprocess.CalledProcessError as e:
            print(f"WARNING: could not fetch reference proteome for {species} "
                  f"(taxid {taxid}): {e}. Some species may lack a RefSeq "
                  f"reference assembly -- try --annotated instead of --reference, "
                  f"or substitute a close relative.")


MIN_PROTEOME_SEQUENCES = 2000   # smaller files are treated as incomplete (missing data)
GROUP_MIN_IDENTITY = 95.0       # yeast proteins this similar to the query form one group


def count_sequences(fasta_path):
    """Number of sequences (lines starting with '>') in a FASTA file."""
    n = 0
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                n += 1
    return n


def run_blastp(query_path, subject_path, max_hits=10):
    """
    Run blastp as an argument list (never shell=True). Returns a list of
    (sseqid, pident, evalue, bitscore), best bit score first, or [] if no hit.
    """
    result = subprocess.run(
        ["blastp", "-query", str(query_path), "-subject", str(subject_path),
         "-outfmt", "6 sseqid pident evalue bitscore",
         "-max_target_seqs", str(max_hits), "-evalue", "1e-5"],
        capture_output=True, text=True,
    )
    if result.returncode != 0:
        print(f"  [BLAST ERROR] {Path(subject_path).parent.name}: {result.stderr.strip()}")
        return []
    hits = []
    for line in result.stdout.strip().split("\n"):
        if not line:
            continue
        sseqid, pident, evalue, bitscore = line.split("\t")
        hits.append((sseqid, float(pident), float(evalue), float(bitscore)))
    hits.sort(key=lambda h: -h[3])
    return hits


def extract_sequence(fasta_path, seq_id):
    """Return the FASTA record whose ID (first word of the header) is exactly seq_id."""
    capture = False
    lines = []
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                if capture:
                    break
                capture = line[1:].split()[0] == seq_id
            if capture:
                lines.append(line)
    return "".join(lines)


def ortholog_group(query_fasta, reference_fasta):
    """
    The set of reference-species proteins that count as 'this gene':
    every protein at least GROUP_MIN_IDENTITY % identical to the query.
    Recent duplicates (e.g. RPL43A/RPL43B) end up in the same group.
    """
    hits = run_blastp(query_fasta, reference_fasta)
    return {h[0] for h in hits if h[1] >= GROUP_MIN_IDENTITY}


def step_orthologs(gene_set_name, reference_species="Saccharomyces_cerevisiae"):
    """
    Presence/absence by reciprocal best hit (RBH):

      1. Forward: BLAST the reference gene against each target proteome;
         the best hit (by bit score) is the candidate ortholog.
      2. Reverse: BLAST that candidate against the reference proteome.
         It counts as PRESENT only if its best reverse hit is inside the
         gene's ortholog group (the query itself or its near-identical copies).
      3. No forward hit at E < 1e-5 -> ABSENT.
      4. A target proteome that is missing or has fewer than
         MIN_PROTEOME_SEQUENCES sequences is incomplete -> missing data.
    """
    import csv

    genes = GENE_SETS[gene_set_name]
    proteome_dir = DATA_DIR / "proteomes"
    reference_fasta = proteome_dir / reference_species / "protein.faa"

    if not reference_fasta.exists():
        print(f"ERROR: expected reference proteome at {reference_fasta}. "
              f"Run --step proteomes first.")
        sys.exit(1)

    # which target proteomes are usable?
    usable = {}
    for species in SPECIES_TAXIDS:
        if species == reference_species:
            continue
        fasta = proteome_dir / species / "protein.faa"
        if not fasta.exists():
            print(f"{species}: no proteome file -> missing data")
            usable[species] = None
            continue
        n = count_sequences(fasta)
        if n < MIN_PROTEOME_SEQUENCES:
            print(f"{species}: only {n} sequences, incomplete -> missing data")
            usable[species] = None
        else:
            usable[species] = fasta

    results = {sp: {} for sp in usable}
    hit_seq_fasta = DATA_DIR / "tmp_hit.faa"

    for gene in genes:
        query_fasta = DATA_DIR / f"query_{gene}.faa"
        if not query_fasta.exists() or query_fasta.stat().st_size == 0:
            print(f"ERROR: missing reference sequence for {gene}: {query_fasta}.")
            sys.exit(1)

        group = ortholog_group(query_fasta, reference_fasta)
        if not group:
            print(f"ERROR: {gene} has no hit in the reference proteome.")
            sys.exit(1)

        print(f"\n--- {gene} --- ortholog group in {reference_species}: {sorted(group)}")

        for species, target_fasta in usable.items():
            if target_fasta is None:
                results[species][gene] = None
                continue

            fwd_hits = run_blastp(query_fasta, target_fasta)
            if not fwd_hits:
                results[species][gene] = 0
                print(f"  {species}: no forward hit -> absent")
                continue

            best_id, fwd_pident, _, _ = fwd_hits[0]
            hit_seq_fasta.write_text(extract_sequence(target_fasta, best_id))
            if hit_seq_fasta.stat().st_size == 0:
                print(f"  {species}: could not extract {best_id} -> missing data")
                results[species][gene] = None
                continue

            rev_hits = run_blastp(hit_seq_fasta, reference_fasta)
            if not rev_hits:
                results[species][gene] = 0
                print(f"  {species}: forward hit {best_id}, no reverse hit -> absent")
                continue

            rev_id, rev_pident, _, _ = rev_hits[0]
            is_ortholog = rev_id in group
            results[species][gene] = 1 if is_ortholog else 0
            print(f"  {species}: fwd {best_id} ({fwd_pident:.1f}% id) -> "
                  f"reverse {rev_id} ({rev_pident:.1f}% id) -> "
                  f"{'PRESENT' if is_ortholog else 'absent (maps to a different yeast gene)'}")

    outfile = DATA_DIR / f"presence_absence_{gene_set_name}.csv"
    with open(outfile, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["species"] + genes)
        writer.writerow([reference_species] + [1] * len(genes))
        for sp, gene_calls in results.items():
            writer.writerow([sp] + [gene_calls.get(g, "") for g in genes])

    print(f"\nWrote presence/absence matrix to {outfile}")
    return str(outfile)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["tree", "proteomes", "orthologs"],
                        required=True)
    parser.add_argument("--gene-set", default="ribosomal_large_subunit",
                        choices=list(GENE_SETS.keys()))
    parser.add_argument("--reference-species", default="Saccharomyces_cerevisiae",
                        choices=list(SPECIES_TAXIDS.keys()))
    args = parser.parse_args()

    if args.step == "tree":
        step_tree()
    elif args.step == "proteomes":
        step_proteomes()
    elif args.step == "orthologs":
        step_orthologs(args.gene_set, reference_species=args.reference_species)

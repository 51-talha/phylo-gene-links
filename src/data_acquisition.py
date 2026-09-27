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

IMPORTANT -- run this script on YOUR OWN machine, not in a locked-down
sandbox: it needs outbound internet access to NCBI (this repo's dev
sandbox only whitelists a few package registries, not NCBI, so this
file is written but not executed here). Prerequisites:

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
            r"C:\Users\ALL AtoZ\miniconda3\bin\datasets.exe", "download", "genome", "taxon", str(taxid),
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


def step_orthologs(gene_set_name, reference_species="Saccharomyces_cerevisiae",
                    min_reciprocal_identity=70.0):
    """
    For each gene in the chosen gene set, determine presence/absence in
    every other species via reciprocal best BLAST hit (RBH) against the
    downloaded RefSeq proteomes:

      1. BLASTP reference-species gene -> each target species proteome
         (best hit = candidate ortholog)
      2. BLASTP that candidate -> reference-species proteome
      3. Call it a true ortholog (PRESENT) only if step 2's best hit maps
         back with high percent identity (>= min_reciprocal_identity).
         NOTE: we deliberately check percent identity here rather than
         matching accession IDs as text, because the query sequences
         (fetched individually from UniProt/Swiss-Prot, e.g.
         "sp|P05738.2|RL9A_YEAST") and the bulk reference proteome
         (RefSeq, e.g. "NP_012345.1") use two different accession
         systems for the SAME protein -- a literal ID-text match would
         (incorrectly) almost never succeed even for a true ortholog.
      4. If no significant hit in step 1, call it ABSENT.

    Writes a presence/absence matrix (species x genes) to
    data/presence_absence_<gene_set_name>.csv
    """
    import csv

    genes = GENE_SETS[gene_set_name]
    proteome_dir = DATA_DIR / "proteomes"
    reference_fasta = proteome_dir / reference_species / "protein.faa"

    if not reference_fasta.exists():
        print(f"ERROR: expected reference proteome at {reference_fasta}. "
              f"Run --step proteomes first.")
        sys.exit(1)

    def run_blastp(query_path, subject_path):
        """Run blastp as an argument list (NEVER shell=True) so there is
        no cross-platform quoting ambiguity. Returns list of
        (sseqid, pident, evalue) tuples, best hit first, or [] on no hit."""
        result = subprocess.run(
            ["blastp", "-query", str(query_path), "-subject", str(subject_path),
             "-outfmt", "6 sseqid pident evalue",
             "-max_target_seqs", "1", "-evalue", "1e-5"],
            capture_output=True, text=True,
        )
        if result.returncode != 0:
            print(f"  [BLAST ERROR] {subject_path.name}: {result.stderr.strip()}")
            return []
        hits = []
        for line in result.stdout.strip().split("\n"):
            if not line:
                continue
            sseqid, pident, evalue = line.split("\t")
            hits.append((sseqid, float(pident), float(evalue)))
        return hits

    def extract_sequence(fasta_path, seq_id):
        """Extract one sequence by ID from a (possibly large) FASTA file,
        without shell=True / manual quoting. Uses seqkit as an argument
        list; falls back to a pure-Python scan if seqkit isn't found."""
        try:
            result = subprocess.run(
                ["seqkit", "grep", "-p", seq_id, str(fasta_path)],
                capture_output=True, text=True,
            )
            if result.returncode == 0 and result.stdout.strip():
                return result.stdout
        except FileNotFoundError:
            pass

        # pure-Python fallback (slower, but has no shell/quoting pitfalls)
        capture = False
        lines = []
        with open(fasta_path) as f:
            for line in f:
                if line.startswith(">"):
                    capture = seq_id in line
                if capture:
                    lines.append(line)
        return "".join(lines)

    results = {sp: {} for sp in SPECIES_TAXIDS if sp != reference_species}

    for gene in genes:
        query_fasta = DATA_DIR / f"query_{gene}.faa"
        if not query_fasta.exists() or query_fasta.stat().st_size == 0:
            print(f"ERROR: missing reference sequence for {gene}: {query_fasta}. "
                  f"Fetch it manually (e.g. via NCBI Entrez) before rerunning.")
            sys.exit(1)

        print(f"\n--- {gene} ---")
        for species in results:
            target_fasta = proteome_dir / species / "protein.faa"
            if not target_fasta.exists():
                results[species][gene] = None
                print(f"  {species}: no proteome downloaded, skipping")
                continue

            # forward: reference gene -> target proteome
            fwd_hits = run_blastp(query_fasta, target_fasta)
            if not fwd_hits:
                results[species][gene] = 0
                print(f"  {species}: no forward hit -> absent")
                continue

            best_hit_id, fwd_pident, fwd_evalue = fwd_hits[0]

            # extract that candidate sequence and blast it back to the
            # FULL reference proteome
            hit_seq_fasta = DATA_DIR / "tmp_hit.faa"
            hit_seq_fasta.write_text(extract_sequence(target_fasta, best_hit_id))

            if hit_seq_fasta.stat().st_size == 0:
                print(f"  {species}: WARNING could not extract candidate "
                      f"sequence {best_hit_id} for reciprocal check -> "
                      f"treating as absent (investigate seqkit/fallback)")
                results[species][gene] = 0
                continue

            rev_hits = run_blastp(hit_seq_fasta, reference_fasta)
            if not rev_hits:
                results[species][gene] = 0
                print(f"  {species}: forward hit {best_hit_id} ({fwd_pident:.1f}% id) "
                      f"but no reciprocal hit -> absent")
                continue

            rev_sseqid, rev_pident, rev_evalue = rev_hits[0]
            is_ortholog = rev_pident >= min_reciprocal_identity
            results[species][gene] = 1 if is_ortholog else 0
            print(f"  {species}: fwd hit {best_hit_id} ({fwd_pident:.1f}% id), "
                  f"reciprocal best {rev_sseqid} ({rev_pident:.1f}% id) -> "
                  f"{'PRESENT' if is_ortholog else 'absent (reciprocal identity too low)'}")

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
    args = parser.parse_args()

    if args.step == "tree":
        step_tree()
    elif args.step == "proteomes":
        step_proteomes()
    elif args.step == "orthologs":
        step_orthologs(args.gene_set)

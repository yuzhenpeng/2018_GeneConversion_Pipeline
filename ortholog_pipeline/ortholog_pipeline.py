#!/usr/bin/env python3
"""Ortholog CDS/protein extraction pipeline for vertebrate comparative genomics.

Workflow overview
1. Use miniprot to align reference proteins to each target genome.
2. Extract candidate CDS/protein sequences from miniprot GFF.
3. Run reciprocal-best-hit (RBH) filtering with DIAMOND to reduce paralogs.
4. Apply sequence QC: start/stop codon, frame divisibility, internal stops.
5. Export per-species and per-gene FASTA + summary statistics.
"""

from __future__ import annotations

import argparse
import csv
import re
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Tuple


STOP_CODONS = {"TAA", "TAG", "TGA"}
START_CODONS = {"ATG"}


@dataclass
class Candidate:
    species: str
    gene_id: str
    transcript_id: str
    chrom: str
    strand: str
    score: float
    identity: float
    cds: str
    protein: str
    has_frameshift_hint: bool


CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def run(cmd: List[str], stdout: Path | None = None) -> None:
    print("[RUN]", " ".join(cmd))
    if stdout is None:
        subprocess.run(cmd, check=True)
    else:
        with stdout.open("w") as handle:
            subprocess.run(cmd, check=True, stdout=handle)


def read_fasta(path: Path) -> Dict[str, str]:
    seqs: Dict[str, List[str]] = {}
    sid = None
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                sid = line[1:].split()[0]
                seqs[sid] = []
            else:
                if sid is None:
                    raise ValueError(f"FASTA format error in {path}")
                seqs[sid].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(records: Iterable[Tuple[str, str]], path: Path, width: int = 60) -> None:
    with path.open("w") as f:
        for rid, seq in records:
            f.write(f">{rid}\n")
            for i in range(0, len(seq), width):
                f.write(seq[i:i+width] + "\n")


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTN", "TGCAN")
    return seq.translate(table)[::-1]


def translate_cds(cds: str) -> str:
    aas = []
    for i in range(0, len(cds) - 2, 3):
        codon = cds[i:i + 3]
        aas.append(CODON_TABLE.get(codon, "X"))
    return "".join(aas)


def parse_attr(text: str) -> Dict[str, str]:
    out = {}
    for part in text.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


def parse_miniprot_gff(gff_path: Path, genome_fa: Path, species: str) -> List[Candidate]:
    genome = read_fasta(genome_fa)
    tx_meta = {}
    cds_regions = defaultdict(list)

    with gff_path.open() as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                continue
            chrom, _, feature, start, end, score, strand, phase, attrs = cols
            start_i, end_i = int(start), int(end)
            attr = parse_attr(attrs)

            if feature in {"mRNA", "transcript"}:
                tx_id = attr.get("ID")
                target = attr.get("Target", "").split()[0]
                ident_raw = attr.get("Identity", "0")
                ident = float(ident_raw.replace('%', '')) if ident_raw else 0.0
                has_fsh = "Frameshift" in attr or "frameshift" in attrs.lower()
                if tx_id:
                    tx_meta[tx_id] = {
                        "chrom": chrom,
                        "strand": strand,
                        "score": float(score) if score != "." else 0.0,
                        "gene_id": target or tx_id,
                        "identity": ident,
                        "has_frameshift_hint": has_fsh,
                    }
            elif feature == "CDS":
                parent = attr.get("Parent")
                if parent:
                    cds_regions[parent].append((start_i, end_i, phase))

    candidates: List[Candidate] = []
    for tx_id, regions in cds_regions.items():
        if tx_id not in tx_meta:
            continue
        meta = tx_meta[tx_id]
        chrom = meta["chrom"]
        if chrom not in genome:
            continue
        strand = meta["strand"]
        seq = genome[chrom]

        if strand == "+":
            ordered = sorted(regions, key=lambda x: x[0])
        else:
            ordered = sorted(regions, key=lambda x: x[0], reverse=True)

        chunks = []
        for s, e, _ in ordered:
            frag = seq[s - 1:e]
            chunks.append(frag)
        cds = "".join(chunks).upper()
        if strand == "-":
            cds = revcomp(cds)
        if len(cds) < 3:
            continue
        protein = translate_cds(cds)

        candidates.append(
            Candidate(
                species=species,
                gene_id=meta["gene_id"],
                transcript_id=tx_id,
                chrom=chrom,
                strand=strand,
                score=meta["score"],
                identity=meta["identity"],
                cds=cds,
                protein=protein,
                has_frameshift_hint=bool(meta["has_frameshift_hint"]),
            )
        )
    return candidates


def qc_flags(cds: str, protein: str, has_frameshift_hint: bool) -> Dict[str, bool]:
    in_frame = len(cds) % 3 == 0
    start_ok = cds[:3] in START_CODONS if len(cds) >= 3 else False
    stop_ok = cds[-3:] in STOP_CODONS if len(cds) >= 3 else False
    internal_stop = "*" in protein[:-1] if protein else False
    translated_stop = protein.endswith("*")
    return {
        "in_frame": in_frame,
        "start_codon_ok": start_ok,
        "stop_codon_ok": stop_ok,
        "internal_stop": internal_stop,
        "translated_stop": translated_stop,
        "frameshift_hint": has_frameshift_hint,
        "qc_pass": in_frame and start_ok and stop_ok and translated_stop and not internal_stop and not has_frameshift_hint,
    }


def read_manifest(path: Path) -> List[Tuple[str, Path]]:
    rows = []
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            sp, fa = line.split("\t")
            rows.append((sp, Path(fa)))
    return rows


def sanitize(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name)


def parse_top_hits(path: Path) -> Dict[str, str]:
    best = {}
    with path.open() as f:
        for line in f:
            q, s, _bitscore = line.rstrip("\n").split("\t")
            if q not in best:
                best[q] = s
    return best


def main() -> None:
    ap = argparse.ArgumentParser(description="Ortholog CDS/protein extraction and QC pipeline")
    ap.add_argument("--reference-proteins", required=True, help="Merged reference proteins FASTA")
    ap.add_argument("--genome-manifest", required=True, help="TSV: species<TAB>genome_fasta")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--miniprot", default="miniprot")
    ap.add_argument("--diamond", default="diamond")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    ref_fa = Path(args.reference_proteins)
    ref_db = outdir / "reference.dmnd"
    run([args.diamond, "makedb", "--in", str(ref_fa), "-d", str(ref_db)])

    all_summary = []
    accepted: Dict[str, Dict[str, Candidate]] = defaultdict(dict)

    for species, genome_fa in read_manifest(Path(args.genome_manifest)):
        sp_tag = sanitize(species)
        sp_dir = outdir / sp_tag
        sp_dir.mkdir(exist_ok=True)

        gff_path = sp_dir / f"{sp_tag}.miniprot.gff3"
        run([
            args.miniprot, "-t", str(args.threads), "--gff", str(ref_fa), str(genome_fa)
        ], stdout=gff_path)

        cands = parse_miniprot_gff(gff_path, genome_fa, species)
        if not cands:
            continue

        # Keep highest-score candidate per reference gene as preliminary best hit.
        best_by_gene: Dict[str, Candidate] = {}
        for c in cands:
            if c.gene_id not in best_by_gene or c.score > best_by_gene[c.gene_id].score:
                best_by_gene[c.gene_id] = c

        cand_fa = sp_dir / f"{sp_tag}.candidates.pep.fa"
        write_fasta(((c.transcript_id, c.protein) for c in best_by_gene.values()), cand_fa)

        sp_db = sp_dir / f"{sp_tag}.candidates.dmnd"
        run([args.diamond, "makedb", "--in", str(cand_fa), "-d", str(sp_db)])

        # RBH: species candidates vs reference; reference vs species candidates.
        q1 = sp_dir / "cand_vs_ref.tsv"
        run([
            args.diamond, "blastp", "-q", str(cand_fa), "-d", str(ref_db),
            "-o", str(q1), "--outfmt", "6", "qseqid", "sseqid", "bitscore",
            "--max-target-seqs", "1", "--threads", str(args.threads)
        ])

        q2 = sp_dir / "ref_vs_cand.tsv"
        run([
            args.diamond, "blastp", "-q", str(ref_fa), "-d", str(sp_db),
            "-o", str(q2), "--outfmt", "6", "qseqid", "sseqid", "bitscore",
            "--max-target-seqs", "1", "--threads", str(args.threads)
        ])

        cand_to_ref = parse_top_hits(q1)
        ref_to_cand = parse_top_hits(q2)
        tx_to_candidate = {c.transcript_id: c for c in best_by_gene.values()}

        selected = {}
        for tx, ref in cand_to_ref.items():
            if ref_to_cand.get(ref) == tx:
                selected[ref] = tx_to_candidate[tx]

        cds_out = sp_dir / f"{sp_tag}.orthologs.cds.fa"
        pep_out = sp_dir / f"{sp_tag}.orthologs.pep.fa"

        cds_records = []
        pep_records = []

        for gene_id, c in sorted(selected.items()):
            flags = qc_flags(c.cds, c.protein, c.has_frameshift_hint)
            all_summary.append({
                "species": species,
                "gene_id": gene_id,
                "transcript_id": c.transcript_id,
                "chrom": c.chrom,
                "strand": c.strand,
                "score": f"{c.score:.2f}",
                "identity": f"{c.identity:.2f}",
                **{k: str(v) for k, v in flags.items()},
            })
            if flags["qc_pass"]:
                rec_id = f"{species}|{gene_id}|{c.transcript_id}"
                cds_records.append((rec_id, c.cds))
                pep_records.append((rec_id, c.protein.rstrip("*")))
                accepted[gene_id][species] = c

        write_fasta(cds_records, cds_out)
        write_fasta(pep_records, pep_out)

    summary_tsv = outdir / "ortholog_summary.tsv"
    fieldnames = [
        "species", "gene_id", "transcript_id", "chrom", "strand", "score", "identity",
        "in_frame", "start_codon_ok", "stop_codon_ok", "internal_stop", "translated_stop",
        "frameshift_hint", "qc_pass",
    ]
    with summary_tsv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(all_summary)

    multispecies_dir = outdir / "multispecies_by_gene"
    multispecies_dir.mkdir(exist_ok=True)
    for gene_id, sp_map in accepted.items():
        if len(sp_map) < 2:
            continue
        tag = sanitize(gene_id)
        cds_path = multispecies_dir / f"{tag}.cds.fa"
        pep_path = multispecies_dir / f"{tag}.pep.fa"
        cds_records = []
        pep_records = []
        for species, c in sorted(sp_map.items()):
            rid = f"{species}|{gene_id}|{c.transcript_id}"
            cds_records.append((rid, c.cds))
            pep_records.append((rid, c.protein.rstrip("*")))
        write_fasta(cds_records, cds_path)
        write_fasta(pep_records, pep_path)

    print(f"Pipeline completed. Results in: {outdir}")


if __name__ == "__main__":
    main()

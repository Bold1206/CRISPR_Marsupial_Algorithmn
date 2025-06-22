#!/usr/bin/env python3
import os
import sys
import subprocess
import argparse
import shutil
from Bio import SeqIO
import matplotlib.pyplot as plt

# Try to import Streamlit for UI mode, and raise max upload size to 2 GB (2048 MB)
try:
    import streamlit as st
    #st.set_option("server.maxUploadSize", 2048)
    UI_ENABLED = True
except ImportError:
    UI_ENABLED = False

# -------------------------------------------------------------------
# 0) Canonical data directory (absolute paths)
# -------------------------------------------------------------------
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR   = os.path.abspath(os.path.join(SCRIPT_DIR, os.pardir))
DATA_DIR   = os.path.join(ROOT_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)

# -------------------------------------------------------------------
# 1) File‐path parameters (all inside DATA_DIR)
# -------------------------------------------------------------------
INDEX_BASE         = os.path.join(DATA_DIR, "test_index")
TEMP_GRNA_FASTA    = os.path.join(DATA_DIR, "temp_gRNAs.fasta")
BWA_OUTPUT_SAM     = os.path.join(DATA_DIR, "bwa_output.sam")
FINAL_OUTPUT_TXT   = os.path.join(DATA_DIR, "gRNAs_with_off_targets.txt")
PERFECT_GUIDES_TXT = os.path.join(DATA_DIR, "perfect_gRNAs.txt")
HEATMAP_PNG        = os.path.join(DATA_DIR, "gRNA_metrics_heatmap.png")

# Default penalties (overridden by UI sliders or CLI flags)
SEED_PENALTY = 50
GC_PENALTY   = 10

# -------------------------------------------------------------------
# 2) Helper functions
# -------------------------------------------------------------------
def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT","TGCA"))[::-1]

def find_gRNAs(sequence: str):
    gRNAs = []
    L = len(sequence)
    # forward NGG
    for i in range(L - 23):
        pam = sequence[i+20:i+23]
        if pam[1:] == "GG":
            gRNAs.append((sequence[i:i+20], pam, i, "+"))
    # reverse CCN -> NGG on reverse complement
    for i in range(20, L - 2):
        pam_fw = sequence[i:i+3]
        if pam_fw[:2] == "CC":
            prot = sequence[i-20:i]
            g = revcomp(prot)
            p = revcomp(pam_fw)
            gRNAs.append((g, p, i-20, "-"))
    return gRNAs

def run_pipeline(target_seq: str, genome_fasta: str):
    """
    1) gRNA discovery
    2) Build/verify BWA index
    3) Align with BWA MEM
    4) Parse off-targets
    5) Score, write outputs, generate heatmap
    Returns (summary_list, perfect_list).
    """
    # 1) Discover gRNAs and write temp FASTA
    gRNAs = find_gRNAs(target_seq)
    with open(TEMP_GRNA_FASTA, "w") as f:
        for idx, (g, p, pos, st) in enumerate(gRNAs):
            f.write(f">gRNA_{idx}\n{g+p}\n")

    # Ensure BWA is on PATH
    bwa_exe = shutil.which("bwa")
    if bwa_exe is None:
        raise RuntimeError("❌ `bwa` not found on PATH. Please install BWA.")

    # 2) Build BWA index if missing
    if not os.path.exists(f"{INDEX_BASE}.bwt"):
        try:
            subprocess.run(
                [bwa_exe, "index", "-p", INDEX_BASE, genome_fasta],
                check=True, capture_output=True, text=True
            )
        except subprocess.CalledProcessError as e:
            raise RuntimeError(f"❌ BWA index failed:\n{e.stderr}") from e

    # 3) Run BWA MEM
    try:
        res = subprocess.run(
            [bwa_exe, "mem", "-a", "-T", "10", INDEX_BASE, TEMP_GRNA_FASTA],
            check=True, capture_output=True, text=True
        )
    except subprocess.CalledProcessError as e:
        raise RuntimeError(f"❌ BWA MEM failed:\n{e.stderr}") from e

    os.makedirs(os.path.dirname(BWA_OUTPUT_SAM), exist_ok=True)
    with open(BWA_OUTPUT_SAM, "w") as sam_f:
        sam_f.write(res.stdout)

    # 4) Load genome contigs
    contigs = {rec.id: str(rec.seq).upper()
               for rec in SeqIO.parse(genome_fasta, "fasta")}

    # 5) Pre-scan for perfect matches
    off_targets = {(g,p,pos,st): [] for g,p,pos,st in gRNAs}
    seen = set()
    for g, p, pos, st in gRNAs:
        full = g + p
        for chrom, seq in contigs.items():
            idx0 = seq.find(full)
            while idx0 != -1:
                if (chrom, idx0) not in seen:
                    seen.add((chrom, idx0))
                    off_targets[(g,p,pos,st)].append((chrom, idx0, 0, True))
                idx0 = seq.find(full, idx0+1)

    # 6) Parse SAM for mismatches
    with open(BWA_OUTPUT_SAM) as sam_f:
        for line in sam_f:
            if line.startswith("@"): continue
            fld  = line.split()
            flag = int(fld[1])
            if flag & 4: continue
            chrom = fld[2]
            pos0  = int(fld[3]) - 1
            idx   = int(fld[0].split("_")[1])
            g,p,start,st = gRNAs[idx]
            if (chrom, pos0) in seen: continue
            seq23 = contigs.get(chrom, "")[pos0:pos0+23]
            full  = g+p if st=="+" else revcomp(g+p)
            if seq23 != full: continue
            md_tag = next((t[5:] for t in fld[11:] if t.startswith("MD:Z:")), "")
            mm     = sum(1 for c in md_tag if c in "ACGT")
            seed   = (seq23[12:20] == g[-8:])
            off_targets[(g,p,start,st)].append((chrom, pos0, mm, seed))

    # 7) Score, write outputs, collect perfect guides
    summary = []
    perfect = []
    os.makedirs(os.path.dirname(FINAL_OUTPUT_TXT), exist_ok=True)
    with open(FINAL_OUTPUT_TXT, "w") as out:
        for i, ((g,p,pos,st), hits) in enumerate(off_targets.items(), start=1):
            unique_hits = {(c,ph) for c,ph,_,_ in hits}
            cnt = len(unique_hits)
            sc  = 100
            for _,_,mm,seed in hits:
                if seed:
                    sc -= SEED_PENALTY
                else:
                    sc -= {0:40, 1:25, 2:15, 3:7}.get(mm, 3)
            gc_pct = (g.count("G") + g.count("C"))/20*100
            if gc_pct < 40 or gc_pct > 60:
                sc -= GC_PENALTY
            sc = max(sc, 0)

            out.write(
                f"gRNA {i} at {pos} strand{st}: {g} (PAM:{p}) | "
                f"Off-targets:{cnt} | Score:{sc}/100 | GC%:{gc_pct:.1f}\n"
            )
            summary.append({"Index":i, "gRNA":g, "PAM":p, "Strand":st,
                            "Off":cnt, "Score":sc, "GC":gc_pct})
            if sc == 100:
                perfect.append({"Index":i, "gRNA":g, "PAM":p, "Strand":st})

    # Write perfect-score guides
    os.makedirs(os.path.dirname(PERFECT_GUIDES_TXT), exist_ok=True)
    with open(PERFECT_GUIDES_TXT, "w") as pf:
        pf.write("gRNAs with perfect 100/100 score:\n")
        for rec in perfect:
            pf.write(
                f"gRNA {rec['Index']}: {rec['gRNA']} "
                f"(PAM:{rec['PAM']}, strand{rec['Strand']})\n"
            )

    # 8) Generate heatmap
    offs = [r["Off"]   for r in summary]
    scs  = [r["Score"] for r in summary]
    gcs  = [r["GC"]    for r in summary]
    idxs = [r["Index"] for r in summary]

    plt.figure(figsize=(10,6))
    plt.imshow([offs, scs, gcs], aspect="auto")
    plt.yticks([0,1,2], ["Off-targets","Score","GC%"])
    plt.xticks(range(len(idxs)), idxs, rotation=90)
    plt.colorbar(label="Value")
    plt.tight_layout()
    os.makedirs(os.path.dirname(HEATMAP_PNG), exist_ok=True)
    plt.savefig(HEATMAP_PNG)

    os.remove(TEMP_GRNA_FASTA)
    return summary, perfect

# -------------------------------------------------------------------
# 3) Dispatch: Streamlit UI or CLI
# -------------------------------------------------------------------
if UI_ENABLED and st:
    st.title("Marsupial CRISPR gRNA Designer")
    st.markdown("Upload target & genome FASTAs, adjust penalties, click Run.")

    target_u = st.file_uploader("Target FASTA", type=["fa","fasta"])
    genome_u = st.file_uploader("Genome FASTA", type=["fa","fasta"])
    seed_pen = st.slider("Seed penalty", 0, 100, SEED_PENALTY)
    gc_pen   = st.slider("GC penalty",   0, 50,  GC_PENALTY)

    if st.button("Run pipeline"):
        if not target_u or not genome_u:
            st.error("Please upload both FASTA files.")
        else:
            open("tmp_target.fa", "wb").write(target_u.getbuffer())
            open("tmp_genome.fa", "wb").write(genome_u.getbuffer())
            SEED_PENALTY = seed_pen
            GC_PENALTY   = gc_pen

            st.info("Running pipeline… this may take a while")
            try:
                summary, perfect = run_pipeline(
                    open("tmp_target.fa").read().upper().replace("\n",""),
                    "tmp_genome.fa"
                )
            except RuntimeError as e:
                st.error(str(e))
                st.stop()

            st.success("Pipeline complete!")
            st.subheader("All scored gRNAs")
            st.table(summary)
            st.subheader("Perfect-score guides")
            st.table(perfect)
            st.subheader("Heatmap")
            st.image(HEATMAP_PNG, use_column_width=True)

else:
    parser = argparse.ArgumentParser(description="CRISPR gRNA pipeline (CLI mode).")
    parser.add_argument("--target-fasta", required=True)
    parser.add_argument("--genome-fasta", required=True)
    parser.add_argument("--seed-penalty", type=int, default=SEED_PENALTY)
    parser.add_argument("--gc-penalty",   type=int, default=GC_PENALTY)
    args = parser.parse_args()

    SEED_PENALTY = args.seed_penalty
    GC_PENALTY   = args.gc_penalty

    seq_rec = SeqIO.read(args.target_fasta, "fasta")
    target_seq = str(seq_rec.seq).upper().replace("\n","").replace(" ","")

    print("Running pipeline in CLI mode…")
    try:
        summary, perfect = run_pipeline(target_seq, args.genome_fasta)
    except RuntimeError as e:
        print(f"Error: {e}")
        sys.exit(1)

    print("Done.")
    print(f" - Full results:    {FINAL_OUTPUT_TXT}")
    print(f" - Perfect guides:  {PERFECT_GUIDES_TXT}")
    print(f" - Heatmap image:   {HEATMAP_PNG}")

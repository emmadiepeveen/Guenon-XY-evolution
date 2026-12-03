"""Final Y gene annotation of the five male guenons, in one GFF3:
1. CAT liftover, without the ampliconic loci (these did not lift over reliably)
2. the filtered ampliconic gene copies (miniprot models, 02_ampliconic_genes)
3. the novel ab initio genes (Tiberius, 03_ab_initio), except genes already in the macaque PAR;
   genes with several copies in a species are numbered (e.g. KRT18_1, KRT18_2)
"""
import re
import pandas as pd

EMMA     = "/cfs/klemming/home/e/emmadpv/EMMA/output"
CAT_GFF  = f"{EMMA}/CACTUS/CAT_y_v3/output/consensus_gene_set/{{name}}.gff3"
COPIES   = f"{EMMA}/blat/ampliconic_copies_filtered.tsv"
NOVEL    = f"{EMMA}/curated_final/chrom_files_v3/validation/all_species_tiberius_novel_filtered.tsv"
TIBERIUS = f"{EMMA}/curated_final/chrom_files_v3/tiberius/{{sp}}_chrY_v3_tiberius.gtf"
FAMILIES = "../02_ampliconic_genes/family_loci_y.csv"
OUT      = "../results/guenon_chrY_annotation.gff3"

SPECIES = {"ANI": "Allenopithecus_nigroviridis", "ASO": "Allochrocebus_solatus", "CCE": "Cercopithecus_cephus",
           "CPO": "Cercopithecus_pogonias", "EPA": "Erythrocebus_patas"}
PAR_GENES = ["PLCXD1", "GTPBP6", "PPP2R3B", "SHOX", "AKAP17A", "P2RY8", "SLC25A6", "ASMTL"]
AMPLICONIC_LOCI = set(", ".join(pd.read_csv(FAMILIES).Gene).split(", "))


def attr(s, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", s)
    return m.group(1) if m else None


def cat_lines(sp, name):
    """CAT liftover without the ampliconic loci. CAT IDs start with the first 10 letters of the
    genome name (the same for both Cercopithecus species), so the species code is added to them."""
    out = []
    for line in open(CAT_GFF.format(name=name)):
        f = line.rstrip("\n").split("\t")
        if len(f) == 9 and attr(f[8], "gene_name") not in AMPLICONIC_LOCI:
            f[8] = re.sub(r"(^|;)(ID|Parent)=", rf"\1\2={sp}_", f[8])
            out.append("\t".join(f))
    return out


def ampliconic_lines(name, copies):
    """Per copy, the miniprot model with the highest identity (ties: highest score), in chromosome coordinates."""
    out = []
    for _, c in copies[copies.species == name].iterrows():
        models = {}
        for line in open(c.gff_out):
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(f) < 9:
                continue
            if f[2] == "mRNA":
                models[attr(f[8], "ID")] = {"identity": float(attr(f[8], "Identity") or 0), "score": float(f[5]),
                                            "seqid": f[0], "strand": f[6], "CDS": [], "stop_codon": []}
            elif f[2] in ("CDS", "stop_codon"):
                models[attr(f[8], "Parent")][f[2]].append((int(f[3]), int(f[4]), f[7]))
        m = max((m for m in models.values() if m["CDS"]), key=lambda m: (m["identity"], m["score"]))

        # window header is chrom:start-end with a 0-based start, miniprot positions are 1-based within the window
        chrom, win = m["seqid"].split(":")
        offset = int(win.split("-")[0])
        gene = f"{name}_{c.family}_copy{c.copy_n}"
        cds = sorted((s + offset, e + offset, ph) for s, e, ph in m["CDS"])
        start, end, strand = cds[0][0], cds[-1][1], m["strand"]
        out.append(f"{chrom}\tminiprot\tgene\t{start}\t{end}\t.\t{strand}\t.\tID={gene}_G;Name={c.family};"
                   f"gene_name={c.family};gene_biotype=protein_coding;family={c.family};copy_n={c.copy_n}")
        out.append(f"{chrom}\tminiprot\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t"
                   f"ID={gene}_T;Parent={gene}_G;Name={c.family};gene_name={c.family}")
        for s, e, ph in cds:
            out.append(f"{chrom}\tminiprot\texon\t{s}\t{e}\t.\t{strand}\t.\tParent={gene}_T")
            out.append(f"{chrom}\tminiprot\tCDS\t{s}\t{e}\t.\t{strand}\t{ph}\tParent={gene}_T")
        for s, e, _ in m["stop_codon"]:
            out.append(f"{chrom}\tminiprot\tstop_codon\t{s + offset}\t{e + offset}\t.\t{strand}\t.\tParent={gene}_T")
    return out


def novel_lines(sp, novel):
    """Novel Tiberius genes as gene -> mRNA -> exon + CDS."""
    names = dict(zip(novel.loc[novel.species == sp, "transcript"], novel.loc[novel.species == sp, "new_name"]))
    tx, cds = {}, {}
    for line in open(TIBERIUS.format(sp=sp)):
        f = line.rstrip("\n").split("\t")
        m = re.search('transcript_id "([^"]+)"', f[8]) if len(f) > 8 else None
        if m and m.group(1) in names:
            if f[2] == "transcript":
                tx[m.group(1)] = f
            elif f[2] == "CDS":
                cds.setdefault(m.group(1), []).append(f)
    out = []
    for t, name in names.items():
        chrom, start, end, strand = tx[t][0], tx[t][3], tx[t][4], tx[t][6]
        gid = f"{sp}_{name}"
        out.append(f"{chrom}\tTiberius\tgene\t{start}\t{end}\t.\t{strand}\t.\tID={gid};Name={name}")
        out.append(f"{chrom}\tTiberius\tmRNA\t{start}\t{end}\t.\t{strand}\t.\tID={gid}.t1;Parent={gid};Name={name};tiberius_id={t}")
        for k, c in enumerate(sorted(cds[t], key=lambda x: int(x[3])), 1):
            out.append(f"{chrom}\tTiberius\texon\t{c[3]}\t{c[4]}\t.\t{strand}\t.\tID={gid}.t1.exon{k};Parent={gid}.t1")
            out.append(f"{chrom}\tTiberius\tCDS\t{c[3]}\t{c[4]}\t.\t{strand}\t{c[7]}\tID={gid}.t1.cds{k};Parent={gid}.t1")
    return out


copies = pd.read_csv(COPIES, sep="\t")
novel = (pd.read_csv(NOVEL, sep="\t").dropna(subset=["gene"]).query("gene not in @PAR_GENES")
           .sort_values(["species", "chrom", "start"]).copy())
n = novel.groupby(["species", "gene"]).transcript.transform("count")
i = novel.groupby(["species", "gene"]).cumcount() + 1
novel["new_name"] = novel.gene.where(n == 1, novel.gene + "_" + i.astype(str))

lines = []
for sp, name in SPECIES.items():
    parts = {"CAT": cat_lines(sp, name), "ampliconic": ampliconic_lines(name, copies), "novel": novel_lines(sp, novel)}
    print(sp, {k: sum(l.split("\t")[2] == "gene" for l in v) for k, v in parts.items()})
    lines += parts["CAT"] + parts["ampliconic"] + parts["novel"]

gene_ids = [attr(l.split("\t")[8], "ID") for l in lines if l.split("\t")[2] == "gene"]
assert len(gene_ids) == len(set(gene_ids)), "duplicate gene IDs"
with open(OUT, "w") as fh:
    fh.write("##gff-version 3\n" + "\n".join(lines) + "\n")
print(f"{len(gene_ids)} genes -> {OUT}")

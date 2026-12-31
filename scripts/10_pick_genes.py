import gzip, re
genes = {g.strip() for g in open("retina_genes.txt") if g.strip()}
skip = {"upstream_gene_variant", "downstream_gene_variant"}
found, kept = set(), 0
with gzip.open("RP_cohort.VEP.vcf.gz", "rt") as fin, gzip.open("RP_cohort.retina.vcf.gz", "wt") as out:
    for line in fin:
        if line.startswith("#"):
            if line.startswith("##INFO=<ID=CSQ"):
                f = line.split("Format: ")[1].split('"')[0].split("|")
                s, c = f.index("SYMBOL"), f.index("Consequence")
            out.write(line); continue
        m = re.search(r"(?:^|;)CSQ=([^;]*)", line.split("\t")[7])
        if not m: continue
        hit = set()
        for e in m.group(1).split(","):
            x = e.split("|")
            if x[s] in genes and set(x[c].split("&")) - skip:
                hit.add(x[s])
        if hit:
            out.write(line); kept += 1; found |= hit
print("Variants kept:", kept)
print("Genes with variants:", len(found), "of", len(genes))

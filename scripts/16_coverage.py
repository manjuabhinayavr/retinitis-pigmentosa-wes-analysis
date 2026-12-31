import gzip, re, csv, glob, os, subprocess, collections
genes = {g.strip() for g in open("variants/annotated/retina_genes.txt") if g.strip()}
parts = collections.defaultdict(list)
for line in gzip.open("reference/GRCh38.p14.gtf.gz", "rt"):
    c = line.split("\t")
    if len(c) < 9 or c[2] != "CDS" or not c[0].startswith("NC_"): continue
    g = re.search(r'gene_id "([^"]+)"', c[8]).group(1)
    if g in genes: parts[(g, c[0])].append((int(c[3]) - 1, int(c[4])))
with open("results/genes.bed", "w") as bed:
    for (g, chrom), iv in parts.items():
        merged = []
        for s, e in sorted(iv):
            if merged and s <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], e)
            else: merged.append([s, e])
        for s, e in merged: bed.write(f"{chrom}\t{s}\t{e}\t{g}\n")
where = collections.defaultdict(set)
for line in open("results/genes.bed"):
    chrom, s, e, g = line.split()
    for p in range(int(s) + 1, int(e) + 1): where[(chrom, p)].add(g)
bams = sorted(glob.glob("alignment/*_markdup.bam"))
names = [os.path.basename(b).split("_")[0] for b in bams]
total, good, depth = collections.Counter(), collections.Counter(), collections.Counter()
cmd = [os.path.expanduser("~/miniconda3/envs/ngs_env/bin/samtools"), "depth", "-a", "-Q", "20", "-b", "results/genes.bed", *bams]
run = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
for line in run.stdout:
    f = line.split()
    for g in where[(f[0], int(f[1]))]:
        for n, d in zip(names, map(int, f[2:])):
            total[(n, g)] += 1; depth[(n, g)] += d; good[(n, g)] += d >= 10
if run.wait(): raise SystemExit("samtools failed")
found = sorted({g for _, g in total})
with open("results/gene_coverage.csv", "w", newline="") as out:
    w = csv.writer(out); w.writerow(["Sample", "Gene", "Coding_bases", "Mean_depth", "Percent_10x"])
    for n in names:
        for g in found:
            t = total[(n, g)]
            w.writerow([n, g, t, round(depth[(n, g)] / t, 1), round(100 * good[(n, g)] / t, 1)])
print("Genes in list:", len(genes), "| with coding regions found:", len(found))
for n in names:
    t = sum(total[(n, g)] for g in found)
    low = sum(good[(n, g)] / total[(n, g)] < 0.9 for g in found)
    print(n, "bases at 10x or more:", round(100 * sum(good[(n, g)] for g in found) / t, 1), "% | genes below 90%:", low)

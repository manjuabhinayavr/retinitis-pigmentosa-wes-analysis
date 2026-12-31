cd ~/RP_WES_Project
wget -O reference/clinvar_GRCh38.vcf.gz https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
python3 - <<'EOF'
import csv, gzip
rows = list(csv.DictReader(open("variants/annotated/RP_shortlist.csv")))
want = {(r["Chrom"], r["Pos"], r["Ref"], r["Alt"]): None for r in rows}
date = ""
for l in gzip.open("reference/clinvar_GRCh38.vcf.gz", "rt"):
    if l.startswith("##fileDate"): date = l.strip().split("=")[1]
    if l.startswith("#"): continue
    c = l.rstrip("\n").split("\t")
    k = (c[0], c[1], c[3], c[4])
    if k in want:
        i = dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)
        want[k] = [c[2], i.get("CLNSIG", ""), i.get("CLNREVSTAT", ""), i.get("CLNSIGCONF", "")]
with open("results/clinvar_check.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["Sample","Gene","HGVSc","HGVSp","VariationID","Classification","Review_status","Conflict_details","ClinVar_file_date"])
    for r in rows:
        v = want[(r["Chrom"], r["Pos"], r["Ref"], r["Alt"])] or ["", "no exact match", "", ""]
        w.writerow([r["Sample"], r["Gene"], r["HGVSc"].split(":")[-1], r["HGVSp"].split(":")[-1], *v, date])
EOF

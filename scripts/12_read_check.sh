cd ~/RP_WES_Project && python3 - <<'EOF' > results/read_checks.txt
import csv, subprocess
acc = {l.split()[1]: l.split()[0] for l in open("variants/joint/chr_map.txt") if l.strip()}
for r in csv.DictReader(open("variants/annotated/RP_shortlist.csv")):
    s, p = r["Sample"], r["Pos"]
    print("==", s, r["Gene"], r["Chrom"], p, r["Ref"] + ">" + r["Alt"], "AD=" + r["AD"])
    x = subprocess.run(["samtools", "mpileup", "-r", f"{acc[r['Chrom']]}:{p}-{p}", f"alignment/{s}_markdup.bam"], capture_output=True, text=True)
    print(x.stdout or "NO OUTPUT " + x.stderr)
EOF

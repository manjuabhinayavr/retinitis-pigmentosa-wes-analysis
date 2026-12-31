cd ~/RP_WES_Project
cat > /tmp/ph.py <<'EOF'
import sys, re, collections
n = collections.Counter()
for line in sys.stdin:
    f = line.split("\t")
    ref, q, seq, got = int(f[3]), 0, f[9], {}
    for length, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
        length = int(length)
        if op in "M=X":
            for i in range(length): got[ref+i] = got.get(ref+i, "") + seq[q+i]
            ref += length; q += length
        elif op in "DN":
            for i in range(length): got[ref+i] = ""
            ref += length
        elif op == "I":
            got[ref-1] = got.get(ref-1, "") + seq[q:q+length]; q += length
        elif op == "S": q += length
    if all(p in got for p in range(54626065, 54626069)):
        n[got[54626066] + got[54626067]] += 1
for k, v in n.most_common(): print(k or "(both deleted)", v)
EOF
samtools view -F 3332 alignment/SRR13386355_markdup.bam NC_000008.11:54626066-54626067 | python3 /tmp/ph.py

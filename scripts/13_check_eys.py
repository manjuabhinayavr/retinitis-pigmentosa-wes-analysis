import re, subprocess
bam = "SRR13386294_markdup.bam"
chrom = "NC_000006.12"
for pos in (63720987, 64590909):
    out = subprocess.run(["samtools","view","-F","3844",bam,f"{chrom}:{pos}-{pos}"],
                         capture_output=True, text=True, check=True).stdout
    count, pairs = {}, {}
    for line in out.splitlines():
        f = line.split("\t")
        name, flag, ref, cigar, seq = f[0], int(f[1]), int(f[3]), f[5], f[9]
        q, ins, after = 0, "", False
        covered = False
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
            n = int(n)
            if op in "M=X":
                if ref <= pos < ref + n: covered = True
                if ref <= pos + 1 < ref + n: after = True
                ref += n; q += n
            elif op == "I":
                if ref == pos + 1: ins = seq[q:q+n]
                q += n
            elif op == "S":
                q += n
            elif op in "DN":
                ref += n
        if not covered or not (after or ins):
            continue
        key = (ins or "no insertion", "reverse" if flag & 16 else "forward")
        count[key] = count.get(key, 0) + 1
        pairs.setdefault(key[0], set()).add(name)
    print("Position", pos)
    for k in sorted(count):
        print("  ", k[0], k[1], count[k])
    for k in sorted(pairs):
        print("  ", k, "unique pairs", len(pairs[k]))

import gzip, re, csv, glob, collections
from urllib.parse import unquote
MAXAF = 0.01
genes = {g.strip() for g in open("retina_genes.txt") if g.strip()}
moi = {}
for p in glob.glob("*.tsv"):
    rows = list(csv.reader(open(p, encoding="utf-8-sig"), delimiter="\t"))
    if rows and "Model_Of_Inheritance" in rows[0]:
        m = rows[0].index("Model_Of_Inheritance")
        moi = {r[0]: r[m] for r in rows[1:] if len(r) > m}
def nums(t):
    out = []
    for v in (t or "").split("&"):
        try: out.append(float(v))
        except ValueError: pass
    return out
def site_ok(info, snp):
    def bad(k, f):
        v = nums(info.get(k))
        return bool(v) and f(v[0])
    if bad("QD", lambda v: v < 2): return False
    if bad("FS", lambda v: v > (60 if snp else 200)): return False
    if bad("ReadPosRankSum", lambda v: v < (-8 if snp else -20)): return False
    if snp and (bad("SOR", lambda v: v > 3) or bad("MQ", lambda v: v < 40) or bad("MQRankSum", lambda v: v < -12.5)): return False
    return True
result = []
with gzip.open("RP_cohort.retina.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("##INFO=<ID=CSQ"):
            F = line.split("Format: ")[1].split('"')[0].split("|")
            extra = [k for k in F if "REVEL" in k.upper() or "CLINPRED" in k.upper()]
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
        if line.startswith("#"): continue
        c = line.rstrip("\n").split("\t")
        ref, alts = c[3], c[4].split(",")
        info = dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)
        csq = [dict(zip(F, e.split("|"))) for e in info.get("CSQ", "").split(",")]
        trim = any(len(a) != len(ref) for a in alts) and all(a[0] == ref[0] for a in alts if a != "*")
        for i, alt in enumerate(alts, 1):
            if alt == "*": continue
            va = (alt[1:] or "-") if trim else alt
            if not site_ok(info, len(ref) == 1 and len(alt) == 1): continue
            by_gene = collections.defaultdict(list)
            for d in csq:
                if d["Allele"] == va and d["SYMBOL"] in genes and set(d["Consequence"].split("&")) - {"upstream_gene_variant", "downstream_gene_variant"}:
                    by_gene[d["SYMBOL"]].append(d)
            for gene, ent in by_gene.items():
                af = max([x for d in ent for k in F if k.startswith("gnomAD") and "AF" in k for x in nums(d[k])], default=None)
                clin = sorted({unquote(d.get("ClinVar_CLNSIG", "")) for d in ent} - {""})
                patho = any(re.search(r"pathogenic(?!ity)", x, re.I) for x in clin)
                splice = max([x for d in ent for k in F if k.startswith("SpliceAI_pred_DS") for x in nums(d[k])], default=0)
                strong = any(d["IMPACT"] in ("HIGH", "MODERATE") for d in ent)
                if not (patho or strong or splice >= 0.2): continue
                if af is not None and af > (0.05 if patho else MAXAF): continue
                rank = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
                worst = sorted(ent, key=lambda d: (rank.get(d["IMPACT"], 4), not d.get("MANE"), d.get("CANONICAL") != "YES"))[0]
                best = worst
                fmt = c[8].split(":")
                for name, col in zip(samples, c[9:]):
                    g = dict(zip(fmt, col.split(":")))
                    gt = re.split(r"[/|]", g.get("GT", "."))
                    n = gt.count(str(i))
                    dp, gq = nums(g.get("DP")), nums(g.get("GQ"))
                    if not n or not dp or not gq or dp[0] < 10 or gq[0] < 20: continue
                    row = {"Sample": name, "Gene": gene, "Inheritance_PanelApp": moi.get(gene, ""),
                           "Chrom": c[0], "Pos": c[1], "Ref": ref, "Alt": alt,
                           "Zygosity": "hom_or_hemi" if n == len(gt) else "het",
                           "DP": int(dp[0]), "GQ": int(gq[0]), "AD": g.get("AD", ""),
                           "Worst_consequence": worst["Consequence"], "Impact": worst["IMPACT"],
                           "HGVSc": best.get("HGVSc", ""), "HGVSp": unquote(best.get("HGVSp", "")),
                           "ClinVar": ";".join(clin),
                           "gnomAD_max_AF": "unknown" if af is None else af,
                           "Frequency_note": "no gnomAD value found" if af is None else
                               ("above 1%, kept only for ClinVar: check evidence" if af > MAXAF else "1% or below"),
                           "CADD": best.get("CADD_PHRED", ""), "AlphaMissense": best.get("am_pathogenicity", ""),
                           "SpliceAI_max": splice}
                    for k in extra: row[k] = best.get(k, "")
                    result.append(row)
count = collections.Counter((r["Sample"], r["Gene"]) for r in result)
for r in result: r["Variants_in_gene_this_sample"] = count[(r["Sample"], r["Gene"])]
result.sort(key=lambda r: (r["Sample"], not re.search(r"pathogenic(?!ity)", r["ClinVar"], re.I), r["Impact"] != "HIGH", r["Gene"]))
if result:
    with open("RP_shortlist.csv", "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(result[0])); w.writeheader(); w.writerows(result)
print("Genes with inheritance info:", len(moi))
print("Rows:", len(result))
print("Unique variants:", len({(r["Chrom"], r["Pos"], r["Alt"]) for r in result}))
print("ClinVar pathogenic/likely rows:", sum(bool(re.search(r"pathogenic(?!ity)", r["ClinVar"], re.I)) for r in result))
print("REVEL/ClinPred columns:", extra or "not found")

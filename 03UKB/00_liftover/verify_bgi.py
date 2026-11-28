import csv, random, sqlite3
BGI = '<UKB_IMPUTED_DIR>/ukb_imp_chr{c}_v3.bgen.bgi'
comp = {'A':'T','T':'A','C':'G','G':'C'}
rows = list(csv.DictReader(open('results/model_snps_hg19.tsv'), delimiter='\t'))
random.seed(1)
samp = random.sample(rows, min(300, len(rows)))
hit = concord = 0
for r in samp:
    c = int(r['chr']); pos = int(r['pos_hg19'])
    ea = r['effect_allele']; oa = r['other_allele']
    con = sqlite3.connect(BGI.format(c=c)); cur = con.cursor()
    cur.execute('SELECT allele1,allele2 FROM Variant WHERE position=?', (pos,))
    al = cur.fetchall(); con.close()
    if not al:
        continue
    hit += 1
    want = {ea, oa}; wantc = {comp.get(ea, ea), comp.get(oa, oa)}
    if any({a1.upper(), a2.upper()} in (want, wantc) for a1, a2 in al):
        concord += 1
print(f'sampled={len(samp)} position_hit={hit} allele_concordant={concord}')

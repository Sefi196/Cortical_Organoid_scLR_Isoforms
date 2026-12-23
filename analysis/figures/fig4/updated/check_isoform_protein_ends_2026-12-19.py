"""Discussion support check (2026-12-19).

1. RPS24 and QKI: translate every GENCODE v47 coding transcript from GRCh38 (exons spliced from the genome,
   never from transcript_assembly.fa, whose minus-strand exon order is scrambled) and print length + C-terminus,
   so the Fig 4 isoforms can be matched to the names used in the literature (RPS24a/b/c, QKI-5/6/7).
2. HIKESHI novel isoform BambuTx9799: translate from the canonical start codon and report where the stop codon
   lies relative to the last exon-exon junction (50-nt NMD rule).

Run: python3 check_isoform_protein_ends_2026-12-19.py  (needs samtools; uses the flair env copy)
"""
import re, subprocess, collections

GTF = 'data/ref_files/gencode.v47.annotation.gtf'
BAMBU_GTF = 'data/ref_files/isoform_annotated.gtf'
FA = 'data/ref_files/hg38.analysisSet.fa'
SAMTOOLS = 'samtools'
GENES = {'RPS24', 'QKI', 'HIKESHI'}
FOCUS = {'ENST00000360830', 'ENST00000464716', 'ENST00000645440', 'ENST00000372360', 'ENST00000361758'}

CODON = {}
bases = 'TCAG'
aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
i = 0
for a in bases:
    for b in bases:
        for c in bases:
            CODON[a + b + c] = aas[i]; i += 1

def translate(s):
    return ''.join(CODON.get(s[k:k + 3], 'X') for k in range(0, len(s) - 2, 3))

def rc(s):
    return s[::-1].translate(str.maketrans('ACGTacgtN', 'TGCAtgcaN'))

def fetch(chrom, s, e):
    out = subprocess.run([SAMTOOLS, 'faidx', FA, f'{chrom}:{s}-{e}'], capture_output=True, text=True, check=True).stdout
    return ''.join(out.split('\n')[1:]).upper()

def parse(gtf, keep):
    tx = {}
    exons = collections.defaultdict(list); cds = collections.defaultdict(list)
    for line in open(gtf):
        if line.startswith('#'): continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon', 'CDS'): continue
        a = f[8]
        gm = re.search(r'gene_name "([^"]+)"', a)
        tid = re.search(r'transcript_id "([^"]+)"', a).group(1)
        if not keep(gm.group(1) if gm else '', tid, a): continue
        if f[2] == 'transcript':
            nm = re.search(r'transcript_name "([^"]+)"', a)
            tx[tid] = dict(chrom=f[0], strand=f[6], name=nm.group(1) if nm else tid,
                           canonical='Ensembl_canonical' in a,
                           biotype=(re.search(r'transcript_type "([^"]+)"', a) or [None, ''])[1] if re.search(r'transcript_type "([^"]+)"', a) else '')
        elif f[2] == 'exon':
            exons[tid].append((int(f[3]), int(f[4])))
        else:
            cds[tid].append((int(f[3]), int(f[4])))
    return tx, exons, cds

def spliced(chrom, strand, segs):
    segs = sorted(segs)
    s = ''.join(fetch(chrom, a, b) for a, b in segs)
    return rc(s) if strand == '-' else s

tx, exons, cds = parse(GTF, lambda g, t, a: g in GENES)

print('=== RPS24 and QKI coding transcripts (GENCODE v47) ===')
for g in ['RPS24', 'QKI']:
    for tid, d in sorted(tx.items(), key=lambda kv: kv[1]['name']):
        if not d['name'].startswith(g + '-') or not cds[tid]: continue
        prot = translate(spliced(d['chrom'], d['strand'], cds[tid])).rstrip('*')
        flag = ' <== Fig 4' if tid.split('.')[0] in FOCUS else ''
        print(f"{d['name']:12s} {tid:20s} {len(prot):4d} aa  canon={d['canonical']!s:5s} C-term ...{prot[-30:]}{flag}")

print('\n=== HIKESHI canonical vs novel BambuTx9799 ===')
canon = [t for t, d in tx.items() if d['name'].startswith('HIKESHI-') and d['canonical']][0]
cd = tx[canon]
cprot = translate(spliced(cd['chrom'], cd['strand'], cds[canon])).rstrip('*')
print('canonical', cd['name'], canon, cd['strand'], len(cprot), 'aa')
print('canonical exons', sorted(exons[canon]))
start_codon_genomic = min(a for a, b in cds[canon]) if cd['strand'] == '+' else max(b for a, b in cds[canon])

btx, bex, _ = parse(BAMBU_GTF, lambda g, t, a: t.startswith('BambuTx9799'))
for tid in bex:
    ex = sorted(bex[tid])
    chrom = cd['chrom']; strand = cd['strand']
    print('novel', tid, 'exons', ex)
    seq = spliced(chrom, strand, ex)
    # transcript coordinate of the canonical start codon
    order = ex if strand == '+' else ex[::-1]
    pos = 0; tstart = None
    for a, b in order:
        if a <= start_codon_genomic <= b:
            tstart = pos + (start_codon_genomic - a if strand == '+' else b - start_codon_genomic)
            break
        pos += b - a + 1
    if tstart is None:
        print('  canonical start codon not in this transcript'); continue
    orf = translate(seq[tstart:])
    stop = orf.find('*')
    prot = orf[:stop]
    stop_nt_end = tstart + 3 * (stop + 1)  # transcript coordinate just after the stop codon
    junctions = []
    pos = 0
    for a, b in order[:-1]:
        pos += b - a + 1; junctions.append(pos)
    last_j = junctions[-1] if junctions else None
    print(f'  starts with {seq[tstart:tstart+3]}; protein {len(prot)} aa; identical to canonical for first '
          f'{next((k for k in range(min(len(prot), len(cprot))) if prot[k] != cprot[k]), min(len(prot), len(cprot)))} aa')
    print('  novel C-term ...' + prot[-30:])
    print('  canonical C-term ...' + cprot[-30:])
    print(f'  stop codon ends at transcript nt {stop_nt_end}; last exon-exon junction at nt {last_j}; '
          f'distance stop->last junction = {last_j - stop_nt_end if last_j else "NA"} nt '
          f'({"NMD-competent (>50 nt upstream)" if last_j and last_j - stop_nt_end > 50 else "escapes the 50-nt rule"})')

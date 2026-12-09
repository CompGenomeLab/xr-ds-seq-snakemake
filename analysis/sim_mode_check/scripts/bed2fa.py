"""Fast bedtools-getfasta -s replacement: genome held in memory.
Usage: bed2fa.py genome.fa chroms.txt in.bed out.fa
Header format matches getfasta -s: >chrom:start-end(strand)
"""
import sys

genome_fa, chroms_txt, bed, out = sys.argv[1:5]
keep = set(open(chroms_txt).read().split())
seqs, name, buf = {}, None, []
with open(genome_fa, "rb") as f:
    for line in f:
        if line.startswith(b">"):
            if name in keep:
                seqs[name] = b"".join(buf)
            name, buf = line[1:].split()[0].decode(), []
        elif name in keep:
            buf.append(line.rstrip())
    if name in keep:
        seqs[name] = b"".join(buf)
print("loaded", len(seqs), "chroms", file=sys.stderr)

comp = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
with open(bed, "rb") as b, open(out, "wb", buffering=16 << 20) as o:
    for line in b:
        p = line.split(b"\t")
        c = p[0].decode()
        s, e = int(p[1]), int(p[2])
        strand = p[5].strip() if len(p) > 5 else b"+"
        seq = seqs[c][s:e]
        if strand == b"-":
            seq = seq.translate(comp)[::-1]
        o.write(b">%s:%d-%d(%s)\n%s\n" % (p[0], s, e, strand, seq))

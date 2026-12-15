#!/usr/bin/env python3
"""Single-pass, raw-pileup mitochondrial consensus correction (Python 3 + samtools)."""
import argparse
import collections
import csv
import datetime
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import os

FIELDS = ['chrom','pos','ref','alt','type','depth','eligible','count','af','forward','reverse','decision']

def fasta(path):
    header = None
    chunks = []
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            if header is not None:
                raise ValueError('Expected one mitochondrial FASTA record')
            header = line[1:].strip()
        elif line.strip():
            if header is None:
                raise ValueError('Invalid FASTA')
            chunks.append(line.strip().upper())
    seq = ''.join(chunks)
    if not header or not seq or set(seq)-set('ACGTN'):
        raise ValueError('Empty or invalid mitochondrial FASTA (expected A/C/G/T/N)')
    return header, seq

def write_fasta(path, header, seq):
    with path.open('w') as out:
        out.write('>'+header+'\n')
        for i in range(0,len(seq),60):
            out.write(seq[i:i+60]+'\n')

def parse(bases, ref):
    obs=[]; i=0
    while i<len(bases):
        c=bases[i]; i+=1
        if c=='^':
            if i>=len(bases): raise ValueError('Incomplete read-start marker')
            i+=1; continue
        if c=='$': continue
        if c in '+-':
            m=re.match(r'\d+',bases[i:])
            if not m or not obs: raise ValueError('Malformed indel')
            n=int(m.group()); i+=len(m.group())
            if n<1 or i+n>len(bases): raise ValueError('Invalid indel length')
            obs[-1][2].append(c+bases[i:i+n].upper()); i+=n; continue
        if c not in '.,ACGTNacgtn*#<>': raise ValueError('Unknown pileup symbol: '+c)
        strand='F' if c in '.ACGTN>' else 'R' if c in ',acgtn<#' else '?'
        obs.append([ref if c in '.,' else c.upper(),strand,[]])
    return obs

def audit(pileup, chrom, seq, a, work, require_full=True):
    rows=[]; selected=[]; seen=set()
    with (work/'sites.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['chrom','pos','ref','depth','eligible','ref_base','other_base','deletion_placeholders','ambiguous_or_skip','indel_observations','status'])
        with pileup.open() as source:
            for line in source:
                if not line.strip(): continue
                c,p,r,d,b,*_=line.rstrip('\n').split('\t'); p=int(p); d=int(d); r=r.upper()
                if c!=chrom or not 1<=p<=len(seq) or seq[p-1]!=r or p in seen:
                    raise ValueError(f'Unexpected/duplicate reference coordinate: {c}:{p} {r}')
                seen.add(p); obs=parse(b,r) if d else []
                if len(obs)!=d: raise ValueError(f'Pileup depth mismatch at {p}: {len(obs)} vs {d}')
                eligible=sum(x[0] in 'ACGT' for x in obs)
                matches=sum(x[0]==r and x[0] in 'ACGT' for x in obs)
                deletions=sum(x[0] in '*#' for x in obs)
                indels=sum(bool(x[2]) for x in obs if x[0] in 'ACGT')
                w.writerow([c,p,r,d,eligible,matches,eligible-matches,deletions,d-eligible-deletions,indels,'LOW_DEPTH' if eligible<a.min_depth else 'OK'])
                counts=collections.defaultdict(collections.Counter)
                for base,strand,events in obs:
                    if base not in 'ACGT': continue
                    if base!=r: counts[(r,base,'SNP')][strand]+=1
                    for event in set(events):
                        val=event[1:]
                        if event[0]=='+': key=(r,r+val,'INS')
                        else:
                            if seq[p:p+len(val)]!=val: raise ValueError(f'Deletion REF mismatch at {p}: {val}')
                            key=(r+val,r,'DEL')
                        counts[key][strand]+=1
                for (ref,alt,kind), strands in sorted(counts.items()):
                    n=sum(strands.values()); af=n/eligible if eligible else 0
                    decision='BELOW_THRESHOLD'
                    if af>=a.min_af:
                        if eligible<a.min_depth: decision='LOW_DEPTH'
                        elif not strands['F'] or not strands['R']: decision='ONE_STRAND'
                        elif set(ref+alt)-set('ACGT'): decision='AMBIGUOUS_BASE'
                        else: decision='PASS'
                    row=dict(zip(FIELDS,[c,p,ref,alt,kind,d,eligible,n,af,strands['F'],strands['R'],decision]))
                    rows.append(row)
                    if decision=='PASS': selected.append(row)
    if require_full and len(seen)!=len(seq): raise ValueError(f'Incomplete pileup: {len(seen)}/{len(seq)} positions')
    # Treat the anchor as occupied too: conservatively skip overlapping edits rather than combining unphased alleles.
    selected.sort(key=lambda x:x['pos']); groups=[]
    for row in selected:
        start=row['pos']; end=start+len(row['ref'])-1
        if groups and start<=groups[-1][0]:
            groups[-1][1].append(row); groups[-1][0]=max(groups[-1][0],end)
        else: groups.append([end,[row]])
    edits=[]
    for _, group in groups:
        if len(group)>1:
            for row in group: row['decision']='CONFLICT_REVIEW'
        else:
            group[0]['decision']='CORRECTED'; edits.append(group[0])
    for name, data in [('all_variants.tsv',rows),('corrected_variants.tsv',edits),('review_variants.tsv',[r for r in rows if r['decision'] not in ('CORRECTED','BELOW_THRESHOLD')])]:
        with (work/name).open('w') as out:
            w=csv.DictWriter(out,fieldnames=FIELDS,delimiter='\t'); w.writeheader()
            for row in data: w.writerow(dict(row,af=f"{row['af']:.6f}"))
    corrected=seq
    for row in reversed(edits):
        i=row['pos']-1; ref=row['ref']; alt=row['alt']
        if corrected[i:i+len(ref)]!=ref: raise ValueError('Edit REF mismatch')
        corrected=corrected[:i]+alt+corrected[i+len(ref):]
    return corrected,edits,len(seen)

def correction_summary(edits, n, min_af):
    """Human-readable terminal and log summary of accepted edits."""
    counts=collections.Counter(row['type'] for row in edits)
    lines=[
        '\n=== Correction summary ===',
        f'Positions audited: {n:,}',
        f'Minimum allele frequency: {min_af:.2%}',
        f'Total corrected candidate errors: {len(edits)}',
        f'SNP: {counts["SNP"]} | Insertion: {counts["INS"]} | Deletion: {counts["DEL"]}',
    ]
    if edits:
        lines.append('\nPosition  Type       Original -> Corrected       Support (reads)       AF       F/R')
        for row in edits:
            kind={'SNP':'SNP','INS':'Insertion','DEL':'Deletion'}[row['type']]
            change=f"{row['ref']} -> {row['alt']}"
            support=f"{row['count']}/{row['eligible']}"
            strands=f"{row['forward']}/{row['reverse']}"
            lines.append(f"{row['pos']:>8}  {kind:<10} {change:<26} {support:>15}  {row['af']:>8.2%}  {strands}")
    else:
        lines.append('No candidates met all automatic correction criteria.')
    lines.append('AF = supporting reads / eligible reads; positions refer to the original FASTA.')
    return '\n'.join(lines)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('-i', '--input', type=pathlib.Path, default=pathlib.Path('mitohifi_output'),
                   help='MitoHiFi output directory (default: %(default)s)')
    p.add_argument('-o', '--output', type=pathlib.Path, default=pathlib.Path('mitohifi_correction'),
                   help='Correction results directory (default: %(default)s)')
    p.add_argument('--min-af',type=float,default=.70,help='Minimum allele fraction, 0.5 < AF <= 1 (default 0.70)')
    p.add_argument('--min-depth',type=int,default=20,help='Minimum eligible read depth (default 20)')
    p.add_argument('--min-mapq',type=int,default=20)
    p.add_argument('--min-baseq',type=int,default=0)
    p.add_argument('--max-depth',type=int,default=100000)
    a=p.parse_args()
    if not .5<a.min_af<=1 or a.min_depth<1 or min(a.min_mapq,a.min_baseq)<0 or a.max_depth<a.min_depth: p.error('Invalid threshold settings')
    input_dir = a.input.expanduser().resolve()
    work = a.output.expanduser().resolve()
    ref = input_dir / 'final_mitogenome.fasta'
    bam = input_dir / 'coverage_mapping/HiFi-vs-final_mitogenome.sorted.bam'
    output = work / 'final_mitogenome.corrected.fasta'

    # Validate paths before creating or archiving output files.
    if work == input_dir:
        p.error('Input and output directories must be different')
    if not ref.is_file() or not bam.is_file():
        p.error(f'Missing input: {ref} or {bam}')
    if not shutil.which('samtools'):
        p.error('samtools not found in PATH')

    try:
        work.mkdir(parents=True, exist_ok=True)
        # Archive only files generated by this tool; leave unrelated files alone.
        generated = (
            'reference.fasta', 'reference.fasta.fai', 'mito.pileup',
            'sites.tsv', 'all_variants.tsv', 'corrected_variants.tsv',
            'review_variants.tsv', 'correction.log',
            'final_mitogenome.corrected.fasta', 'previous_corrected.fasta',
        )
        previous = [work / name for name in generated if (work / name).is_file()]
        if previous:
            archive = work / 'previous_runs' / datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f')
            archive.mkdir(parents=True)
            for path in previous:
                shutil.move(str(path), str(archive / path.name))
    except OSError as e:
        print(f'ERROR: {e}', file=sys.stderr)
        return 1

    with (work / 'correction.log').open('w') as log:
        def note(s): print(s, flush=True); print(s, file=log, flush=True)
        try:
            note(f'\nInput directory: {input_dir}\nOutput directory: {work}\n')
            header,seq=fasta(ref); chrom=header.split()[0]
            note(f'Reference: {ref}\nBAM: {bam}\nMinimum AF: {a.min_af:.2%}; minimum depth: {a.min_depth}; both strands required\n')
            local=work/'reference.fasta'; write_fasta(local,header,seq)
            def run(cmd,stdout=None):
                note(' '.join(map(str,cmd))); subprocess.run(cmd,stdout=stdout,stderr=log,check=True)
            run(['samtools','faidx',str(local)])
            h=subprocess.check_output(['samtools','view','-H',str(bam)],stderr=log,text=True)
            sq=[dict(x.split(':',1) for x in line.split('\t')[1:] if ':' in x) for line in h.splitlines() if line.startswith('@SQ\t')]
            if len(sq)!=1 or sq[0].get('SN')!=chrom or int(sq[0].get('LN',0))!=len(seq): raise ValueError('BAM reference name/length does not match the single FASTA record')
            if sq[0].get('M5'):
                import hashlib
                if hashlib.md5(seq.encode()).hexdigest().lower()!=sq[0]['M5'].lower(): raise ValueError('BAM reference MD5 mismatch')
            else: note('BAM header lacks M5: reference sequence identity cannot be independently verified from header.')
            pileup=work/'mito.pileup'
            with pileup.open('w') as out:
                run(['samtools','mpileup','-aa','-B','--ff','0xF04','-f',str(local),'-q',str(a.min_mapq),'-Q',str(a.min_baseq),'-d',str(a.max_depth),str(bam)],out)
            corrected,edits,n=audit(pileup,chrom,seq,a,work)
            with tempfile.NamedTemporaryFile(dir=work,prefix='.mito_',delete=False) as temp: tmp=pathlib.Path(temp.name)
            try: write_fasta(tmp,header,corrected); os.replace(tmp,output)
            finally: tmp.unlink(missing_ok=True)
            note(correction_summary(edits,n,a.min_af))
            note(f'\nOriginal length: {len(seq)} bp\nCorrected length: {len(corrected)} bp\nOutput: {output}')
            note('*Alignment-equivalent signals at different positions are not pooled. Circular junction and systematic sequencing errors require independent validation.')
        except Exception as e:
            note('ERROR: '+str(e)); return 1
    return 0

if __name__=='__main__': sys.exit(main())

#!/usr/bin/env python3
"""Final portfolio integration on independent synthetic inputs only."""
import argparse,csv,hashlib,itertools,json,os,random,re,shutil,subprocess,sys,tempfile,time,zipfile
from pathlib import Path
from xml.sax.saxutils import escape
AA='ACDEFGHIKLMNPQRSTVWY'; DNA='ACGT'; TAXA=['TAXON_A','TAXON_B','TAXON_C','TAXON_D']
NAMES=['comparative-phylogenomics','genome-architecture-and-synteny','reproducible-genomics-workflows']
def table(p,headers,rows):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(headers);w.writerows(rows)
def fasta(p,records):
 p.parent.mkdir(parents=True,exist_ok=True);p.write_text(''.join('>'+k+'\n'+ '\n'.join(v[i:i+80] for i in range(0,len(v),80))+'\n' for k,v in records.items()))
def readfa(p):
 d={};k=None
 for l in p.read_text().splitlines():
  if l.startswith('>'):k=l[1:].split()[0];assert k not in d;d[k]=''
  elif l.strip():assert k is not None;d[k]+=l.strip()
 return d
def mutate(s,rate,r,alphabet=AA):return ''.join(r.choice(alphabet.replace(c,'')) if r.random()<rate else c for c in s)
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def randomseq(r,n,a):return ''.join(r.choices(a,k=n))
def generate_phylo(p):
 r=random.Random(682071);d={t:{} for t in TAXA}
 for i in range(1,25):
  a=randomseq(r,220,AA); left=mutate(a,.15,r); right=mutate(a,.15,r)
  for t,s in zip(TAXA,[left,left,right,right]):d[t][f'{t}_G{i:03d}']=mutate(s,.04,r)
 for t in TAXA:fasta(p/'proteomes'/f'{t}.faa',d[t])
 return d
def generate_arch(p):
 r=random.Random(682072);ref=randomseq(r,120000,DNA); ins=randomseq(r,320,DNA); q=ref[:25000]+ins+ref[25000:60000]+ref[60400:85000]+rc(ref[85000:105000])+ref[105000:]
 fasta(p/'reference.fa',{'chr01':ref});fasta(p/'query.fa',{'chr01_query':q});table(p/'truth.tsv',['type','ref_start_0','ref_end_0','length'],[('INS',25000,25000,320),('DEL',60000,60400,400),('INV',85000,105000,20000)])
 # Contact graph is a deliberately simplified end-to-end contact-count model, not real Hi-C/Pore-C reads.
 order=['ctg_03','ctg_01','ctg_04','ctg_02']; counts={tuple(sorted((a,b))):r.randint(1,5) for a,b in itertools.combinations(order,2)}
 for a,b in zip(order,order[1:]):counts[tuple(sorted((a,b)))]=r.randint(80,120)
 table(p/'contact_counts.tsv',['contig_A','contig_B','count'],[(a,b,n) for (a,b),n in sorted(counts.items())]);return order,counts
def infer_order(counts):
 nodes=sorted(set(itertools.chain.from_iterable(counts)));return max(itertools.permutations(nodes),key=lambda a:sum(counts[tuple(sorted((x,y)))] for x,y in zip(a,a[1:])))
def calls_from_paf(lines):
 out=[]
 for l in lines:
  x=l.rstrip().split('\t');
  if len(x)<12 or int(x[11])<20 or 'tp:A:S' in x[12:]:continue
  t=x[5];pos=int(x[7]);end=int(x[8]);strand=x[4];cg=next((z[5:] for z in x[12:] if z.startswith('cg:Z:')),'')
  if strand=='-' and end-pos>=1000:out.append(('INV_CANDIDATE',t,pos,end,end-pos))
  for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cg):
   n=int(n)
   if n>=50 and op in 'ID':out.append(('INS' if op=='I' else 'DEL',t,pos,pos+(n if op=='D' else 0),n))
   if op in 'MDN=X':pos+=n
 return sorted(set(out))
def match_truth(rows):
 truth=[('INS',25000,320),('DEL',60000,400),('INV_CANDIDATE',85000,20000)];return [(typ,pos,n,any(t==typ and abs(a-pos)<=100 and abs(k-n)<=max(100,n*.1) for t,c,a,b,k in rows)) for typ,pos,n in truth]
def svg(p,title,labels,vals,maxv=None):
 maxv=maxv or max(vals+[1]);h=60+35*len(vals);parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="700" height="{h}" viewBox="0 0 700 {h}"><rect width="100%" height="100%" fill="white"/><text x="18" y="25" font-family="sans-serif" font-size="17">{escape(title)}</text>']
 for i,(lab,v) in enumerate(zip(labels,vals)):
  y=45+35*i;parts.append(f'<text x="18" y="{y+15}" font-family="sans-serif" font-size="13">{escape(str(lab))}</text><rect x="230" y="{y}" width="{380*v/maxv:.2f}" height="20" fill="#477e8d"/><text x="620" y="{y+15}" font-family="sans-serif" font-size="13">{v}</text>')
 p.parent.mkdir(parents=True,exist_ok=True);p.write_text(''.join(parts)+'</svg>')
def dotplot(p,lines):
 q=119920;t=120000;parts=['<svg xmlns="http://www.w3.org/2000/svg" width="560" height="520" viewBox="0 0 560 520"><rect width="100%" height="100%" fill="white"/><text x="20" y="25" font-family="sans-serif" font-size="18">Synthetic assembly synteny (PAF)</text><path d="M60 50 V450 H500" stroke="black" fill="none"/>']
 for l in lines:
  x=l.split('\t');
  if len(x)<12 or int(x[11])<20 or 'tp:A:S' in x[12:]:continue
  a,b=int(x[7]),int(x[8]);u,v=int(x[2]),int(x[3]);u,v=(u,v) if x[4]=='+' else (v,u);parts.append(f'<path d="M{60+440*a/t:.2f} {450-400*u/q:.2f} L{60+440*b/t:.2f} {450-400*v/q:.2f}" stroke="'+('#397e92' if x[4]=='+' else '#b76d32')+'" stroke-width="2"/>')
 parts.append('<text x="240" y="485" font-family="sans-serif">Reference position</text><text x="15" y="250" transform="rotate(-90 15 250)" font-family="sans-serif">Query position</text></svg>');p.parent.mkdir(parents=True,exist_ok=True);p.write_text(''.join(parts))
def run(args,cwd,log,stdout=None,timeout=1800):
 try:
  with log.open('wb') as err:
   if stdout:
    with stdout.open('wb') as f:r=subprocess.run([str(x) for x in args],cwd=cwd,stdout=f,stderr=err,timeout=timeout)
   else:r=subprocess.run([str(x) for x in args],cwd=cwd,stdout=err,stderr=subprocess.STDOUT,timeout=timeout)
  return r.returncode==0
 except (OSError,subprocess.TimeoutExpired):return False
def prefix(e,env,exe):
 path=e/env/'bin'/exe
 if path.is_file() and shutil.which('conda'):return ['conda','run','--no-capture-output','-p',str(e/env),exe]
 found=shutil.which(exe);return [found] if found else []
def selftest():
 with tempfile.TemporaryDirectory() as tmp:
  p=Path(tmp); d=generate_phylo(p);assert all(len(x)==24 for x in d.values());assert all(readfa(p/'proteomes'/f'{t}.faa')==d[t] for t in TAXA)
  o,c=generate_arch(p);assert infer_order(c) in (tuple(o),tuple(o[::-1]));assert len(readfa(p/'query.fa')['chr01_query'])==119920
  row='q\t1200\t0\t1200\t+\tr\t1300\t0\t1300\t1000\t1300\t60\tcg:Z:300M100I300M200D500M';assert calls_from_paf([row])==[('DEL','r',600,800,200),('INS','r',300,300,100)]
 print('PASS: deterministic FASTA, contact order up to reversal, structural edit parser')
def main():
 a=argparse.ArgumentParser();a.add_argument('--env-root',type=Path);a.add_argument('--out',type=Path,default=Path('run'));a.add_argument('--threads',type=int,default=4);a.add_argument('--self-test',action='store_true');x=a.parse_args();selftest()
 if x.self_test:return
 if x.env_root is None or not 1<=x.threads<=8:a.error('provide --env-root; threads 1-8')
 e=x.env_root.resolve();w=x.out.resolve();w.mkdir(parents=True,exist_ok=False);logs=w/'logs_PRIVATE';logs.mkdir();repos=w/'repositorios';status=[]
 for n in NAMES:
  (repos/n/'evidence').mkdir(parents=True);(repos/n/'figures').mkdir()
 def note(project,stage,state,detail):status.append((project,stage,state,detail));print(project,stage,state,detail,flush=True)
 # P11. Inferred orthogroups are the inputs to alignment and tree inference; known membership is evaluation only.
 p=w/'P11';p.mkdir();d=generate_phylo(p);repo=repos/NAMES[0];ev=repo/'evidence';fig=repo/'figures';o=prefix(e,'orthofinder','orthofinder');m=prefix(e,'mafft','mafft');iq=prefix(e,'iqtree','iqtree2') or prefix(e,'iqtree','iqtree');groups=[]
 if o and run(o+['-f',p/'proteomes','-og','-t',x.threads,'-a',1,'-o',p/'orthofinder'],p,logs/'orthofinder.log'):
  candidates=list((p/'orthofinder').rglob('Orthogroups.tsv'))+list((p/'orthofinder').rglob('MCL_Orthogroups.tsv'))
  if candidates:
   with candidates[0].open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
     ids=[re.findall(r'TAXON_[ABCD]_G\d{3}',v or '') for k,v in row.items() if k and k!='Orthogroup'];flat=[z for l in ids for z in l]
     if len(flat)==4 and {z[:7] for z in flat}==set(TAXA):groups.append(flat)
   shutil.copyfile(candidates[0],ev/'orthogroups.tsv')
  correct=sum(len({z.split('_G')[1] for z in g})==1 for g in groups);table(ev/'orthology_accuracy.tsv',['expected_families','inferred_single_copy','correct_single_copy'],[(24,len(groups),correct)]);svg(fig/'orthology.svg','Recovery of synthetic orthogroups',['Expected','Single-copy inferred','Correct membership'],[24,len(groups),correct],max(24,len(groups)))
  note('P11','OrthoFinder','PASS' if correct==24 and len(groups)==24 else 'PARTIAL',f'{correct}/24 expected single-copy families')
 else:note('P11','OrthoFinder','FAIL' if o else 'SKIP','No orthology result claimed; private log available if attempted')
 concat={t:'' for t in TAXA};ng=0;gene_trees=[]
 if groups and m:
  for j,g in enumerate(groups,1):
   f=p/f'group_{j:03d}.faa';al=p/f'group_{j:03d}.aln';fasta(f,{z[:7]:d[z[:7]][z] for z in g})
   if run(m+['--auto','--thread',1,f],p,logs/f'mafft_{j}.log',al,300):
    a1=readfa(al)
    if set(a1)==set(TAXA) and len(set(map(len,a1.values())))==1:
     for t in TAXA:concat[t]+=a1[t]
     ng+=1
     if iq and run(iq+['-s',al,'-m','LG','-nt',1,'-seed',682073+j,'-pre',p/f'gene_{j:03d}'],p,logs/f'gene_{j}.log',timeout=180):
      tree=p/f'gene_{j:03d}.treefile'
      if tree.is_file():gene_trees.append((j,tree.read_text().strip()))
 note('P11','MAFFT','PASS' if ng and ng==len(groups) else 'PARTIAL' if ng else 'SKIP',f'{ng} inferred groups aligned')
 table(ev/'gene_trees.tsv',['group','newick'],gene_trees);
 if gene_trees:
  concordance=sum(bool(re.search(r'\(TAXON_A:[^,()]+,TAXON_B:[^,()]+\)|\(TAXON_B:[^,()]+,TAXON_A:[^,()]+\)|\(TAXON_C:[^,()]+,TAXON_D:[^,()]+\)|\(TAXON_D:[^,()]+,TAXON_C:[^,()]+\)',tr)) for _,tr in gene_trees);table(ev/'gene_tree_concordance.tsv',['trees','AB_CD_split_detected'],[(len(gene_trees),concordance)]);svg(fig/'gene_tree_concordance.svg','Gene tree split agreement',['Trees','AB|CD split'],[len(gene_trees),concordance],len(gene_trees))
 note('P11','gene_trees','PASS' if ng and len(gene_trees)==ng else 'PARTIAL' if gene_trees else 'SKIP',f'{len(gene_trees)} inferred gene trees')
 if ng and iq:
  fasta(p/'concat.faa',concat);ok=run(iq+['-s',p/'concat.faa','-m','LG','-B',1000,'-nt',x.threads,'-seed',682073,'-pre',p/'species'],p,logs/'iqtree.log',timeout=1200);tree=p/'species.treefile'
  if ok and tree.is_file():
   tr=tree.read_text().strip();shutil.copyfile(tree,ev/'species_tree.nwk');table(ev/'phylogeny.tsv',['aligned_groups','alignment_sites','expected_unrooted_split','observed_newick'],[(ng,len(concat[TAXA[0]]),'AB|CD',tr)]);note('P11','IQ-TREE','PASS','Concatenated ML tree with ultrafast bootstrap; inspect topology')
  else:note('P11','IQ-TREE','FAIL','No validated tree')
 else:note('P11','IQ-TREE','SKIP','Requires aligned inferred groups and executable')
 table(w/'stage_status.tsv',['project','stage','status','scope'],status)
if __name__=='__main__':main()

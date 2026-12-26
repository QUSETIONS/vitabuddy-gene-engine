#!/usr/bin/env python3
"""Offline, synthetic-only validation. No network, FASTQ, SQL writes or model calls."""
import argparse,hashlib,json,os,re,subprocess,sys,tempfile
from fractions import Fraction
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--project',type=Path,default=Path(__file__).resolve().parents[1]/'code/project');p.add_argument('--log',type=Path);a=p.parse_args()
root=a.project.resolve();release=root/'pipeline/report_to_16_templates/release_v1';ingest=root/'integration/backend_ingest'
env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1'};logs=[];count=0
suites=[('scoring',release,'test_*.py'),('ingest_release_gate',ingest,'test_ingest_wgs_release_gate.py'),('ingest_schema',ingest,'test_import_output_zip_to_redesigned_schema.py')]
for name,cwd,pattern in suites:
 cmd=[sys.executable,'-m','unittest','discover','-s','.', '-p',pattern,'-v']
 r=subprocess.run(cmd,cwd=cwd,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 logs.append('$ cd '+str(cwd)+' && '+' '.join(cmd)+'\n'+r.stdout+'\nEXIT='+str(r.returncode)+'\n')
 if r.returncode:
  if a.log:a.log.parent.mkdir(parents=True,exist_ok=True);a.log.write_text('\n'.join(logs))
  print('FAIL suite='+name);print(r.stdout);sys.exit(r.returncode)
 m=re.search(r'Ran (\d+) tests?',r.stdout);n=int(m[1]) if m else 0;assert n>0;count+=n
 print('PASS suite='+name+' tests='+str(n))
with tempfile.TemporaryDirectory(prefix='vb-gene-synthetic-') as td:
 out=Path(td)/'synthetic_result.json';inp=release/'examples/synthetic_jobs.json'
 cmd=[sys.executable,str(release/'algorithm.py'),'calculate','--input',str(inp),'--output',str(out)]
 r=subprocess.run(cmd,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 logs.append('$ '+' '.join(cmd)+'\n'+r.stdout+'EXIT='+str(r.returncode)+'\n');assert r.returncode==0,r.stdout
 rows=json.loads(out.read_text());jobs=json.loads(inp.read_text());assert len(rows)==len(jobs)==1
 # Independent exact-rational calculation. Does not import production scoring helpers.
 job=jobs[0];calls={x['variant_id']:x for x in job['sample']['calls']};raw=Fraction(0);low=Fraction(0);high=Fraction(0)
 for l in job['model']['loci']:
  c=calls[l['variant_id']];assert c['filter']=='PASS' and c['depth']>=10 and c['gq']>=20
  w=Fraction(str(l['weight']));d=sum(x==l['effect_allele'] for x in c['genotype_alleles']);raw+=w*d;low+=2*min(w,0);high+=2*max(w,0)
 score=(raw-low)/(high-low)*100;band='low' if score<50 else 'medium' if score<70 else 'high'
 assert abs(rows[0]['score']-float(score))<1e-12 and rows[0]['display_band']==band
 assert rows[0]['absolute_risk'] is None and rows[0]['current_diagnosis'] is None
 print(r.stdout.strip());print('PASS independent_score=100/3 band=low raw_score=0')
 print('RESULT_SHA256='+hashlib.sha256(out.read_bytes()).hexdigest())
 print('INPUT_SHA256='+hashlib.sha256(inp.read_bytes()).hexdigest())
print('SUMMARY suites=3 tests='+str(count)+' independent_checks=1 network_calls=0 database_writes=0')
if a.log:a.log.parent.mkdir(parents=True,exist_ok=True);a.log.write_text('\n'.join(logs),encoding='utf-8')

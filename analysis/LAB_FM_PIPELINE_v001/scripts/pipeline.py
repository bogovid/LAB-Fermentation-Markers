#!/usr/bin/env python3
import argparse
import contextlib
import datetime
import fcntl
import hashlib
import importlib
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import traceback
from io_tools import tsv,sha,verify_package,fail_if

ROOT=Path(__file__).resolve().parents[1]
STAGES={'P01':'inventory','P02':'screen','P03':'comparative','P04':'prioritize'}
REQUIRED={'P01':(), 'P02':('P01',), 'P03':('P01','P02'), 'P04':('P01','P02','P03')}
META=['Genome_ID','Accession','Species_current','Genus','Study_group']

class Context:
    def __init__(self,args,m):
        self.args=args
        self.config_path=Path(args.config).resolve()
        self.config=json.loads(self.config_path.read_text())
        self.marker_id=m
        self.marker=self.config['markers'].get(m)
        self.cohort=list(tsv(self.path(self.config['cohort'])))
        self.results=Path(args.results).resolve()
        self.logs=Path(args.logs).resolve()
        self.logger=None
        self.threads=args.threads
    def path(self,p): return (self.config_path.parent/p).resolve()
    def prokka(self,g,extension): return self.path(self.config['prokka_root'])/g/f'{g}.{extension}'
    def output(self,stage): return self.results/self.marker_id/stage
    def log(self,msg):
        print(msg,flush=True)
        if self.logger:
            self.logger.write(f'{datetime.datetime.now(datetime.timezone.utc).isoformat()} {msg}\n')
            self.logger.flush()

def validate(ctx):
    cfg=ctx.config
    fail_if(cfg['schema_version']!=1,'Unsupported schema version')
    fail_if(len(ctx.cohort)!=cfg['expected_genomes'],'Cohort size mismatch')
    for key in ('Genome_ID','Accession'):
        fail_if(len({x[key] for x in ctx.cohort})!=len(ctx.cohort),f'Duplicate cohort {key}')
    fail_if(sum(x['Species_current']=='Lactiplantibacillus plantarum' for x in ctx.cohort)!=cfg['expected_plantarum'],'L. plantarum denominator mismatch')
    known=set()
    for marker,m in cfg['markers'].items():
        ids=[e['Gene_ID'] for e in m['entries']]
        fail_if(m['definition']['Marker_ID']!=marker or ids!=m['definition']['Gene_IDs'].split(';') or
                known.intersection(ids) or not ids or m['rule']!='gene_OR_EC',f'Invalid original entry registry {marker}')
        fail_if(not marker.isalnum(),'Unsafe marker identifier')
        known.update(ids)
        th=m['thresholds']
        for identity,coverage in th['group_identity_coverage']:
            fail_if(not (0<=identity<=100 and 0<coverage<=100),'Invalid grouping thresholds')
        fail_if(tuple(th['divergent_identity_coverage']) not in map(tuple,th['group_identity_coverage']),'Divergence threshold has no group output')
    return {'markers':len(cfg['markers']),'GC_entries':len(known),'genomes':len(ctx.cohort),'L_plantarum':cfg['expected_plantarum']}

def state(path):
    statefile=path/'_SUCCESS.json'
    if not statefile.is_file(): raise ValueError(f'Missing completed module: {path}')
    data=json.loads(statefile.read_text())
    files={str(p.relative_to(path)):sha(p) for p in path.rglob('*') if p.is_file() and p!=statefile}
    fail_if(files!=data['outputs'],f'Output checksum mismatch: {path}')
    return data

def source_snapshot(ctx,stage):
    selected={'configuration':sha(ctx.config_path),'marker':ctx.marker,
              'cohort':sha(ctx.path(ctx.config['cohort'])),
              'code':{n:sha(ROOT/'scripts'/n) for n in (STAGES[stage]+'.py','io_tools.py','pipeline.py')}}
    if stage=='P01':
        selected['originals']={k:sha(ctx.path(ctx.config[k])) for k in ('original_matrix','original_hits')}
    if stage in ('P01','P04'):
        es=('tsv','faa') if stage=='P01' else ('ffn',)
        selected['files']={str(p):(p.stat().st_size,p.stat().st_mtime_ns) for g in ctx.cohort
             for e in es for p in (ctx.prokka(g['Genome_ID'],e),)}
    if stage=='P02':
        m=ctx.marker
        if m.get('reference_panel'):
            selected['refs']={k:sha(ctx.path(m['reference_panel'][k])) for k in ('fasta','metadata')}
        if m.get('verified_pfam') and not ctx.args.fresh_pfam:
            selected['reuse']={k:sha(ctx.path(m['verified_pfam'][k])) for k in ('table','fasta')}
        else:
            db=ctx.path(ctx.config['pfam']['path'])
            selected['pfam_db']={str(p):(p.stat().st_size,p.stat().st_mtime_ns) for p in [db,*[Path(str(db)+'.h3'+x) for x in 'fimp']]}
        selected['mode']='fresh' if ctx.args.fresh_pfam else 'auto'
        selected['tools']={t:(shutil.which(t),Path(shutil.which(t)).stat().st_mtime_ns) for t in ('blastp','makeblastdb','hmmscan') if shutil.which(t)}
    selected['dependencies']={s:state(ctx.output(s))['outputs'] for s in REQUIRED[stage]}
    return hashlib.sha256(json.dumps(selected,sort_keys=True).encode()).hexdigest()

def execute(ctx, stage):
    dest=ctx.output(stage)
    fp=source_snapshot(ctx,stage)
    if dest.exists():
        data=state(dest)
        fail_if(data['input_fingerprint']!=fp,f'Stale completed module {dest}; use a new results root for a changed configuration or input')
        ctx.log(f'{ctx.marker_id}/{stage} verified checkpoint, skipped')
        return
    dest.parent.mkdir(parents=True,exist_ok=True)
    # Generate in a temporary directory on the same filesystem.
    with tempfile.TemporaryDirectory(prefix=f'.{stage}-',dir=dest.parent) as tmp:
        work=Path(tmp)
        metrics=importlib.import_module(STAGES[stage]).run(ctx,work)
        data={'status':'PASS','input_fingerprint':fp,'metrics':metrics,
              'outputs':{str(p.relative_to(work)):sha(p) for p in work.rglob('*') if p.is_file()}}
        (work/'_SUCCESS.json').write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
        work.rename(dest)
    ctx.log(f'{ctx.marker_id}/{stage} PASS {metrics}')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=[*STAGES,'validate','preflight','all'])
    p.add_argument('--marker',action='append')
    p.add_argument('--approve-expanded-cohort',action='store_true')
    p.add_argument('--config',default=ROOT/'MARKER_CONFIG.json')
    p.add_argument('--results',default=ROOT/'results')
    p.add_argument('--logs',default=ROOT/'logs')
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--fresh-pfam',action='store_true')
    args=p.parse_args()
    fail_if(args.threads<1,'Positive thread count required')
    check=Context(args,None)
    cfg=check.config
    if args.stage in ('validate','preflight'):
        metrics=validate(check)
        if args.stage=='preflight':
            metrics['release_checksums']={str(check.path(name)):verify_package(check.path(name)) for name in cfg['validated_packages']}
        print(json.dumps(metrics,indent=2))
        return
    validate(check)
    markers=args.marker or [cfg['execution_gate_marker']]
    if markers==['all']: markers=list(cfg['markers'])
    fail_if('all' in markers or len(set(markers))!=len(markers),'Incorrect marker selection')
    fail_if(set(markers)-set(cfg['markers']),'Unknown marker')
    fail_if(not args.approve_expanded_cohort and set(markers)-{cfg['execution_gate_marker']},'Execution gate: explicit --approve-expanded-cohort required')
    for m in markers:
        ctx=Context(args,m)
        base=ctx.results/m
        base.mkdir(parents=True,exist_ok=True)
        ctx.logs.mkdir(parents=True,exist_ok=True)
        with (base/'.run.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            for stage in list(STAGES) if args.stage=='all' else [args.stage]:
                with (ctx.logs/f'{m}_{stage}.log').open('a') as log:
                    ctx.logger=log
                    try:
                        ctx.log(f'Start {m}/{stage}')
                        execute(ctx,stage)
                    except Exception:
                        log.write(traceback.format_exc())
                        raise

if __name__=='__main__':
    try: main()
    except (ValueError,OSError,KeyError) as e:
        print(f'QC FAIL: {e}',file=sys.stderr)
        sys.exit(1)

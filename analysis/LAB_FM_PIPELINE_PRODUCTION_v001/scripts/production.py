import argparse, datetime, fcntl, subprocess
from pathlib import Path
from common import ROOT,BASE,MARKERS,STAGES,check,sha,tsv,write,marker_qc,runtime_rows

def time_stamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

def event(text):
    line=f'{time_stamp()} {text}'
    print(line,flush=True)
    with (ROOT/'logs/production_events.log').open('a') as f: f.write(line+'\n')

def status(completed,active='',failure=''):
    rows=[dict(marker_id=m,gene_symbol=MARKERS[m]['definition']['Gene_symbol'],
               status='FAILED' if m==active and failure else 'RUNNING' if m==active else
               'PASS' if m in completed else 'PENDING',
               completed_stages=';'.join(s for s in STAGES if (ROOT/'results'/m/s/'_SUCCESS.json').exists()),
               detail=failure if m==active else '')
          for m in MARKERS]
    temp=ROOT/'logs/PROGRESS.tsv.tmp'
    write(temp,rows,list(rows[0]))
    temp.replace(ROOT/'PROGRESS.tsv')
    times=list(runtime_rows())
    if times:
        temp=ROOT/'logs/PRODUCTION_RUNTIME.tsv.tmp'
        write(temp,times,list(times[0]))
        temp.replace(ROOT/'PRODUCTION_RUNTIME.tsv')

def run():
    logs=ROOT/'logs'
    gate1=(logs/'gate1.log').read_text()
    check('verified checkpoint, skipped' in gate1 and 'Ran 3 tests' in gate1 and '\nOK\n' in gate1,'Gate 1 log incomplete')
    check((ROOT/'config/production.json').exists(),'Production configuration missing')
    check(len(list(tsv(ROOT/'config/prokka_cache_manifest.tsv')))==1521,'Source cache manifest incomplete')
    pilots=['UM026','UM025']
    results={'UM021':marker_qc('UM021')}
    for marker in pilots:
        status(results,marker)
        event(f'GATE2 start {marker}')
        try:
            subprocess.run(['bash',str(ROOT/'scripts/run_marker.sh'),marker],cwd=ROOT,check=True)
            results[marker]=marker_qc(marker,pilot=True)
        except Exception as e:
            status(results,marker,str(e))
            event(f'GATE2 FAIL {marker} {e}')
            raise
        event(f'GATE2 PASS {marker}')
    vals=[results[m] for m in pilots]
    write(ROOT/'GATE2_VALIDATION.tsv',vals,list(vals[0]))
    times=[x for x in runtime_rows() if x['marker_id'] in pilots and x['mode']=='executed' and x['exit_code']=='0']
    lines=['# Gate 2 · pox i alsD','','**PASS za oba markera.**','',
           '| Marker | Izvorno pozitivni / 507 | Lokusi | Puni AA nizovi | BLASTP HSP | Pfam GA pogoci | Zidno vreme (s) | Vršni RSS (MiB) | Izlazi (MiB) |',
           '|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for x in vals:
        t=[r for r in times if r['marker_id']==x['marker_id']]
        check({r['stage'] for r in t}==set(STAGES),f'Missing pilot timings {x["marker_id"]}')
        lines.append(f'| {x["gene_symbol"]} | {x["positive"]} | {x["candidate_loci"]} | {x["unique_sequences"]} | {x["all_vs_all_HSP"]} | {x["GA_hits"]} | {sum(float(r["wall_seconds"]) for r in t):.2f} | {max(int(r["max_RSS_KiB"]) for r in t)/1024:.1f} | {x["package_bytes"]/1048576:.2f} |')
    lines += ['', 'Pox ima 485 izvornih pozitivnih sklapanja. Četiri istorijske ciljane nedetekcije i dalje imaju izvorni poziv 0. Raniji slabi ili divergentni pogoci ostaju odvojen dokaz.',
              '', 'AlsD ima 488 izvornih pozitivnih sklapanja. Istorijska FEMS korekcija LABG_0506 povećava revidirani zbir na 489. Produkcioni P01 reprodukuje izvorni poziv 0 za LABG_0506.',
              '', 'Oba markera imaju završene P01–P04 checkpointove, poređenje sa auditom, 411 imenilaca za L. plantarum, pune spojeve FAA i FFN i sveže Pfam-A 38.2 rezultate.']
    (ROOT/'GATE2_VALIDATION.md').write_text('\n'.join(lines)+'\n')
    status(results)
    event('GATE2 BOTH PASS. GATE3 START')
    for marker in MARKERS:
        if marker in results: continue
        status(results,marker)
        event(f'PRODUCTION start {marker}')
        try:
            subprocess.run(['bash',str(ROOT/'scripts/run_marker.sh'),marker],cwd=ROOT,check=True)
            results[marker]=marker_qc(marker)
        except Exception as e:
            status(results,marker,str(e))
            event(f'PRODUCTION FAIL {marker} {e}')
            raise
        event(f'PRODUCTION PASS {marker}')
        status(results)
    check(len(results)==28,'Incomplete production')
    write(ROOT/'logs/per_marker_qc.tsv',[results[m] for m in MARKERS],list(results['UM021']))
    subprocess.run([sys_exe,str(ROOT/'scripts/synthesis.py')],cwd=ROOT,check=True)
    event('GATE4 PASS')
    status(results)

if __name__=='__main__':
    import sys
    sys_exe=sys.executable
    with (ROOT/'logs/.production.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run()

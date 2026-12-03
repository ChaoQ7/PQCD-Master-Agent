"""Offline managed-prefix probe and package inventory; no network operations."""
import argparse,json,os
from pathlib import Path
import subprocess,sys

def prefix_ready(prefix):
    required=['python.exe','conda-meta/history','Library/bin/x86_64-w64-mingw32-g++.exe',
              'Library/bin/pkg-config.exe','Library/include/gsl/gsl_version.h',
              'Library/lib/gsl.lib','Library/lib/gslcblas.lib']
    if not all((prefix/name).is_file() for name in required):return False
    records=[json.loads(p.read_text(encoding='utf-8')) for p in (prefix/'conda-meta').glob('*.json')]
    versions={r['name']:r['version'] for r in records}
    if not versions.get('python','').startswith('3.13.') or versions.get('gsl')!='2.8':return False
    if not versions.get('gxx_win-64','').startswith('14.'):return False
    try:
        subprocess.run([str(prefix/'python.exe'),'-B','-c','import pip,sys; assert sys.version_info[:2]==(3,13)'],
                       check=True,stdin=subprocess.DEVNULL,capture_output=True,timeout=20)
    except (OSError,subprocess.SubprocessError):return False
    return True

def record(prefix,data):
    rows=[json.loads(p.read_text(encoding='utf-8')) for p in sorted((prefix/'conda-meta').glob('*.json'))]
    urls=[]
    for row in rows:
        url=row.get('url')
        if not url and row.get('channel') and row.get('fn'):url=row['channel'].rstrip('/')+'/'+row['fn']
        if not url:raise ValueError('Missing package URL: '+row['name'])
        if row.get('md5'):url+='#'+row['md5']
        urls.append(url)
    target=data/'environment';target.mkdir(parents=True,exist_ok=True)
    (target/'conda-explicit.txt').write_text('# Offline inventory from installed conda metadata\n@EXPLICIT\n'+'\n'.join(urls)+'\n',encoding='utf-8')
    result=subprocess.run([str(prefix/'python.exe'),'-m','pip','freeze'],check=True,capture_output=True,text=True,stdin=subprocess.DEVNULL,timeout=30)
    (target/'python-packages.txt').write_text(result.stdout,encoding='utf-8')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--prefix',type=Path,required=True);parser.add_argument('--record',type=Path)
    args=parser.parse_args()
    if args.record:record(args.prefix,args.record)
    else:sys.exit(0 if prefix_ready(args.prefix) else 1)
